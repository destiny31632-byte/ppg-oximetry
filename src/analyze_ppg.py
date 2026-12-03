"""Red/IR PPG 측정 CSV에서 DC, AC, 맥박수, R, SpO2를 계산합니다.

    python src/analyze_ppg.py                                   # data/files.csv, data/runs.csv 전체 분석
    python src/analyze_ppg.py --file data/raw/m06_red_7V.csv --led red   # 파일 하나만 빠르게 확인

입력
  data/files.csv : 분석할 파일 목록 (file, led, mode, red_level, analyze, note)
                   mode = onoff  : LED 하나를 켜고 끄기를 반복한 파일 (전압 수준 2개)
                          pulse  : Red, IR, OFF를 번갈아 켠 파일 (전압 수준 3개)
                   red_level = pulse 모드에서 Red 점등 전압이 IR보다 'upper'(높음) / 'lower'(낮음)
  data/runs.csv  : R을 계산할 Red/IR 짝 (run, red, ir, note). pulse 파일이면 red와 ir에 같은 파일을 적는다.

처리 순서 (파일마다)
  1. 0.2초 이동평균으로 전압 수준을 찾고(k-평균), 가장 높은 수준을 LED OFF로 본다.
     이 센서는 빛이 강할수록 출력이 내려가기 때문이다.
  2. 구간마다 앞 1초(전환 과도응답)와 뒤 0.3초를 버린다. 기록 시작에 걸친 구간은
     손가락이 자리 잡는 중일 수 있어 버린다. 4초보다 짧은 구간도 버린다.
  3. DC  = (앞뒤 OFF 구간 평균) - (점등 구간 평균)
  4. 맥박 주파수 = 0.5-8 Hz 대역통과 후 0.6-3 Hz에서 가장 큰 주파수 성분
  5. AC (네 가지 방법을 모두 계산해 비교한다)
       fund      : 맥박 기본 주파수 +-0.3 Hz만 남긴 파형의 폭 (2.5~97.5% 백분위)
       fund_corr : fund에서 LED OFF 구간의 같은 대역 잡음을 제곱으로 뺀 값
       beat      : 0.5-8 Hz 파형에서 박동마다 골 -> 봉우리 높이의 중앙값
       maxmin    : 0.5-8 Hz 파형의 최댓값 - 최솟값
  6. R = (AC_Red / DC_Red) / (AC_IR / DC_IR),  SpO2 = -3.3 R^2 - 21.1 R + 109.6  (R 0.4-3.4에서만 유효)
     비교용으로 OFF를 빼지 않은 R(DC = 점등 구간 전압 그대로)도 계산한다.

출력 (results/)
  segments.csv, files_summary.csv, runs.csv, noise.csv, summary.md, figures/*.png
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks, welch

from filter_example import bandpass, spectrum
from waveform import load

ROOT = Path(__file__).resolve().parent.parent
BAND = (0.5, 8.0)        # 맥박 대역 (Hz)
SETTLE = 1.0             # 전환 뒤 버리는 시간 (s)
TAIL = 0.3               # 전환 앞 버리는 시간 (s)
MIN_LEN = 4.0            # 쓸 수 있는 구간의 최소 길이 (s)
HR_RANGE = (0.6, 3.0)    # 맥박으로 인정하는 주파수 (Hz) = 36-180 BPM
FUND_HALF = 0.3          # 기본 주파수 대역의 반폭 (Hz)
METHODS = ("fund", "fund_corr", "beat", "maxmin")
COLORS = {"red": "tab:red", "ir": "tab:blue", "off": "0.55"}


def spo2(r):
    return -3.3 * r * r - 21.1 * r + 109.6


def r_valid(r):
    return 0.4 <= r <= 3.4


# ---------------------------------------------------------------- 구간 나누기
def kmeans1d(x, k, iters=100):
    centers = np.percentile(x, np.linspace(5, 95, k))
    for _ in range(iters):
        label = np.argmin(np.abs(x[:, None] - centers[None, :]), axis=1)
        new = np.array([x[label == j].mean() if np.any(label == j) else centers[j] for j in range(k)])
        if np.allclose(new, centers):
            break
        centers = new
    return np.sort(centers)


def find_segments(t, v, fs, mode, red_level):
    k = 3 if mode == "pulse" else 2
    w = max(1, int(fs * 0.2))
    sm = np.convolve(v, np.ones(w) / w, mode="same")
    centers = kmeans1d(sm[::10], k)
    level = np.argmin(np.abs(sm[:, None] - centers[None, :]), axis=1)
    if k == 2:
        names = {0: "on", 1: "off"}
    else:
        lower, upper = ("red", "ir") if red_level == "lower" else ("ir", "red")
        names = {0: lower, 1: upper, 2: "off"}

    edges = np.flatnonzero(np.diff(level)) + 1
    bounds = np.concatenate([[0], edges, [len(t)]])
    segs = []
    for i0, i1 in zip(bounds[:-1], bounds[1:]):
        if t[i1 - 1] - t[i0] < 1.0:       # 전환 중의 짧은 조각
            continue
        w0 = t[i0] + (0 if i0 == 0 else SETTLE)
        w1 = t[i1 - 1] - (0 if i1 == len(t) else TAIL)
        reason = ""
        if i0 == 0:
            reason = "기록 시작에 걸침"
        elif w1 - w0 < MIN_LEN:
            reason = "너무 짧음"
        segs.append(dict(kind=names[level[i0]], t0=t[i0], t1=t[i1 - 1], w0=w0, w1=w1,
                         use=reason == "", reason=reason))
    # 이웃한 같은 종류 조각(짧은 조각을 건너뛰며 생긴 것)은 합친다
    merged = []
    for s in segs:
        if merged and merged[-1]["kind"] == s["kind"] and s["t0"] - merged[-1]["t1"] < 1.5:
            merged[-1].update(t1=s["t1"], w1=s["w1"])
            continue
        merged.append(s)
    return merged, centers


# ---------------------------------------------------------------- 구간별 계산
def window(t, v, s):
    m = (t >= s["w0"]) & (t <= s["w1"])
    return t[m], v[m]


def trim(x, fs, sec=0.5):
    n = int(fs * sec)
    return x[n:-n] if len(x) > 4 * n else x


def heart_rate(f, fs):
    fr, amp = spectrum(f, fs)
    m = (fr >= HR_RANGE[0]) & (fr <= HR_RANGE[1])
    return fr[m][np.argmax(amp[m])]


def fund_width(x, fs, hr):
    g = trim(bandpass(x, fs, max(0.4, hr - FUND_HALF), hr + FUND_HALF), fs)
    return np.percentile(g, 97.5) - np.percentile(g, 2.5)


def beat_amplitude(tt, f, fs, hr):
    prom = 0.5 * np.std(f)
    dist = max(1, int(fs * 0.6 / hr))
    peaks, _ = find_peaks(f, distance=dist, prominence=prom)
    troughs, _ = find_peaks(-f, distance=dist, prominence=prom)
    amps = [f[p] - f[troughs[troughs < p][-1]] for p in peaks if np.any(troughs < p)]
    bpm = 60 / np.median(np.diff(tt[peaks])) if len(peaks) > 2 else np.nan
    return (np.median(amps) if amps else np.nan), bpm


def band_rms(x, fs, lo, hi):
    f, p = welch(x - x.mean(), fs, nperseg=min(len(x), 4096))
    m = (f >= lo) & (f < hi)
    return np.sqrt(np.trapezoid(p[m], f[m])) if m.sum() > 1 else np.nan


def analyze_file(path, led, mode="onoff", red_level="lower"):
    t, v = load(path)
    fs = (len(t) - 1) / (t[-1] - t[0])
    segs, centers = find_segments(t, v, fs, mode or "onoff", red_level or "lower")
    if (mode or "onoff") == "onoff":
        for s in segs:
            if s["kind"] == "on":
                s["kind"] = led

    for s in segs:
        tt, x = window(t, v, s)
        s["mean_V"] = x.mean()
        f = bandpass(x, fs, *BAND)
        s["inband_mV"] = trim(f, fs).std() * 1e3
        s["_x"], s["_f"], s["_tt"] = x, f, tt
        if s["kind"] != "off" and s["use"]:
            s["hr_fft_bpm"] = heart_rate(f, fs) * 60

    kinds = sorted({s["kind"] for s in segs if s["kind"] != "off"})
    offs = [s for s in segs if s["kind"] == "off"]
    used_offs = [s for s in offs if s["use"]]
    summary = {}
    for kind in kinds:
        ons = [s for s in segs if s["kind"] == kind and s["use"]]
        if not ons:
            continue
        hr = np.median([s["hr_fft_bpm"] for s in ons]) / 60
        noise = np.median([fund_width(s["_x"], fs, hr) for s in used_offs]) if used_offs else 0.0
        for s in ons:
            before = [o for o in offs if o["t1"] <= s["t0"] + 0.5]
            after = [o for o in offs if o["t0"] >= s["t1"] - 0.5]
            near = ([before[-1]] if before else []) + ([after[0]] if after else [])
            off_v = np.mean([o["mean_V"] for o in near]) if near else np.mean([o["mean_V"] for o in offs])
            s["off_V"] = off_v
            s["dc_mV"] = (off_v - s["mean_V"]) * 1e3
            fund = fund_width(s["_x"], fs, hr)
            beat, bpm = beat_amplitude(s["_tt"], s["_f"], fs, hr)
            ft = trim(s["_f"], fs)
            s["ac_fund_mV"] = fund * 1e3
            s["ac_fund_corr_mV"] = np.sqrt(max(fund**2 - noise**2, 0.0)) * 1e3
            s["ac_beat_mV"] = beat * 1e3
            s["ac_maxmin_mV"] = (ft.max() - ft.min()) * 1e3
            s["hr_peaks_bpm"] = bpm
        off_in = np.median([o["inband_mV"] for o in used_offs]) if used_offs else np.nan
        noise_x = np.concatenate([o["_x"] - o["_x"].mean() for o in used_offs]) if used_offs else None
        summary[kind] = dict(
            n_seg=len(ons),
            off_V=np.median([s["off_V"] for s in ons]),
            on_V=np.median([s["mean_V"] for s in ons]),
            dc_mV=np.median([s["dc_mV"] for s in ons]),
            hr_bpm=hr * 60,
            noise_fund_mV=noise * 1e3,
            snr_inband=np.median([s["inband_mV"] for s in ons]) / off_in if off_in else np.nan,
            ratios={m: np.array([s[f"ac_{m}_mV"] / s["dc_mV"] for s in ons]) for m in METHODS},
            ratios_noOFF=np.array([s["ac_fund_mV"] / (s["mean_V"] * 1e3) for s in ons]),
            **{f"ac_{m}_mV": np.nanmedian([s[f"ac_{m}_mV"] for s in ons]) for m in METHODS},
        )
        if noise_x is not None:
            summary[kind]["noise_bands_mV"] = {
                "0.5-8 Hz": np.median([band_rms(o["_x"], fs, 0.5, 8) for o in used_offs]) * 1e3,
                "55-65 Hz": np.median([band_rms(o["_x"], fs, 55, 65) for o in used_offs]) * 1e3,
                ">70 Hz": np.median([band_rms(o["_x"], fs, 70, fs / 2) for o in used_offs]) * 1e3,
            }
    step = np.min(np.diff(np.unique(v))) * 1e3
    return dict(path=Path(path), t=t, v=v, fs=fs, segs=segs, summary=summary, step_mV=step, centers=centers)


# ---------------------------------------------------------------- 그림
def plot_file(res, out):
    t, v, fs, segs = res["t"], res["v"], res["fs"], res["segs"]
    fig, ax = plt.subplots(3, 1, figsize=(11, 9.5), layout="constrained")
    ax[0].plot(t, v, lw=0.5, color="0.2")
    for s in segs:
        c = COLORS.get(s["kind"], "tab:green")
        ax[0].axvspan(s["w0"], s["w1"], color=c, alpha=0.18 if s["use"] else 0.05, lw=0)
    ax[0].set(title=f"{res['path'].name}: raw (shaded = analysed window, pale = excluded)", xlabel="Time (s)",
              ylabel="CH1 (V)")
    for s in segs:
        if s["use"]:
            ax[1].plot(s["_tt"], s["_f"] * 1e3, lw=0.7, color=COLORS.get(s["kind"], "tab:green"))
    ax[1].set(title="0.5-8 Hz band-pass per segment (colour = LED on, grey = LED off)", xlabel="Time (s)",
              ylabel="mV")
    for kind in sorted({s["kind"] for s in segs}):
        spectra = []
        for s in segs:
            if s["kind"] == kind and s["use"]:
                f, p = welch(s["_x"] - s["_x"].mean(), fs, nperseg=int(fs * 4))
                spectra.append(np.sqrt(p))
        if spectra:
            n = min(len(x) for x in spectra)
            m = (f[:n] > 0.3) & (f[:n] < 10)
            ax[2].semilogy(f[:n][m], np.mean([x[:n] for x in spectra], axis=0)[m] * 1e3,
                           color=COLORS.get(kind, "tab:green"), label=f"{kind} (mean of {len(spectra)} segments)")
    for kind, sm in res["summary"].items():
        ax[2].axvline(sm["hr_bpm"] / 60, color=COLORS.get(kind), ls="--", lw=0.8)
    ax[2].set(title="Amplitude spectral density (dashed = detected heart rate)", xlabel="Hz", ylabel="mV/sqrt(Hz)")
    ax[2].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
    fig.savefig(out, dpi=120)
    plt.close(fig)


def plot_runs(runs, out):
    if not runs:
        return
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    labels = list(METHODS) + ["noOFF"]
    width = 0.8 / len(runs)
    for i, r in enumerate(runs):
        x = np.arange(len(labels)) + (i - (len(runs) - 1) / 2) * width
        vals = [r[f"R_{m}"] for m in METHODS] + [r["R_noOFF"]]
        lo = [r[f"R_{m}"] - r[f"R_{m}_min"] for m in METHODS] + [0]
        hi = [r[f"R_{m}_max"] - r[f"R_{m}"] for m in METHODS] + [0]
        ax.bar(x, vals, width * 0.9, yerr=[lo, hi], capsize=3, label=r["run"])
    ax.axhspan(0.47, 0.63, color="tab:green", alpha=0.15, label="healthy adult (SpO2 95-99%)")
    ax.axhline(0.4, color="k", ls=":", lw=0.8)
    ax.set_xticks(np.arange(len(labels)), labels)
    ax.set(ylabel="R", title="R by AC method (error bar = min-max over segment pairs); dotted = formula lower limit 0.4")
    ax.set_yscale("log")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    fig.savefig(out, dpi=120)
    plt.close(fig)


# ---------------------------------------------------------------- 실행
def read_csv(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{x:.4g}" if isinstance(x, (float, np.floating)) else x) for k, x in r.items()})


def pair(run, red, ir):
    row = dict(run=run)
    for m in METHODS:
        rr, ri = red["ratios"][m], ir["ratios"][m]
        rr, ri = rr[np.isfinite(rr)], ri[np.isfinite(ri)]
        R = np.median(rr) / np.median(ri)
        allpairs = (rr[:, None] / ri[None, :]).ravel()
        row[f"R_{m}"] = R
        row[f"R_{m}_min"] = allpairs.min()
        row[f"R_{m}_max"] = allpairs.max()
        row[f"SpO2_{m}"] = spo2(R) if r_valid(R) else np.nan
    R = np.median(red["ratios_noOFF"]) / np.median(ir["ratios_noOFF"])
    row["R_noOFF"] = R
    row["SpO2_noOFF"] = spo2(R) if r_valid(R) else np.nan
    row["HR_red_bpm"], row["HR_ir_bpm"] = red["hr_bpm"], ir["hr_bpm"]
    return row


def main():
    ap = argparse.ArgumentParser(description="PPG Red/IR 분석")
    ap.add_argument("--files", default=ROOT / "data/files.csv")
    ap.add_argument("--runs", default=ROOT / "data/runs.csv")
    ap.add_argument("--raw", default=ROOT / "data/raw")
    ap.add_argument("--out", default=ROOT / "results")
    ap.add_argument("--file", help="파일 하나만 분석")
    ap.add_argument("--led", choices=("red", "ir"), help="--file과 함께: 켠 LED")
    ap.add_argument("--mode", default="onoff", choices=("onoff", "pulse"))
    ap.add_argument("--red-level", default="lower", choices=("lower", "upper"))
    a = ap.parse_args()
    out = Path(a.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)

    if a.file:
        res = analyze_file(a.file, a.led or "on", a.mode, a.red_level)
        plot_file(res, out / "figures" / f"{Path(a.file).stem}.png")
        for kind, s in res["summary"].items():
            print(f"{kind}: DC {s['dc_mV']:.1f} mV, AC fund {s['ac_fund_mV']:.2f} (corr {s['ac_fund_corr_mV']:.2f}), "
                  f"beat {s['ac_beat_mV']:.2f}, maxmin {s['ac_maxmin_mV']:.2f} mV, HR {s['hr_bpm']:.0f} BPM, "
                  f"SNR {s['snr_inband']:.2f}, segments {s['n_seg']}")
        if res["summary"].keys() >= {"red", "ir"}:
            r = pair("this file", res["summary"]["red"], res["summary"]["ir"])
            print(f"R(fund) {r['R_fund']:.3f} -> SpO2 {r['SpO2_fund']:.1f}%")
        return

    results, seg_rows, file_rows, noise_rows = {}, [], [], []
    for row in read_csv(a.files):
        if row["analyze"].strip().lower() != "yes":
            continue
        res = analyze_file(Path(a.raw) / row["file"], row["led"], row["mode"] or "onoff", row["red_level"] or "lower")
        results[row["file"]] = res
        plot_file(res, out / "figures" / f"{Path(row['file']).stem}.png")
        for i, s in enumerate(res["segs"]):
            seg_rows.append(dict(file=row["file"], seg=i, kind=s["kind"], t0=s["t0"], t1=s["t1"], used=s["use"],
                                 excluded_reason=s["reason"], mean_V=s["mean_V"], inband_rms_mV=s["inband_mV"],
                                 **{k: s.get(k, "") for k in ("off_V", "dc_mV", "ac_fund_mV", "ac_fund_corr_mV",
                                                               "ac_beat_mV", "ac_maxmin_mV", "hr_fft_bpm",
                                                               "hr_peaks_bpm")}))
        for kind, s in res["summary"].items():
            file_rows.append(dict(file=row["file"], led=kind, n_seg=s["n_seg"], off_V=s["off_V"], on_V=s["on_V"],
                                  dc_mV=s["dc_mV"], **{f"ac_{m}_mV": s[f"ac_{m}_mV"] for m in METHODS},
                                  acdc_fund_pct=np.median(s["ratios"]["fund"]) * 100, hr_bpm=s["hr_bpm"],
                                  snr_inband=s["snr_inband"], adc_step_mV=res["step_mV"], note=row["note"]))
            if "noise_bands_mV" in s:
                noise_rows.append(dict(file=row["file"], adc_step_mV=res["step_mV"],
                                       **{f"off_rms_{k}_mV": x for k, x in s["noise_bands_mV"].items()}))
        print(f"분석: {row['file']}")

    runs = []
    for row in read_csv(a.runs):
        red = results.get(row["red"], {}).get("summary", {}).get("red")
        ir = results.get(row["ir"], {}).get("summary", {}).get("ir")
        if red is None or ir is None:
            print(f"건너뜀: {row['run']} (Red 또는 IR 결과 없음)")
            continue
        r = pair(row["run"], red, ir)
        r["red_file"], r["ir_file"], r["note"] = row["red"], row["ir"], row["note"]
        runs.append(r)

    write_csv(out / "segments.csv", seg_rows)
    write_csv(out / "files_summary.csv", file_rows)
    write_csv(out / "noise.csv", noise_rows)
    write_csv(out / "runs.csv", runs)
    plot_runs(runs, out / "figures" / "runs_R.png")
    write_summary(out / "summary.md", file_rows, runs, noise_rows)
    print(f"\n저장: {out}")
    print((out / "summary.md").read_text(encoding="utf-8"))


def fmt(x, d=2):
    return "-" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{d}f}"


def write_summary(path, files, runs, noise):
    L = ["# 분석 결과 요약", "", "자동 생성: `python src/analyze_ppg.py`", "",
         "## 파일별 (점등 구간 중앙값)", "",
         "| 파일 | LED | 구간 | OFF (V) | DC (mV) | AC 기본파 | AC 보정 | AC 박동 | AC max-min | AC/DC (%) | 맥박 (BPM) | SNR |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for f in files:
        L.append(f"| {f['file']} | {f['led']} | {f['n_seg']} | {fmt(f['off_V'], 3)} | {fmt(f['dc_mV'], 0)} | "
                 f"{fmt(f['ac_fund_mV'])} | {fmt(f['ac_fund_corr_mV'])} | {fmt(f['ac_beat_mV'])} | "
                 f"{fmt(f['ac_maxmin_mV'])} | {fmt(f['acdc_fund_pct'], 3)} | {fmt(f['hr_bpm'], 0)} | {fmt(f['snr_inband'])} |")
    L += ["", "AC 단위는 mV. SNR = 점등 구간과 LED OFF 구간의 0.5-8 Hz 성분 크기 비.", "",
          "## Red/IR 짝별 R과 SpO₂", "",
          "| 짝 | R 기본파 | R 보정 | R 박동 | R max-min | R (OFF 안 뺌) | SpO₂ 기본파 | SpO₂ 보정 | 맥박 Red/IR | 비고 |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in runs:
        L.append(f"| {r['run']} | {fmt(r['R_fund'], 3)} ({fmt(r['R_fund_min'])}-{fmt(r['R_fund_max'])}) | "
                 f"{fmt(r['R_fund_corr'], 3)} | {fmt(r['R_beat'], 3)} | {fmt(r['R_maxmin'], 3)} | {fmt(r['R_noOFF'], 3)} | "
                 f"{fmt(r['SpO2_fund'], 1)} | {fmt(r['SpO2_fund_corr'], 1)} | "
                 f"{fmt(r['HR_red_bpm'], 0)}/{fmt(r['HR_ir_bpm'], 0)} | {r['note']} |")
    L += ["", "괄호 = 구간 짝 전체의 최소-최대. SpO₂ '-' = R이 경험식 범위(0.4-3.4) 밖.", "",
          "## LED OFF 구간 잡음 (rms, mV)", "",
          "| 파일 | ADC 간격 (mV) | 0.5-8 Hz | 55-65 Hz | >70 Hz |", "|---|---|---|---|---|"]
    for n in noise:
        L.append(f"| {n['file']} | {fmt(n['adc_step_mV'])} | {fmt(n['off_rms_0.5-8 Hz_mV'])} | "
                 f"{fmt(n['off_rms_55-65 Hz_mV'])} | {fmt(n['off_rms_>70 Hz_mV'])} |")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
