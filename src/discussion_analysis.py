"""결과레포트의 분석질문(필터, 신호, 값)에 필요한 수치를 최종 측정 데이터에서 계산합니다.

    python src/discussion_analysis.py

계산하는 것 (모두 최종 측정 6개 파일, Red 16구간 / IR 12구간)
  1. AC를 구하는 방법별 R과, 같은 방법을 LED 꺼짐 구간(맥박 없음)에 적용했을 때 나오는 값(잡음 바닥)
  2. 대역통과 범위를 바꿨을 때의 R
  3. 회로 필터를 달았다고 가정했을 때의 R: 기록된 원본에 LAB 8 LPF(약 9.7 Hz), HPF 0.5 Hz의
     아날로그 전달함수를 한 방향(인과)으로 적용한다
  4. LED를 끈 전압을 빼지 않았을 때의 R
  5. LED 파장(620/940 nm)을 넣은 Beer-Lambert 이론식의 SpO2 (참고값)
  6. LED 전류, 잡음, 점등 중 전압 흐름
  7. 구간을 다르게 골랐을 때의 R (IR 3회차 제외, 튄 구간 제외, IR을 Red 구간 길이로 자름)

출력: results/discussion.md, results/discussion_*.csv, results/figures/report_*.png
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.signal import bilinear, find_peaks, freqs, lfilter, lfilter_zi, welch

from analyze_ppg import (BAND, ROOT, analyze_file, band_rms, beat_amplitude, fund_width, read_csv, spo2, trim,
                         write_csv)
from filter_example import bandpass

plt.rcParams.update({"font.family": "Malgun Gothic", "axes.unicode_minus": False, "font.size": 8.5,
                     "axes.titlesize": 9, "axes.grid": True, "grid.alpha": 0.3})
OUT, FIG = ROOT / "results", ROOT / "results/figures"
C = {"red": "#d62728", "ir": "#1f77b4", "off": "0.55"}
NAME = {"red": "Red", "ir": "IR", "off": "꺼짐"}
DPI = 220

# 몰흡광계수 (cm^-1/M): S. Prahl, Tabulated Molar Extinction Coefficient for Hemoglobin in Water, OMLC
EPS = {616: (1110.0, 7344.8), 620: (942.0, 6509.6), 624: (774.0, 5906.8), 660: (319.6, 3226.56),
       940: (1214.0, 693.44)}     # 파장: (O2Hb, Hb)

# LAB 8에서 만든 Sallen-Key LPF (R 240k, C 0.047u/0.1u)와 1차 HPF 0.5 Hz
R_SK, C18, C19 = 240e3, 0.047e-6, 0.1e-6
LPF = ([1.0], [R_SK**2 * C18 * C19, 2 * R_SK * C18, 1.0])
W_HP = 2 * np.pi * 0.5
HPF = ([1.0, 0.0], [1.0, W_HP])


def theory_spo2(R, red=620, ir=940):
    o1, h1 = EPS[red]
    o2, h2 = EPS[ir]
    return 100 * (h1 - R * h2) / ((h1 - o1) + R * (o2 - h2))


def theory_r(s, red=620, ir=940):
    o1, h1 = EPS[red]
    o2, h2 = EPS[ir]
    return (h1 + s * (o1 - h1)) / (h2 + s * (o2 - h2))


def causal(tf, x, fs):
    """회로처럼 앞에서 뒤로 한 번만 통과. 시작값에서 정상상태라고 두고 시작한다."""
    b, a = bilinear(*tf, fs)
    return lfilter(b, a, x, zi=lfilter_zi(b, a) * x[0])[0]


def ac_of(x, fs, hr, method, band=BAND, half=0.3):
    """구간 하나의 AC (mV). hr은 Hz."""
    if method == "fund":
        g = trim(bandpass(x, fs, max(0.4, hr - half), hr + half), fs)
        return (np.percentile(g, 97.5) - np.percentile(g, 2.5)) * 1e3
    f = bandpass(x, fs, *band)
    if method == "beat":
        return beat_amplitude(np.arange(len(x)) / fs, f, fs, hr)[0] * 1e3
    f = trim(f, fs)
    return (f.max() - f.min()) * 1e3


def main():
    runs = [r for r in read_csv(ROOT / "data/runs.csv") if r["run"].startswith("final")]
    files = {"red": [analyze_file(ROOT / "data/raw" / r["red"], "red") for r in runs],
             "ir": [analyze_file(ROOT / "data/raw" / r["ir"], "ir") for r in runs]}
    on = {k: [(res, s) for res in files[k] for s in res["segs"] if s["kind"] == k and s["use"]] for k in files}
    off = {k: [(res, s) for res in files[k] for s in res["segs"] if s["kind"] == "off" and s["use"]] for k in files}
    hr_of = lambda res, k: res["summary"][k]["hr_bpm"] / 60
    L = ["# 분석질문용 추가 계산", "", "자동 생성: `python src/discussion_analysis.py` (최종 측정 Red 16구간, IR 12구간)", ""]

    def pooled(fn):
        """fn(res, seg, kind) -> AC(mV). 파장별 AC/DC 중앙값(%)과 R."""
        p = {k: np.array([fn(res, s, k) / s["dc_mV"] * 100 for res, s in on[k]]) for k in on}
        return np.median(p["red"]), np.median(p["ir"]), np.median(p["red"]) / np.median(p["ir"]), p

    # ------------------------------------------------ 1. AC 방법별
    rows, per_run = [], {}
    keys = {"fund": "맥박 주파수 성분의 폭", "beat": "박동마다 골-봉우리", "maxmin": "최댓값-최솟값"}
    for m in keys:
        a, b, R, p = pooled(lambda res, s, k: s[f"ac_{m}_mV"])
        floor = {k: np.median([ac_of(s["_x"], res["fs"], hr_of(res, k), m) for res, s in off[k]]) for k in off}
        ac = {k: np.median([s[f"ac_{m}_mV"] for _, s in on[k]]) for k in on}
        runR = []
        for i in range(len(runs)):
            x = {k: np.median([s[f"ac_{m}_mV"] / s["dc_mV"] for res, s in on[k] if res is files[k][i]]) for k in on}
            runR.append(x["red"] / x["ir"])
        per_run[m] = runR
        rows.append(dict(method=m, desc=keys[m], AC_red_mV=ac["red"], AC_ir_mV=ac["ir"], noise_red_mV=floor["red"],
                         noise_ir_mV=floor["ir"], noise_over_AC_red_pct=floor["red"] / ac["red"] * 100,
                         noise_over_AC_ir_pct=floor["ir"] / ac["ir"] * 100, red_pct=a, ir_pct=b, R=R, SpO2=spo2(R),
                         R_run1=runR[0], R_run2=runR[1], R_run3=runR[2]))
    a, b, R, _ = pooled(lambda res, s, k: s["ac_fund_corr_mV"])
    rows.append(dict(method="fund_corr", desc="맥박 주파수 성분에서 꺼짐 잡음을 제곱으로 뺌", red_pct=a, ir_pct=b, R=R, SpO2=spo2(R),
                     AC_red_mV=np.median([s["ac_fund_corr_mV"] for _, s in on["red"]]),
                     AC_ir_mV=np.median([s["ac_fund_corr_mV"] for _, s in on["ir"]])))
    for r in rows:                      # csv 열을 맞춘다
        for k in rows[0]:
            r.setdefault(k, "")
    write_csv(OUT / "discussion_ac_method.csv", rows)
    L += ["## 1. AC를 구하는 방법", "",
          "| 방법 | AC Red (mV) | AC IR (mV) | 꺼짐 구간에 적용 Red/IR (mV) | 꺼짐/AC Red/IR (%) | R | SpO2 (%) | 회차별 R |",
          "|---|---|---|---|---|---|---|---|"]
    for r in rows[:3]:
        L.append(f"| {r['desc']} | {r['AC_red_mV']:.2f} | {r['AC_ir_mV']:.2f} | {r['noise_red_mV']:.2f} / {r['noise_ir_mV']:.2f} | "
                 f"{r['noise_over_AC_red_pct']:.0f} / {r['noise_over_AC_ir_pct']:.0f} | {r['R']:.3f} | {r['SpO2']:.1f} | "
                 f"{r['R_run1']:.2f} / {r['R_run2']:.2f} / {r['R_run3']:.2f} |")
    r = rows[3]
    L += [f"| {r['desc']} | {r['AC_red_mV']:.2f} | {r['AC_ir_mV']:.2f} | | | {r['R']:.3f} | {r['SpO2']:.1f} | |", ""]
    main_R = rows[0]["R"]

    # ------------------------------------------------ 2. 대역을 바꿨을 때
    L += ["## 2. 디지털 필터의 범위를 바꿨을 때", "", "| 방법 | 범위 | AC Red (mV) | AC IR (mV) | R | SpO2 (%) |", "|---|---|---|---|---|---|"]
    sweep = []
    for m, bands in (("maxmin", [(0.5, 4), (0.5, 8), (0.5, 20), (0.5, 100)]), ("fund", [0.2, 0.3, 0.5])):
        for bnd in bands:
            kw = dict(half=bnd) if m == "fund" else dict(band=bnd)
            label = f"맥박 ±{bnd} Hz" if m == "fund" else f"{bnd[0]}-{bnd[1]} Hz"
            ac = {k: [ac_of(s["_x"], res["fs"], hr_of(res, k), m, **kw) for res, s in on[k]] for k in on}
            p = {k: np.median(np.array(ac[k]) / [s["dc_mV"] for _, s in on[k]]) for k in on}
            R = p["red"] / p["ir"]
            sweep.append(dict(method=m, band=label, AC_red_mV=np.median(ac["red"]), AC_ir_mV=np.median(ac["ir"]), R=R, SpO2=spo2(R)))
            L.append(f"| {keys[m]} | {label} | {np.median(ac['red']):.2f} | {np.median(ac['ir']):.2f} | {R:.3f} | {spo2(R):.1f} |")
    write_csv(OUT / "discussion_band.csv", sweep)

    # ------------------------------------------------ 3. 회로 필터를 달았다면
    L += ["", "## 3. 기록된 원본에 회로 필터의 전달함수를 적용했을 때 (그 뒤 처리는 같음)", "",
          "| 구성 | AC Red (mV) | AC IR (mV) | 꺼짐 0.5-8 Hz rms (mV) | 꺼짐 70 Hz 이상 rms (mV) | R | SpO2 (%) |", "|---|---|---|---|---|---|---|"]
    hw = []
    for label, chain in (("회로 필터 없음", []), ("LPF 9.7 Hz", [LPF]), ("HPF 0.5 Hz + LPF 9.7 Hz", [HPF, LPF])):
        ac, n_in, n_hi = {}, [], []
        for k in on:
            vals = []
            for res in files[k]:
                y = res["v"]
                for tf in chain:
                    y = causal(tf, y, res["fs"])
                # HPF가 있으면 전환 뒤 과도응답이 남으므로 2초를 더 버린다
                extra = 2.0 if HPF in chain else 0.0
                for s in res["segs"]:
                    if not s["use"]:
                        continue
                    m = (res["t"] >= s["w0"] + extra) & (res["t"] <= s["w1"])
                    if s["kind"] == k:
                        vals.append(ac_of(y[m], res["fs"], hr_of(res, k), "fund") / s["dc_mV"] * 100)
                        s.setdefault("_hw", {})[label] = ac_of(y[m], res["fs"], hr_of(res, k), "fund")
                    elif not extra:
                        n_in.append(band_rms(y[m], res["fs"], 0.5, 8) * 1e3)
                        n_hi.append(band_rms(y[m], res["fs"], 70, res["fs"] / 2) * 1e3)
            ac[k] = np.array(vals)
        R = np.median(ac["red"]) / np.median(ac["ir"])
        mv = {k: np.median([s["_hw"][label] for _, s in on[k]]) for k in on}
        row = dict(config=label, AC_red_mV=mv["red"], AC_ir_mV=mv["ir"], off_inband_mV=np.median(n_in) if n_in else "",
                   off_hi_mV=np.median(n_hi) if n_hi else "", R=R, SpO2=spo2(R))
        hw.append(row)
        L.append(f"| {label} | {mv['red']:.2f} | {mv['ir']:.2f} | {f'{np.median(n_in):.2f}' if n_in else '-'} | "
                 f"{f'{np.median(n_hi):.4f}' if n_hi else '-'} | {R:.3f} | {spo2(R):.1f} |")
    write_csv(OUT / "discussion_hw_filter.csv", hw)
    f_hr = 1.2
    _, h_l = freqs(*LPF, worN=[2 * np.pi * f_hr])
    _, h_h = freqs(*HPF, worN=[2 * np.pi * f_hr])
    for nm, h in (("LPF 9.7 Hz", h_l[0]), ("HPF 0.5 Hz", h_h[0])):
        L.append(f"\n- {f_hr} Hz에서 {nm}: 크기 {abs(h):.3f}, 위상 {np.degrees(np.angle(h)):+.1f}도 "
                 f"(시간으로 {-np.angle(h) / (2 * np.pi * f_hr) * 1e3:+.0f} ms, +는 늦음)")
    tau = 1 / W_HP
    for k in on:
        dc, acx = np.median([s["dc_mV"] for _, s in on[k]]), np.median([s["ac_fund_mV"] for _, s in on[k]])
        L.append(f"- HPF 0.5 Hz, {NAME[k]} 전환 계단 {dc:.0f} mV가 AC({acx:.1f} mV)의 10 % 아래로 줄어드는 시간 {tau * np.log(dc / (0.1 * acx)):.2f} s")

    # ------------------------------------------------ 4. OFF를 빼지 않으면
    L += ["", "## 4. LED를 끈 전압을 빼지 않으면 (DC = 점등 전압 그대로)", "", "| | OFF를 뺀 R | SpO2 (%) | 빼지 않은 R | SpO2 (%) |", "|---|---|---|---|---|"]
    no = []
    for i, r in enumerate(runs + [dict(run="통합")]):
        sel = {k: [(res, s) for res, s in on[k] if i == len(runs) or res is files[k][i]] for k in on}
        med = lambda k, f: np.median([f(s) for _, s in sel[k]])
        R1 = med("red", lambda s: s["ac_fund_mV"] / s["dc_mV"]) / med("ir", lambda s: s["ac_fund_mV"] / s["dc_mV"])
        R2 = med("red", lambda s: s["ac_fund_mV"] / s["mean_V"]) / med("ir", lambda s: s["ac_fund_mV"] / s["mean_V"])
        ratio = med("red", lambda s: s["ac_fund_mV"]) / med("ir", lambda s: s["ac_fund_mV"])
        no.append(dict(run=r["run"], R=R1, SpO2=spo2(R1), R_noOFF=R2, SpO2_noOFF=spo2(R2), AC_red_over_AC_ir=ratio))
        L.append(f"| {r['run']} | {R1:.3f} | {spo2(R1):.1f} | {R2:.3f} | {spo2(R2):.1f} |")
    write_csv(OUT / "discussion_no_off.csv", no)
    L.append(f"\n- 통합에서 AC_Red/AC_IR(DC로 나누지 않은 비) = {no[-1]['AC_red_over_AC_ir']:.3f}")

    L += ["", "같은 Red 7 V에서 센서에 닿는 빛의 양이 달랐던 예비 측정 두 번 (빛의 양이 달라도 AC/DC가 유지되는가)", "",
          "| 파일 | DC (mV) | AC (mV) | AC/DC, OFF를 뺌 (%) | 잡음까지 제곱으로 뺀 AC/DC (%) | AC/점등 전압, OFF를 빼지 않음 (%) |", "|---|---|---|---|---|---|"]
    for f in ("m05_red_7V.csv", "m06_red_7V.csv"):
        x = analyze_file(ROOT / "data/raw" / f, "red")["summary"]["red"]
        L.append(f"| {f} | {x['dc_mV']:.1f} | {x['ac_fund_mV']:.2f} | {np.median(x['ratios']['fund']) * 100:.2f} | "
                 f"{np.median(x['ratios']['fund_corr']) * 100:.2f} | "
                 f"{np.median(x['ratios_noOFF']) * 100:.3f} |")

    # ------------------------------------------------ 5. 파장
    L += ["", "## 5. 파장을 넣은 Beer-Lambert 이론식 (참고값)", "", "| R | 경험식 | 이론 660/940 nm | 이론 620/940 nm |", "|---|---|---|---|"]
    lo_hi = read_csv(OUT / "final_runs.csv")
    pool = [x for x in lo_hi if x["run"] == "통합"][0]
    wl = []
    for nm, R in [(r["run"], x["R"]) for r, x in zip(runs, no)] + [("통합", main_R), ("통합 하한", float(pool["R_lo"])),
                                                                   ("통합 상한", float(pool["R_hi"]))]:
        wl.append(dict(name=nm, R=R, empirical=spo2(R), theory_660_940=theory_spo2(R, 660), theory_620_940=theory_spo2(R, 620)))
        L.append(f"| {nm} {R:.3f} | {spo2(R):.1f} | {theory_spo2(R, 660):.1f} | {theory_spo2(R, 620):.1f} |")
    write_csv(OUT / "discussion_wavelength.csv", wl)
    L.append("")
    for s_ in (0.95, 0.97, 0.99):
        L.append(f"- SpO2 {s_ * 100:.0f} %일 때 이론 R: 660/940 nm {theory_r(s_, 660):.3f}, 620/940 nm {theory_r(s_, 620):.3f}")

    L.append(f"- 통합 R에서 Red 파장이 616 nm면 {theory_spo2(main_R, 616):.1f} %, 624 nm면 {theory_spo2(main_R, 624):.1f} %")

    # ------------------------------------------------ 6. 전류, 잡음, 흐름
    L += ["", "## 6. LED 전류, 잡음, 점등 중 전압 흐름", "", "LED 하나의 전류 I = (V - Vf) / (330 + 50n). n은 AFG 채널 하나에 병렬로 단 LED 수(Red 2, IR 1), 50 Ω은 AFG 출력 저항,",
          "Vf는 Red 2.0 V, IR 1.3 V로 가정", ""]
    for nm, v, vf, n in (("Red 7 V, LED 2개", 7, 2.0, 2), ("Red 7 V, LED 1개", 7, 2.0, 1), ("Red 8 V, LED 2개", 8, 2.0, 2),
                         ("IR 5 V", 5, 1.3, 1), ("IR 8.5 V", 8.5, 1.3, 1), ("IR 9 V", 9, 1.3, 1)):
        i = (v - vf) / (330 + 50 * n)
        L.append(f"- {nm}: {i * 1e3:.1f} mA (채널 합 {n * i * 1e3:.1f} mA), 저항 330 Ω의 소비전력 {i**2 * 330 * 1e3:.0f} mW, "
                 f"20 mA가 되는 저항 {(v - vf) / 20e-3 - 50 * n:.0f} Ω")
    for k in on:
        inb = [band_rms(s["_x"], res["fs"], 0.5, 8) * 1e3 for res, s in off[k]]
        slope = [np.polyfit(s["_tt"] - s["_tt"][0], s["_x"], 1)[0] * 1e3 * (s["_tt"][-1] - s["_tt"][0]) for _, s in on[k]]
        L.append(f"- {NAME[k]}: 꺼짐 0.5-8 Hz 잡음 {min(inb):.2f}-{max(inb):.2f} mV rms (중앙값 {np.median(inb):.2f}), "
                 f"점등 구간 안에서 기준선이 흐른 크기 중앙값 {np.median(np.abs(slope)):.1f} mV (최대 {max(np.abs(slope)):.1f})")
    for k in on:
        for res in files[k]:
            d = [s["dc_mV"] for _, s in on[k] if _ is res]
            pk = [s["hr_peaks_bpm"] for _, s in on[k] if _ is res]
            x = res["summary"][k]
            L.append(f"- {res['path'].name}: DC 첫 {d[0]:.1f} / 끝 {d[-1]:.1f} mV, 봉우리 간격 맥박 중앙값 {np.median(pk):.1f} BPM "
                     f"({min(pk):.1f}-{max(pk):.1f}), 스펙트럼 맥박 {x['hr_bpm']:.1f} BPM, 구간 R용 AC/DC 변동계수 "
                     f"{np.std(x['ratios']['fund'], ddof=1) / np.mean(x['ratios']['fund']) * 100:.0f} %")
    # ------------------------------------------------ 7. 구간 선택
    L += ["", "## 7. 구간을 다르게 골랐을 때의 통합 R", "", "| 조건 | IR 구간 수 | R | SpO2 (%) |", "|---|---|---|---|"]
    red_ratio = np.median([s["ac_fund_mV"] / s["dc_mV"] for _, s in on["red"]])
    red_len = np.median([s["_tt"][-1] - s["_tt"][0] for _, s in on["red"]])

    def ir_ratio(keep=lambda res, s: True, cut=None):
        r = []
        for res, s in on["ir"]:
            if not keep(res, s):
                continue
            if cut is None:
                r.append(s["ac_fund_mV"] / s["dc_mV"])
            else:
                m = s["_tt"] - s["_tt"][0] <= cut
                dc = (s["off_V"] - s["_x"][m].mean()) * 1e3
                r.append(fund_width(s["_x"][m], res["fs"], res["summary"]["ir"]["hr_bpm"] / 60) * 1e3 / dc)
        return r

    for nm, r in (("모든 구간 (대표값)", ir_ratio()),
                  ("IR 3회차(f04_ir) 제외", ir_ratio(lambda res, s: res is not files["ir"][2])),
                  ("IR 1회차의 튄 구간(-34 s 부근) 제외",
                   ir_ratio(lambda res, s: not (res is files["ir"][0] and s["t0"] < -33.75 < s["t1"]))),
                  (f"IR 구간을 Red와 같은 {red_len:.1f}초로 자름", ir_ratio(cut=red_len))):
        R = red_ratio / np.median(r)
        L.append(f"| {nm} | {len(r)} | {R:.3f} | {spo2(R):.1f} |")
    (OUT / "discussion.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    figures(runs, files, on, rows, per_run, main_R, pool, no)


# ---------------------------------------------------------------- 레포트용 그림
def figures(runs, files, on, rows, per_run, main_R, pool, no):
    # (a) 원본 파형 6개
    fig, axs = plt.subplots(3, 2, figsize=(7.2, 6.6), layout="constrained", sharex=True)
    for j, k in enumerate(("red", "ir")):
        for i, res in enumerate(files[k]):
            a, sm = axs[i, j], res["summary"][k]
            a.plot(res["t"], res["v"], lw=0.35, color="0.2")
            for s in res["segs"]:
                if s["use"]:
                    a.axvspan(s["w0"], s["w1"], color=C[k] if s["kind"] != "off" else "0.8", alpha=0.2 if s["kind"] != "off" else 0.45, lw=0)
            a.set_ylim(4.25, 5.03)
            a.set_title(f"{NAME[k]} {i + 1}회  ({res['path'].name})")
            a.text(0.5, 0.07 if k == "red" else 0.5, f"꺼짐 {sm['off_V']:.3f} V,  점등 {sm['on_V']:.3f} V,  DC {sm['dc_mV']:.1f} mV", transform=a.transAxes,
                   ha="center", fontsize=7.5, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
            if j == 0:
                a.set_ylabel("센서 출력 S (V)")
            if i == 2:
                a.set_xlabel("시간 (s)")
    fig.savefig(FIG / "report_raw.png", dpi=DPI)
    plt.close(fig)

    # (b) 필터 후 맥박과 봉우리, AC
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.6), layout="constrained")
    pick = {"red": files["red"][2], "ir": files["ir"][0]}      # f03_red, f02_ir에서 AC가 파일 중앙값에 가장 가까운 구간
    for j, k in enumerate(("red", "ir")):
        res = pick[k]
        med = res["summary"][k]["ac_fund_mV"]
        s = min((s for s in res["segs"] if s["kind"] == k and s["use"]), key=lambda s: abs(s["ac_fund_mV"] - med))
        fs, hr = res["fs"], res["summary"][k]["hr_bpm"] / 60
        tt, f = s["_tt"] - s["_tt"][0], s["_f"] * 1e3
        g = bandpass(s["_x"], fs, max(0.4, hr - 0.3), hr + 0.3) * 1e3
        pk, _ = find_peaks(f, distance=int(fs * 0.6 / hr), prominence=0.5 * f.std())
        m = (tt >= 0.3) & (tt <= 8.4)
        a = axs[0, j]
        a.plot(tt[m], f[m], lw=0.9, color=C[k])
        q = pk[(tt[pk] >= 0.3) & (tt[pk] <= 8.4)]
        a.plot(tt[q], f[q], "o", ms=3.5, color=C[k], mec="white", mew=0.4)
        a.set_title(f"{NAME[k]} 0.5-8 Hz 통과 후  (봉우리 간격 {s['hr_peaks_bpm']:.0f} BPM)")
        a.set_ylabel("전압 (mV)")
        b = axs[1, j]
        b.plot(tt[m], f[m], lw=0.7, color=C[k], alpha=0.45, label="0.5-8 Hz")
        b.plot(tt[m], g[m], lw=1.8, color=C[k], label=f"맥박 주파수 성분 ({hr:.2f} ± 0.3 Hz)")
        ac = s["ac_fund_mV"]
        b.axhspan(-ac / 2, ac / 2, color=C[k], alpha=0.1, lw=0)
        b.annotate("", xy=(8.75, ac / 2), xytext=(8.75, -ac / 2), arrowprops=dict(arrowstyle="<->", lw=1))
        b.text(8.85, 0, f"AC\n{ac:.1f} mV", va="center", fontsize=7.5)
        b.set_xlim(0, 10.2)
        a.set_xlim(0, 10.2)
        b.set_title(f"{NAME[k]} AC  ({res['path'].name})")
        b.set(xlabel="점등 구간 안의 시간 (s)", ylabel="전압 (mV)")
        b.legend(fontsize=6.8, loc="lower left", ncols=2, framealpha=0.9)
    for r in axs:
        for a in r:
            a.set_ylim(-14, 14)
    fig.savefig(FIG / "report_ac.png", dpi=DPI)
    plt.close(fig)

    # (c) R 결과
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.1), layout="constrained", width_ratios=[1.15, 1])
    rng = np.random.default_rng(1)
    ticks = []
    for i, k in enumerate(("red", "ir")):
        for j, res in enumerate(files[k]):
            x = i * 4 + j
            p = res["summary"][k]["ratios"]["fund"] * 100
            a1.scatter(x + rng.uniform(-0.13, 0.13, len(p)), p, s=14, color=C[k], alpha=0.55, lw=0)
            a1.hlines(np.median(p), x - 0.32, x + 0.32, color=C[k], lw=2)
            ticks.append((x, f"{NAME[k]}\n{j + 1}회"))
    a1.set_xticks(*zip(*ticks))
    a1.set(ylim=(0, 2.6), ylabel="AC / DC (%)", title="구간별 AC/DC (점: 점등 구간, 막대: 중앙값)")
    rr = read_csv(OUT / "final_runs.csv")
    vals, lo, hi = ([float(x[c]) for x in rr] for c in ("R", "R_lo", "R_hi"))
    a2.axhspan(0.47, 0.63, color="tab:green", alpha=0.15, lw=0)
    a2.text(3.45, 0.55, "SpO₂ 95-99 %", ha="right", va="center", fontsize=7, color="darkgreen", zorder=6,
            bbox=dict(fc="white", ec="none", alpha=0.7, pad=0.8))
    a2.errorbar(range(4), vals, yerr=[np.subtract(vals, lo), np.subtract(hi, vals)], fmt="none", ecolor="0.5", capsize=4, lw=1)
    a2.scatter(range(4), vals, s=42, color=["0.35"] * 3 + ["tab:green"], zorder=5)
    for i, v in enumerate(vals):
        a2.text(i + 0.1, v, f"R {v:.2f}\n{spo2(v):.1f} %", fontsize=7.2, va="center")
    a2.set_xticks(range(4), ["1회", "2회", "3회", "통합"])
    a2.set(xlim=(-0.4, 3.75), ylim=(0.3, 1.85), ylabel="R", title="회차별 R과 SpO₂")
    fig.savefig(FIG / "report_R.png", dpi=DPI)
    plt.close(fig)

    # (d) 필터 비교: 주파수 성분 / 회로 필터 vs 디지털 필터
    fig = plt.figure(figsize=(7.2, 4.9), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    a = fig.add_subplot(gs[0, 0])
    m01 = analyze_file(ROOT / "data/raw/m01_ir_5V.csv", "ir")
    def off_psd(ress):
        P = []
        for res in ress:
            for s in res["segs"]:
                if s["kind"] == "off" and s["use"]:
                    f, p = welch(s["_x"] - s["_x"].mean(), res["fs"], nperseg=int(res["fs"] * 4))
                    P.append(p[:2100])
        return f[:2100], np.sqrt(np.median(P, axis=0)) * 1e3
    f1, p1 = off_psd([m01])
    f2, p2 = off_psd(files["red"] + files["ir"])
    a.loglog(f1[1:], p1[1:], lw=0.8, color="0.6", label="High Res 끔 (m01)")
    a.loglog(f2[1:], p2[1:], lw=0.9, color="tab:purple", label="High Res 켬 (최종 6개)")
    a.axvspan(0.5, 8, color="tab:orange", alpha=0.13, lw=0)
    a.set(title="LED 꺼짐 구간의 잡음", xlabel="주파수 (Hz)", ylabel="mV/√Hz", xlim=(0.3, 540), ylim=(0.004, 3))
    a.set_xticks([1, 10, 100], ["1", "10", "100"])
    a.set_yticks([0.01, 0.1, 1], ["0.01", "0.1", "1"])
    a.legend(fontsize=7, loc="lower left")
    a = fig.add_subplot(gs[0, 1])
    f = np.logspace(-1.3, 2, 400)
    _, hl = freqs(*LPF, worN=2 * np.pi * f)
    _, hh = freqs(*HPF, worN=2 * np.pi * f)
    from scipy.signal import butter, sosfreqz
    fs = files["red"][0]["fs"]
    _, hd = sosfreqz(butter(2, BAND, btype="bandpass", fs=fs, output="sos"), worN=2 * np.pi * f / fs)
    db = lambda h: 20 * np.log10(np.abs(h) + 1e-12)
    a.semilogx(f, db(hl), color="tab:brown", lw=1.2, label="회로 LPF 9.7 Hz (LAB 8)")
    a.semilogx(f, db(hh), color="tab:olive", lw=1.2, label="회로 HPF 0.5 Hz")
    a.semilogx(f, 2 * db(hd), color="tab:orange", lw=1.6, label="디지털 0.5-8 Hz (양방향)")
    a.set(ylim=(-60, 5), xlim=(0.05, 100), title="필터의 크기 응답", xlabel="주파수 (Hz)", ylabel="dB")
    a.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    a.legend(fontsize=6.8, loc="lower center")
    a = fig.add_subplot(gs[1, :])
    res = files["ir"][1]
    s = [s for s in res["segs"] if s["kind"] == "ir" and s["use"]][1]
    t, v, t0 = res["t"], res["v"], s["t0"]
    y = causal(LPF, causal(HPF, v, res["fs"]), res["fs"]) * 1e3
    m = (t > t0 - 0.6) & (t < t0 + 9)
    a.plot(t[m] - t0, y[m], lw=1.1, color="tab:olive", label="회로 HPF 0.5 Hz + LPF 9.7 Hz를 지났을 때 (계산)")
    a.plot(s["_tt"] - t0, s["_f"] * 1e3, lw=1.3, color="tab:orange", label="디지털 0.5-8 Hz (구간을 나눈 뒤 적용)")
    a.axvspan(0, 1, color="0.85", alpha=0.7, lw=0)
    a.text(0.5, 17, "버린\n1초", ha="center", va="top", fontsize=7)
    a.set(xlim=(-0.6, 9), ylim=(-60, 20), xlabel="IR을 켠 뒤의 시간 (s)", ylabel="mV", title=f"LED 전환 직후의 차이 ({res['path'].name})")
    a.legend(fontsize=7, loc="lower right")
    fig.savefig(FIG / "report_filter.png", dpi=DPI)
    plt.close(fig)

    # (e) AC 방법과 잡음 바닥
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained")
    labels = ["맥박 주파수\n성분", "박동마다\n골-봉우리", "최댓값-\n최솟값"]
    x = np.arange(3)
    for d, k in ((-0.2, "red"), (0.2, "ir")):
        a1.bar(x + d, [r[f"AC_{k}_mV"] for r in rows[:3]], 0.36, color=C[k], alpha=0.35, label=f"{NAME[k]} 점등 구간")
        a1.bar(x + d, [r[f"noise_{k}_mV"] for r in rows[:3]], 0.36, color=C[k], label=f"{NAME[k]} 파일의 꺼짐 구간")
        for i, r in enumerate(rows[:3]):
            a1.text(i + d, r[f"noise_{k}_mV"] + 0.3, f"{r[f'noise_over_AC_{k}_pct']:.0f}%", ha="center", fontsize=7)
    a1.set_xticks(x, labels)
    a1.set(ylabel="AC (mV)", title="같은 방법을 꺼짐 구간에 적용한 값 (% = 꺼짐/점등)")
    a1.legend(fontsize=6.5, loc="upper left")
    for i, mk in enumerate(("o", "s", "^")):
        a2.plot(x, [per_run[m][i] for m in ("fund", "beat", "maxmin")], mk + "-", ms=5, lw=0.8, color="0.45", mfc="white", label=f"{i + 1}회")
    a2.plot(x, [r["R"] for r in rows[:3]], "D-", ms=5, lw=1.6, color="tab:green", label="통합")
    for i, r in enumerate(rows[:3]):
        a2.text(i, r["R"] + 0.04, f"{r['R']:.2f}", ha="center", fontsize=7.5, color="darkgreen")
    a2.set_xticks(x, labels)
    a2.set(ylabel="R", ylim=(0.6, 1.6), title="AC 방법에 따른 R")
    a2.legend(fontsize=6.8, ncols=4, loc="upper center")
    fig.savefig(FIG / "report_ac_method.png", dpi=DPI)
    plt.close(fig)

    # (f) 파장과 R-SpO2 곡선
    fig, a = plt.subplots(figsize=(5.2, 3.2), layout="constrained")
    r = np.linspace(0.3, 1.9, 300)
    a.plot(r, spo2(r), color="k", lw=1.6, label="경험식 (660/940 nm 보정곡선)")
    a.plot(r, theory_spo2(r, 660), color="tab:red", lw=1, ls="--", label="이론 660/940 nm")
    a.plot(r, theory_spo2(r, 620), color="tab:orange", lw=1.6, ls="--", label="이론 620/940 nm (Red 620 가정)")
    lo, hi = float(pool["R_lo"]), float(pool["R_hi"])
    a.axvspan(lo, hi, color="tab:green", alpha=0.15, lw=0)
    a.axvline(main_R, color="tab:green", lw=1)
    for fn, c in ((spo2, "k"), (lambda q: theory_spo2(q, 620), "tab:orange")):
        a.plot(main_R, fn(main_R), "o", color=c, ms=5)
        a.text(main_R + 0.02, fn(main_R) + 1.2, f"{fn(main_R):.1f} %", fontsize=8, color=c)
    a.axhspan(95, 99, color="0.5", alpha=0.15, lw=0)
    a.text(1.88, 97, "건강한 성인 95-99 %", ha="right", va="center", fontsize=7)
    a.set(xlim=(0.3, 1.9), ylim=(55, 108), xlabel="R", ylabel="SpO₂ (%)", title=f"파장에 따른 R-SpO₂ 관계와 측정값 (통합 R = {main_R:.2f})")
    a.legend(fontsize=7, loc="lower left")
    fig.savefig(FIG / "report_wavelength.png", dpi=DPI)
    plt.close(fig)


if __name__ == "__main__":
    main()
