"""최종 측정(data/runs.csv에서 이름이 final로 시작하는 짝)을 레포트용 그림과 표로 정리합니다.

    python src/report_figures.py

출력
  results/figures/final_waveforms.png : 원본 파형, 맥박 확대(AC/DC %), 스펙트럼
  results/figures/final_R.png         : 구간별 AC/DC, 회차별 R과 SpO2
  results/final_summary.md            : 위 그림의 수치
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from scipy.signal import welch

from analyze_ppg import ROOT, analyze_file, read_csv, r_valid, spo2

plt.rcParams["font.family"] = "Malgun Gothic"
plt.rcParams["axes.unicode_minus"] = False
C = {"red": "#d62728", "ir": "#1f77b4", "off": "0.55"}
NAME = {"red": "Red", "ir": "IR"}
OUT = ROOT / "results"


def ratios(res, led):
    """구간별 AC/DC (%) — 기본파 방법"""
    return np.array([s["ac_fund_mV"] / s["dc_mV"] * 100 for s in res["segs"] if s["kind"] == led and s["use"]])


def show_raw(ax, res, led):
    t, v = res["t"], res["v"]
    ax.plot(t, v, lw=0.4, color="0.15")
    for s in res["segs"]:
        if s["use"]:
            ax.axvspan(s["w0"], s["w1"], color=C[s["kind"]] if s["kind"] != "off" else "0.85",
                       alpha=0.18 if s["kind"] != "off" else 0.5, lw=0)
    sm = res["summary"][led]
    x = t[0] + 0.93 * (t[-1] - t[0])
    ax.annotate("", xy=(x, sm["on_V"]), xytext=(x, sm["off_V"]),
                arrowprops=dict(arrowstyle="<->", color=C[led], lw=1.5))
    ax.text(x - 2, (sm["on_V"] + sm["off_V"]) / 2, f"DC\n{sm['dc_mV']:.0f} mV", ha="right", va="center",
            color=C[led], fontsize=9, fontweight="bold")
    ax.set(title=f"{NAME[led]} 원본 ({res['path'].name})", xlabel="시간 (s)", ylabel="센서 출력 (V)")
    ax.text(0.01, 0.03, "회색 = LED 꺼짐, 색 = LED 켜짐 (전환 직후 1초 제외)", transform=ax.transAxes, fontsize=8,
            color="0.3")


def show_zoom(ax, res, led, sec=10):
    segs = [s for s in res["segs"] if s["kind"] == led and s["use"]]
    s = segs[len(segs) // 2]
    tt = s["_tt"] - s["_tt"][0]
    sec = min(sec, int(tt[-1] - 1.0))
    m = (tt >= 0.5) & (tt <= 0.5 + sec)
    y = s["_f"][m] * 1e3 / s["dc_mV"] * 100
    ax.plot(tt[m] - 0.5, y, color=C[led], lw=1.1)
    ax.set(title=f"{NAME[led]} 맥박 확대 (0.5–8 Hz, 켜짐 구간 {sec} s)", xlabel="시간 (s)", ylabel="AC / DC (%)")
    ax.text(0.99, 0.95, f"AC/DC {np.median(ratios(res, led)):.2f} %  ·  {res['summary'][led]['hr_bpm']:.0f} BPM",
            transform=ax.transAxes, ha="right", va="top", fontsize=9, color=C[led], fontweight="bold")


def mean_spectrum(results, kind):
    out = []
    for res in results:
        for s in res["segs"]:
            if s["kind"] == kind and s["use"]:
                f, p = welch(s["_x"] - s["_x"].mean(), res["fs"], nperseg=int(res["fs"] * 4))
                out.append(np.sqrt(p))
    n = min(len(x) for x in out)
    return f[:n], np.mean([x[:n] for x in out], axis=0), len(out)


def main():
    runs = [r for r in read_csv(ROOT / "data/runs.csv") if r["run"].startswith("final")]
    red = {r["red"]: analyze_file(ROOT / "data/raw" / r["red"], "red") for r in runs}
    ir = {r["ir"]: analyze_file(ROOT / "data/raw" / r["ir"], "ir") for r in runs}

    # ---------------------------------------------------------------- 그림 1: 파형
    rep = runs[len(runs) // 2]
    fig = plt.figure(figsize=(13, 10), layout="constrained")
    gs = fig.add_gridspec(3, 2, height_ratios=[1.1, 1, 1])
    a_r, a_i = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    show_raw(a_r, red[rep["red"]], "red")
    show_raw(a_i, ir[rep["ir"]], "ir")
    lo = min(a_r.get_ylim()[0], a_i.get_ylim()[0])
    for a in (a_r, a_i):
        a.set_ylim(lo, 5.0)
    z_r, z_i = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1], sharey=None)
    show_zoom(z_r, red[rep["red"]], "red")
    show_zoom(z_i, ir[rep["ir"]], "ir")
    lim = max(abs(np.array(z_r.get_ylim() + z_i.get_ylim()))) * 1.05
    for a in (z_r, z_i):
        a.set_ylim(-lim, lim)
    sp = fig.add_subplot(gs[2, :])
    for kind, files in (("red", red), ("ir", ir)):
        f, a, n = mean_spectrum(files.values(), kind)
        m = (f > 0.3) & (f < 10)
        sp.semilogy(f[m], a[m] * 1e3, color=C[kind], lw=1.6, label=f"{NAME[kind]} 켜짐 (구간 {n}개 평균)")
    f, a, n = mean_spectrum(list(red.values()) + list(ir.values()), "off")
    m = (f > 0.3) & (f < 10)
    sp.semilogy(f[m], a[m] * 1e3, color=C["off"], lw=1.4, label=f"LED 꺼짐 = 잡음 (구간 {n}개 평균)")
    hr = np.median([r["summary"]["red"]["hr_bpm"] for r in red.values()] +
                   [r["summary"]["ir"]["hr_bpm"] for r in ir.values()]) / 60
    for k in (1, 2, 3):
        sp.axvline(k * hr, color="k", ls=":", lw=0.8)
    sp.text(hr, sp.get_ylim()[1], f" 맥박 {hr * 60:.0f} BPM", va="top", fontsize=9)
    sp.text(2 * hr, sp.get_ylim()[1], " 2배", va="top", fontsize=8)
    sp.text(3 * hr, sp.get_ylim()[1], " 3배", va="top", fontsize=8)
    sp.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
    sp.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    sp.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    sp.set(title="스펙트럼 (최종 측정 전체)", xlabel="주파수 (Hz)", ylabel="mV/√Hz")
    sp.legend(fontsize=9, loc="upper right", bbox_to_anchor=(1, 0.9))
    for a in fig.axes:
        a.grid(alpha=0.3)
    fig.suptitle(f"최종 측정 예시: {rep['red']} + {rep['ir']} (같은 손가락 배치)", fontsize=13, fontweight="bold")
    fig.savefig(OUT / "figures/final_waveforms.png", dpi=130)
    plt.close(fig)

    # ---------------------------------------------------------------- 수치
    rows = []
    for r in runs:
        rr, ri = ratios(red[r["red"]], "red"), ratios(ir[r["ir"]], "ir")
        R = np.median(rr) / np.median(ri)
        pairs = (rr[:, None] / ri[None, :]).ravel()
        rows.append(dict(run=r["run"], red=r["red"], ir=r["ir"], red_pct=np.median(rr), ir_pct=np.median(ri), R=R,
                         lo=pairs.min(), hi=pairs.max(), spo2=spo2(R) if r_valid(R) else np.nan))
    all_r = np.concatenate([ratios(x, "red") for x in red.values()])
    all_i = np.concatenate([ratios(x, "ir") for x in ir.values()])
    R_all = np.median(all_r) / np.median(all_i)
    # 구간을 다시 뽑아(부트스트랩) 통합 R의 95% 구간을 구한다
    rng = np.random.default_rng(0)
    boot = [np.median(rng.choice(all_r, len(all_r))) / np.median(rng.choice(all_i, len(all_i))) for _ in range(5000)]
    b_lo, b_hi = np.percentile(boot, [2.5, 97.5])
    per_run = np.array([x["R"] for x in rows])

    # ---------------------------------------------------------------- 그림 2: R
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2), layout="constrained", width_ratios=[1.1, 1])
    labels = []
    for i, (files, led) in enumerate([(red, "red"), (ir, "ir")]):
        for j, (name, res) in enumerate(files.items()):
            x = i * (len(files) + 1) + j
            rr = ratios(res, led)
            a1.scatter(np.full(len(rr), x) + rng.uniform(-0.12, 0.12, len(rr)), rr, color=C[led], alpha=0.55, s=28)
            a1.hlines(np.median(rr), x - 0.3, x + 0.3, color=C[led], lw=2.5)
            labels.append((x, name.replace(".csv", "")))
    a1.set_xticks([x for x, _ in labels], [n for _, n in labels], rotation=20)
    a1.set(title="구간별 AC/DC (점 = 켜짐 구간 하나, 막대 = 중앙값)", ylabel="AC / DC (%)")
    a1.set_ylim(0, None)

    names = [x["run"] for x in rows] + ["통합"]
    vals = list(per_run) + [R_all]
    err_lo = [x["R"] - x["lo"] for x in rows] + [R_all - b_lo]
    err_hi = [x["hi"] - x["R"] for x in rows] + [b_hi - R_all]
    colors = ["#7f7f7f"] * len(rows) + ["#2ca02c"]
    a2.bar(names, vals, color=colors, alpha=0.8, yerr=[err_lo, err_hi], capsize=5)
    for k, v in enumerate(vals):
        s = spo2(v)
        a2.text(k, v + err_hi[k] + 0.04, f"R {v:.2f}\nSpO₂ {s:.0f} %", ha="center", fontsize=9)
    a2.axhspan(0.47, 0.63, color="tab:green", alpha=0.15)
    a2.text(-0.55, 0.55, " 건강한 성인 R 0.47–0.63 (SpO₂ 95–99 %)", ha="left", va="center", fontsize=8,
            color="darkgreen", zorder=5)
    a2.set(title="R = (AC/DC)Red ÷ (AC/DC)IR", ylabel="R")
    a2.set_ylim(0, max(v + e for v, e in zip(vals, err_hi)) + 0.35)
    a2.text(0.01, 0.98, "오차 막대: 회차 = 구간 짝 최소–최대, 통합 = 부트스트랩 95 %", transform=a2.transAxes,
            va="top", fontsize=8, color="0.3")
    for a in (a1, a2):
        a.grid(alpha=0.3, axis="y")
    fig.savefig(OUT / "figures/final_R.png", dpi=130)
    plt.close(fig)

    # ---------------------------------------------------------------- 표
    table = rows + [dict(run="통합", red=f"Red {len(all_r)}구간", ir=f"IR {len(all_i)}구간", red_pct=np.median(all_r),
                         ir_pct=np.median(all_i), R=R_all, lo=b_lo, hi=b_hi, spo2=spo2(R_all))]
    with open(OUT / "final_runs.csv", "w", encoding="utf-8-sig") as f:
        f.write("run,red,ir,red_acdc_pct,ir_acdc_pct,R,R_lo,R_hi,SpO2\n")
        for x in table:
            f.write(f"{x['run']},{x['red']},{x['ir']},{x['red_pct']:.3f},{x['ir_pct']:.3f},{x['R']:.3f},"
                    f"{x['lo']:.3f},{x['hi']:.3f},{x['spo2']:.1f}\n")
    L = ["# 최종 측정 결과", "", "자동 생성: `python src/report_figures.py` (AC = 기본파 방법)", "",
         "| 회차 | Red 파일 | IR 파일 | Red AC/DC (%) | IR AC/DC (%) | R | R 범위 | SpO₂ (%) |",
         "|---|---|---|---|---|---|---|---|"]
    for x in rows:
        L.append(f"| {x['run']} | {x['red']} | {x['ir']} | {x['red_pct']:.2f} | {x['ir_pct']:.2f} | {x['R']:.3f} | "
                 f"{x['lo']:.2f}–{x['hi']:.2f} | {x['spo2']:.1f} |")
    L.append(f"| **통합** | Red {len(all_r)}구간 | IR {len(all_i)}구간 | {np.median(all_r):.2f} | {np.median(all_i):.2f} | "
             f"**{R_all:.3f}** | {b_lo:.2f}–{b_hi:.2f} (95 %) | **{spo2(R_all):.1f}** |")
    L += ["", f"회차별 R 평균 ± 표준편차: {per_run.mean():.3f} ± {per_run.std(ddof=1):.3f} "
              f"(SpO₂ {spo2(per_run.mean()):.1f} %)", "",
          "Red 3회를 먼저 잰 뒤 IR 3회를 쟀으므로, 회차 짝(final_1–3)은 시간상 짝이 아니라 순서대로 묶은 것이다. "
          "그래서 모든 구간을 모아 계산한 '통합' R을 대표값으로 쓴다."]
    (OUT / "final_summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
