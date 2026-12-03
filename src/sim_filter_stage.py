"""측정한 Red/IR 데이터에 아날로그 필터단을 추가했을 때 R과 SpO2가 어떻게 달라지는지 시뮬레이션합니다.

    python src/sim_filter_stage.py

비교하는 구성
  A. 지금 그대로        : 센서 S -> 스코프
  B. + LPF 10 Hz       : 센서 S -> LM324 Sallen-Key 저역통과(240k, 240k, 0.1u, 0.047u) -> 스코프
  C. + AC 증폭단 x50   : 센서 S -> 고역통과 0.5 Hz -> 증폭 x50 -> 저역통과 10 Hz -> 스코프 CH2
                         (DC는 지금처럼 CH1 원본에서 잰다)

방법
  * '정답' 맥박: 측정한 AC(꺼짐 구간 잡음을 제곱으로 뺀 값)와 맥박수로 만든 깨끗한 박동 파형
  * 잡음: 실제 측정의 LED 꺼짐 구간에 들어 있던 잡음을 그대로 사용 (구간 하나 = 한 번의 실험)
  * 잡음이 어디서 생기는지 모르므로 두 경우를 모두 계산
      - scope : 잡음이 필터단 '뒤'(스코프 자체)에서 더해짐 -> 필터단이 잡음을 못 건드림, 증폭은 효과 있음
      - sensor: 잡음이 필터단 '앞'(센서/배선)에서 이미 있음 -> 필터단을 같이 통과함, 증폭 효과 없음
  * AC는 지금까지와 같은 방법(맥박 기본 주파수 +-0.3 Hz 대역의 2.5~97.5% 폭)으로 구함
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import bilinear, lfilter, lfilter_zi

from filter_example import bandpass
from waveform import cut, load

ROOT = Path(__file__).resolve().parent.parent

# ---- 측정값 (m03 = IR, m05 = Red; 값은 이 파일들을 따로 분석해 얻은 것) ----
FILES = {
    "IR": dict(path=ROOT / "data/raw/m03_ir_9V.csv", dc=0.5965, ac_true=8.27e-3,
               off=[(-54, -45.3), (-34, -25.3), (-14, -5.3), (6, 14.7), (26, 34.7), (46, 54.7)]),
    "Red": dict(path=ROOT / "data/raw/m05_red_7V.csv", dc=0.1667, ac_true=1.94e-3,
                off=[(-59, -50.4), (-39, -30.4), (-19, -10.4), (1, 9.6), (21, 29.6), (41, 49.6)]),
}
HR = 1.28          # 맥박 기본 주파수 (Hz), 두 측정에서 공통으로 나온 값 (~77 BPM)
GAIN = 50          # AC 증폭단 이득
HP_FC = 0.5        # 증폭단 앞 고역통과 차단 주파수 (Hz)
R_SK, C_FB, C_GND = 240e3, 0.1e-6, 0.047e-6   # 기존 Sallen-Key LPF


def spo2(r):
    return -3.3 * r * r - 21.1 * r + 109.6


def ac_estimate(x, fs):
    f = bandpass(x, fs, HR - 0.3, HR + 0.3)
    return np.percentile(f, 97.5) - np.percentile(f, 2.5)


def pulse(n, fs, phase0=0.0):
    t = np.arange(n) / fs
    ph = 2 * np.pi * HR * t + phase0
    beat = np.sin(ph) + 0.3 * np.sin(2 * ph + 1.0)
    return (beat - beat.min()) / (beat.max() - beat.min()) - 0.5


def analog_filter(b_s, a_s, fs):
    b, a = bilinear(b_s, a_s, fs)
    return b, a


def run(b, a, x):
    """하드웨어처럼 한 방향(인과)으로 통과. 시작 과도응답은 0 입력 정상상태에서 시작."""
    zi = lfilter_zi(b, a) * 0.0
    return lfilter(b, a, x, zi=zi)[0]


def main():
    data = {}
    for name, cfg in FILES.items():
        t, v = load(cfg["path"])
        fs = (len(t) - 1) / (t[-1] - t[0])
        noises = [cut(t, v, a, b)[1] - cut(t, v, a, b)[1].mean() for a, b in cfg["off"]]
        data[name] = (fs, noises)
    fs = data["IR"][0]

    # 필터 계수 (아날로그 전달함수 -> 디지털)
    lp = analog_filter([1.0], [R_SK**2 * C_FB * C_GND, 2 * R_SK * C_GND, 1.0], fs)
    w = 2 * np.pi * HP_FC
    hp = analog_filter([1.0, 0.0], [1.0, w], fs)

    def stage(name, x):
        if name == "A":
            return x
        if name == "B":
            return run(*lp, x)
        if name == "C":  # 입력 기준으로 환산(=/GAIN)해서 돌려준다
            return run(*lp, run(*hp, x))
        raise ValueError(name)

    configs = [("A", "지금 그대로"), ("B", "+ LPF 10 Hz"), ("C", f"+ AC 증폭 x{GAIN}")]
    results = {}   # (config, origin) -> {wave: [AC...]}, R list
    truth = {}
    for wave in FILES:
        fs_w, noises = data[wave]
        n = min(len(x) for x in noises)
        unit = pulse(n, fs_w)
        scale = FILES[wave]["ac_true"] / ac_estimate(unit, fs_w)
        truth[wave] = FILES[wave]["ac_true"]
        for cfg, _ in configs:
            for origin in ("scope", "sensor"):
                acs = []
                for k, nz in enumerate(noises):
                    sig = pulse(n, fs_w, phase0=0.7 * k) * scale
                    nz = nz[:n]
                    if origin == "scope":
                        # 신호만 필터단을 지나고, 잡음은 스코프에서 더해진다.
                        # 증폭단 출력은 GAIN배라서 입력 기준 잡음은 1/GAIN
                        out = stage(cfg, sig) + (nz / GAIN if cfg == "C" else nz)
                    else:
                        out = stage(cfg, sig + nz)
                    # 필터 시작 과도응답 1 s 제외
                    out = out[int(fs_w * 1.0):]
                    acs.append(ac_estimate(out, fs_w))
                results.setdefault((cfg, origin), {})[wave] = np.array(acs)

    r_true = (truth["Red"] / FILES["Red"]["dc"]) / (truth["IR"] / FILES["IR"]["dc"])
    print(f"정답(잡음 없는 맥박) R = {r_true:.3f} -> SpO2 {spo2(r_true):.1f}%\n")
    print(f"{'구성':<16}{'잡음 위치':<8}{'AC_Red(mV)':>12}{'AC_IR(mV)':>11}{'R':>8}{'R 범위':>16}{'SpO2':>8}{'오차':>8}")
    rows = []
    for cfg, label in configs:
        for origin in ("scope", "sensor"):
            res = results[(cfg, origin)]
            rs = (res["Red"] / FILES["Red"]["dc"]) / (res["IR"] / FILES["IR"]["dc"])
            rmed = np.median(rs)
            rows.append((cfg, label, origin, rs))
            print(f"{label:<16}{origin:<8}{np.median(res['Red'])*1e3:12.2f}{np.median(res['IR'])*1e3:11.2f}"
                  f"{rmed:8.3f}{f'{rs.min():.2f}~{rs.max():.2f}':>16}{spo2(rmed):7.1f}%{(rmed/r_true-1)*100:+7.0f}%")

    # 증폭단 포화 회복 시간 (LED 전환 계단)
    tau = 1 / (2 * np.pi * HP_FC)
    print(f"\n[증폭단 x{GAIN}, HPF {HP_FC} Hz, tau = {tau:.3f} s] LED 전환 직후 버려야 하는 시간")
    for wave in FILES:
        dc, ac = FILES[wave]["dc"], truth[wave]
        clip = tau * np.log(max(GAIN * dc / 3.0, 1))
        settle = tau * np.log(10 * dc / ac)
        print(f"  {wave:>3}: 계단 {dc*1e3:.0f} mV x {GAIN} = {GAIN*dc:.1f} V -> 출력 포화(+-3 V) {clip:.2f} s, "
              f"과도응답이 AC의 10% 아래로 {settle:.2f} s")

    # ---- 그림 ----
    fig = plt.figure(figsize=(12, 10), layout="constrained")
    gs = fig.add_gridspec(3, 2)
    fs_r, noises_r = data["Red"]
    n = min(len(x) for x in noises_r)
    tt = np.arange(n) / fs_r
    sig = pulse(n, fs_r) * FILES["Red"]["ac_true"] / ac_estimate(pulse(n, fs_r), fs_r)
    nz = noises_r[0][:n]
    show = [("A 지금 그대로", sig + nz),
            ("B + LPF 10 Hz (잡음이 센서 쪽일 때)", stage("B", sig + nz)),
            (f"C + AC 증폭 x{GAIN} (잡음이 스코프 쪽일 때, 입력 기준)", stage("C", sig) + nz / GAIN)]
    for i, (title, y) in enumerate(show):
        ax = fig.add_subplot(gs[i, 0])
        k = tt > 1.0
        ax.plot(tt[k], (y[k] - y[k].mean()) * 1e3, lw=0.6, color="0.45", label="출력")
        ax.plot(tt[k], (sig[k] - sig[k].mean()) * 1e3, lw=1.4, color="tab:red", label="정답 맥박")
        ax.set(title=f"Red: {title}", xlabel="s", ylabel="mV")
        ax.set_ylim(-6, 6)
        ax.grid(alpha=0.3)
        if i == 0:
            ax.legend(loc="upper right", fontsize=8)

    ax = fig.add_subplot(gs[0:2, 1])
    labels, pos = [], []
    for j, (cfg, label, origin, rs) in enumerate(rows):
        color = "tab:blue" if origin == "scope" else "tab:orange"
        ax.scatter(np.full(len(rs), j), rs, color=color, alpha=0.6, s=25)
        ax.scatter([j], [np.median(rs)], color=color, marker="_", s=600, linewidths=2)
        labels.append(f"{label}\n({'잡음=스코프' if origin == 'scope' else '잡음=센서'})")
        pos.append(j)
    ax.axhline(r_true, color="k", ls="--", lw=1, label=f"정답 R = {r_true:.2f}")
    ax.set_xticks(pos, labels, fontsize=8, rotation=20)
    ax.set(title="구성별 R 추정 (점 = 잡음 구간 하나, 막대 = 중앙값)", ylabel="R")
    ax.grid(alpha=0.3)
    ax.legend()

    ax = fig.add_subplot(gs[2, 1])
    f = np.logspace(-1.5, 2.5, 400)
    s = 2j * np.pi * f
    h_lp = 1 / (R_SK**2 * C_FB * C_GND * s**2 + 2 * R_SK * C_GND * s + 1)
    h_hp = s / (s + w)
    ax.semilogx(f, 20 * np.log10(np.abs(h_lp)), label="B: LPF 10 Hz")
    ax.semilogx(f, 20 * np.log10(np.abs(GAIN * h_hp * h_lp)), label=f"C: HPF 0.5 Hz x{GAIN} + LPF")
    ax.axvspan(0.5, 8, color="tab:red", alpha=0.08, label="맥박 대역 0.5-8 Hz")
    ax.set(title="필터단 주파수 응답", xlabel="Hz", ylabel="dB")
    ax.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)

    fig.savefig(ROOT / "results/figures/sim_filter_stage.png", dpi=120)
    print("\n저장: results/figures/sim_filter_stage.png")


if __name__ == "__main__":
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["axes.unicode_minus"] = False
    main()
