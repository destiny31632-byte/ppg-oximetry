"""레포트용 회로도를 그립니다.

    python src/draw_circuit.py      # results/figures/report_circuit.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse, FancyBboxPatch, Polygon

plt.rcParams.update({"font.family": "Malgun Gothic", "axes.unicode_minus": False, "font.size": 8.5})
ROOT = Path(__file__).resolve().parent.parent
K = dict(color="k", lw=1.2, solid_capstyle="round")


def wire(ax, *pts, **kw):
    ax.plot(*zip(*pts), **{**K, **kw})


def resistor(ax, x0, y0, x1, y1, label, off=(0, 0.3), ha="center"):
    p0, p1 = np.array([x0, y0], float), np.array([x1, y1], float)
    d = (p1 - p0) / np.hypot(*(p1 - p0))
    n = np.array([-d[1], d[0]])
    mid, half = (p0 + p1) / 2, 0.42
    a = mid - d * half
    pts = [p0, a] + [a + d * (2 * half) * (i + 0.5) / 6 + n * 0.13 * (-1) ** i for i in range(6)] + [mid + d * half, p1]
    ax.plot(*np.array(pts).T, **K)
    ax.text(mid[0] + off[0], mid[1] + off[1], label, ha=ha, va="center")


def ground(ax, x, y):
    for i, w in enumerate((0.22, 0.14, 0.06)):
        wire(ax, (x - w, y - 0.08 * i), (x + w, y - 0.08 * i))


def led(ax, x, y, color, label):
    """왼쪽에서 오른쪽으로 전류가 흐르는 LED. 빛은 아래쪽으로 나간다."""
    ax.add_patch(Polygon([(x - 0.18, y + 0.2), (x - 0.18, y - 0.2), (x + 0.18, y)], fc=color, ec="k", lw=1.1, zorder=3))
    wire(ax, (x + 0.18, y + 0.2), (x + 0.18, y - 0.2))
    ax.text(x, y + 0.38, label, ha="center", fontsize=8.5)


def source(ax, x, y, text):
    ax.add_patch(FancyBboxPatch((x - 0.95, y - 0.33), 1.9, 0.66, boxstyle="round,pad=0.02,rounding_size=0.08", fc="#f2f2f2", ec="k", lw=1))
    ax.text(x, y, text, ha="center", va="center", fontsize=8)


def main():
    fig, ax = plt.subplots(figsize=(7.2, 3.9), layout="constrained")
    ax.set(xlim=(-0.3, 12.3), ylim=(-0.15, 6.35), aspect="equal")
    ax.axis("off")

    # LED 구동부: Red 2개는 CH1에 병렬(저항은 LED마다 하나), IR 1개는 CH2
    source(ax, 0.95, 4.95, "CH1  사각파\nLow 0 V")
    source(ax, 0.95, 2.45, "CH2  사각파\nLow 0 V")
    wire(ax, (1.92, 4.95), (2.35, 4.95))
    wire(ax, (2.35, 5.55), (2.35, 4.3))
    ax.plot([2.35], [4.95], "ko", ms=4)
    wire(ax, (1.92, 2.45), (2.35, 2.45))
    for y, color, name in ((5.55, "#e33", "Red LED 1"), (4.3, "#e33", "Red LED 2"), (2.45, "#88a", "IR LED")):
        resistor(ax, 2.35, y, 3.7, y, "330 Ω")
        wire(ax, (3.7, y), (4.12, y))
        led(ax, 4.3, y, color, name)
        wire(ax, (4.48, y), (5.2, y))
    ax.text(3.95, 3.72, "620 nm (가정)", ha="center", fontsize=7.5, color="#b22")
    ax.text(4.3, 1.87, "940 nm", ha="center", fontsize=7.5, color="#446")
    ax.add_patch(FancyBboxPatch((-0.15, 1.9), 2.2, 3.95, boxstyle="round,pad=0.02,rounding_size=0.1", fc="none", ec="0.45", lw=1, ls="--"))
    ax.text(-0.05, 5.57, "AFG1022", color="0.3", fontsize=8.5)
    wire(ax, (5.2, 5.55), (5.2, 0.6))
    for y in (4.3, 2.45, 0.6):
        ax.plot([5.2], [y], "ko", ms=4)

    # 빛과 손가락
    ax.add_patch(Ellipse((6.35, 2.55), 1.15, 2.3, fc="#f6d3b8", ec="#a9744f", lw=1))
    ax.text(6.35, 2.55, "손가락", ha="center", va="center")
    for p, q, c in (((6.15, 3.72), (4.62, 5.3), "#d22"), ((5.9, 3.35), (4.62, 4.05), "#d22"), ((5.78, 2.3), (4.62, 2.15), "#446")):
        ax.annotate("", xy=p, xytext=q, arrowprops=dict(arrowstyle="-|>", color=c, lw=1.3))
    ax.annotate("", xy=(7.75, 2.0), xytext=(6.9, 2.3), arrowprops=dict(arrowstyle="-|>", color="0.3", lw=1.3))

    # KY-039
    ax.add_patch(FancyBboxPatch((7.45, 1.0), 2.15, 3.95, boxstyle="round,pad=0.02,rounding_size=0.1", fc="none", ec="0.45", lw=1, ls="--"))
    ax.text(7.55, 4.72, "KY-039", color="0.3", fontsize=8.5)
    x = 8.55
    wire(ax, (x, 5.35), (x, 4.6))
    resistor(ax, x, 4.6, x, 3.2, "R1\n10 kΩ", off=(0.62, 0))
    wire(ax, (x, 3.2), (x, 2.35))
    ax.plot([x], [2.9], "ko", ms=4)
    # 포토트랜지스터
    wire(ax, (x - 0.35, 2.35), (x - 0.35, 1.65), lw=2.2)
    wire(ax, (x - 0.35, 2.1), (x, 2.35))
    ax.annotate("", xy=(x, 1.62), xytext=(x - 0.35, 1.88), arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2, shrinkA=0, shrinkB=0))
    ax.text(x + 0.12, 1.98, "광센서", fontsize=8.5, va="center")
    wire(ax, (x, 1.62), (x, 0.6))
    wire(ax, (x, 2.9), (10.32, 2.9))
    ax.text(9.95, 3.1, "S", ha="center", fontsize=9)
    source(ax, 11.3, 2.9, "RTB2002 CH1\nDC 결합")
    wire(ax, (11.3, 2.57), (11.3, 0.6))
    ax.add_patch(FancyBboxPatch((7.6, 5.35), 1.9, 0.5, boxstyle="round,pad=0.02,rounding_size=0.08", fc="#f2f2f2", ec="k", lw=1))
    ax.text(x, 5.6, "NGE100 (Vcc)", ha="center", va="center", fontsize=8)
    wire(ax, (7.58, 5.6), (7.18, 5.6), (7.18, 0.6))           # 전원공급기 GND
    ax.plot([7.18], [0.6], "ko", ms=4)
    ax.text(7.1, 5.6, "GND", ha="right", va="center", fontsize=7.5, color="0.3")
    ax.text(x + 0.1, 5.17, "5 V", fontsize=7.5, color="0.3", va="center")

    # 공통 GND
    wire(ax, (0.95, 1.88), (0.95, 0.6))
    wire(ax, (0.95, 0.6), (11.3, 0.6))
    wire(ax, (6.35, 0.6), (6.35, 0.42))
    ground(ax, 6.35, 0.42)
    ax.text(6.75, 0.28, "공통 GND (0 V)", fontsize=8.5, va="center")
    fig.savefig(ROOT / "results/figures/report_circuit.png", dpi=220, bbox_inches="tight", pad_inches=0.04)


if __name__ == "__main__":
    main()
