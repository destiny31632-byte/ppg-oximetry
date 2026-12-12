"""최종 결과 그림과 표를 PDF 한 파일로 모읍니다.

    python src/report_figures.py      # 먼저 그림과 results/final_runs.csv를 만든다
    python src/make_report_pdf.py     # -> results/PPG_final_results.pdf
"""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from analyze_ppg import ROOT

plt.rcParams["font.family"] = "Malgun Gothic"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["pdf.fonttype"] = 42
A4 = (8.27, 11.69)
OUT = ROOT / "results"
HEAD = "#e8eef5"
REPO = "github.com/destiny31632-byte/ppg-oximetry"


def read(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def table(ax, header, rows, widths, bold_last=False, fontsize=9):
    ax.axis("off")
    t = ax.table(cellText=rows, colLabels=header, colWidths=widths, loc="upper center", cellLoc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(fontsize)
    t.scale(1, 1.55)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor("0.75")
        if r == 0:
            cell.set_facecolor(HEAD)
            cell.set_text_props(fontweight="bold")
        elif bold_last and r == len(rows):
            cell.set_facecolor("#eaf5ea")
            cell.set_text_props(fontweight="bold")
    return t


def footer(fig, page):
    fig.text(0.5, 0.02, f"{REPO}   ·   {page}", ha="center", fontsize=8, color="0.5")


def image_page(pdf, items, page):
    """items = [(그림 경로, 제목, 설명), ...]를 한 쪽에 위에서부터 쌓는다."""
    fig = plt.figure(figsize=A4)
    y = 0.965
    for path, title, caption in items:
        fig.text(0.06, y, title, fontsize=12, fontweight="bold", va="top")
        img = mpimg.imread(path)
        h, w = img.shape[:2]
        width = 0.88
        height = width * h / w * A4[0] / A4[1]
        ax = fig.add_axes([0.06, y - 0.02 - height, width, height])
        ax.imshow(img)
        ax.axis("off")
        n = caption.count("\n") + 1
        fig.text(0.06, y - 0.025 - height, caption, fontsize=8.5, va="top", linespacing=1.6)
        y -= 0.05 + height + 0.016 * n
    footer(fig, page)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    runs = read(OUT / "final_runs.csv")
    files = {r["file"]: r for r in read(OUT / "files_summary.csv")}
    noise = {r["file"]: r for r in read(OUT / "noise.csv")}
    finals = [f for f in files if f.startswith("f0")]
    finals.sort(key=lambda f: (0 if "red" in f else 1, f))

    with PdfPages(OUT / "PPG_final_results.pdf") as pdf:
        # ---------------------------------------------------- 1쪽: 표
        fig = plt.figure(figsize=A4)
        fig.text(0.06, 0.945, "Red/IR PPG 산소포화도 측정 — 최종 결과", fontsize=17, fontweight="bold")
        fig.text(0.06, 0.92, "2026-2 바이오전기전자실험 PPG 프로젝트  ·  KY-039 센서 1개, Red/IR LED를 하나씩 켜서 측정",
                 fontsize=9.5, color="0.35")

        pooled = runs[-1]
        box = fig.add_axes([0.06, 0.80, 0.88, 0.09])
        box.axis("off")
        box.add_patch(plt.Rectangle((0, 0), 1, 1, transform=box.transAxes, color="#eaf5ea", ec="#2ca02c"))
        box.text(0.03, 0.62, f"R = {float(pooled['R']):.2f}", fontsize=20, fontweight="bold", va="center")
        box.text(0.30, 0.62, f"SpO₂ 약 {float(pooled['SpO2']):.0f} %", fontsize=20, fontweight="bold", va="center",
                 color="#1a7a1a")
        box.text(0.03, 0.2, f"Red {pooled['red'].split()[1]} · IR {pooled['ir'].split()[1]}을 모두 모아 계산한 통합값.  "
                 f"R 95 % 구간 {float(pooled['R_lo']):.2f}–{float(pooled['R_hi']):.2f}", fontsize=9, va="center",
                 color="0.25")

        fig.text(0.06, 0.765, "1. 회차별 R과 SpO₂", fontsize=12, fontweight="bold")
        rows = [[r["run"], r["red"].replace(".csv", ""), r["ir"].replace(".csv", ""), f"{float(r['red_acdc_pct']):.2f}",
                 f"{float(r['ir_acdc_pct']):.2f}", f"{float(r['R']):.2f}",
                 f"{float(r['R_lo']):.2f}–{float(r['R_hi']):.2f}", f"{float(r['SpO2']):.1f}"] for r in runs]
        table(fig.add_axes([0.06, 0.60, 0.88, 0.15]),
              ["회차", "Red", "IR", "Red AC/DC (%)", "IR AC/DC (%)", "R", "R 범위", "SpO₂ (%)"], rows,
              [0.09, 0.12, 0.12, 0.14, 0.14, 0.08, 0.14, 0.11], bold_last=True)
        fig.text(0.06, 0.585, "R 범위: 회차 = 구간 짝 전체의 최소–최대, 통합 = 부트스트랩 95 % 구간.  "
                 "SpO₂ = -3.3R² - 21.1R + 109.6", fontsize=8, color="0.35")

        fig.text(0.06, 0.545, "2. 측정 파일별 결과 (점등 구간 중앙값)", fontsize=12, fontweight="bold")
        rows = []
        for f in finals:
            r = files[f]
            rows.append([f.replace(".csv", ""), r["led"].upper() if r["led"] == "ir" else "Red", r["n_seg"],
                         f"{float(r['dc_mV']):.0f}", f"{float(r['ac_fund_mV']):.2f}",
                         f"{float(r['acdc_fund_pct']):.2f}", f"{float(r['hr_bpm']):.0f}",
                         f"{float(r['snr_inband']):.1f}", f"{float(noise[f]['off_rms_0.5-8 Hz_mV']):.2f}"])
        table(fig.add_axes([0.06, 0.33, 0.88, 0.20]),
              ["파일", "LED", "구간", "DC (mV)", "AC (mV)", "AC/DC (%)", "스펙트럼 맥박", "SNR", "잡음 (mV)"], rows,
              [0.12, 0.08, 0.07, 0.11, 0.11, 0.12, 0.13, 0.09, 0.12])
        fig.text(0.06, 0.315, "AC = 맥박 기본 주파수 ±0.3 Hz 성분의 폭.  SNR = 점등/꺼짐 구간 0.5–8 Hz 성분 비.  "
                 "잡음 = LED 꺼짐 구간 0.5–8 Hz rms", fontsize=8, color="0.35")

        fig.text(0.06, 0.275, "3. 측정 조건과 해석", fontsize=12, fontweight="bold")
        notes = (
            "• 회로: KY-039(IR LED 분리) + Red LED 2개, IR LED 1개, 각 330 Ω, AFG1022 CH1 = Red, CH2 = IR, 센서 Vcc 5 V\n"
            "• 측정: 손가락을 한 번 고정하고 Red 3회 → IR 3회 연속 측정, 각 120 s (RTB2002, USB로 전체 저장)\n"
            "• DC = LED 꺼짐 전압 - 켜짐 전압 (바로 앞뒤 꺼짐 구간 기준),  AC = 맥박 주파수 ±0.3 Hz 성분의 폭\n"
            "• f01_ir은 측정 중 손가락이 움직여 제외하고 f04_ir로 재측정\n"
            "• R 약 0.96은 건강한 성인 기대값(0.47–0.63)보다 크다. 경험식은 상용 센서(660/940 nm)에 맞춘 값이라\n"
            "   이 LED·포토트랜지스터 조합에서는 보정이 필요하고, Red와 IR을 약 12분 간격으로 따로 잰 점,\n"
            "   Red 맥박이 잡음의 약 2배 수준인 점도 R을 흔든다 (IR f04의 AC/DC 감소가 final_3의 R을 키움)")
        fig.text(0.06, 0.255, notes, fontsize=9, va="top", linespacing=1.75)
        footer(fig, "1 / 2")
        pdf.savefig(fig)
        plt.close(fig)

        # ---------------------------------------------------- 2쪽: 그림
        image_page(pdf, [
            (OUT / "figures/final_waveforms.png", "그림 1. 측정 파형과 스펙트럼",
             "위: 센서 출력 원본. 빛이 강할수록 출력이 내려가므로 LED 켜짐 구간이 아래에 있다. 화살표 = DC.\n"
             "가운데: 켜짐 구간을 0.5–8 Hz로 걸러 DC로 나눈 맥박 파형 (AC/DC, %).\n"
             "아래: 최종 측정 전체의 평균 스펙트럼. 맥박 기본 주파수와 2배·3배 고조파가 LED 꺼짐(잡음)보다 뚜렷하다."),
            (OUT / "figures/final_R.png", "그림 2. AC/DC와 R",
             "왼쪽: 점등 구간 하나하나의 AC/DC. 같은 파일 안에서도 맥박 크기가 구간마다 ±15 % 정도 달라진다.\n"
             "오른쪽: 회차별 R과 통합 R. 초록 띠는 건강한 성인 범위(SpO₂ 95–99 %). Red와 IR을 순서대로 따로 쟀기 때문에\n"
             "회차 짝보다 모든 구간을 모은 통합 R을 대표값으로 쓴다."),
        ], "2 / 2")
    print(f"저장: {OUT / 'PPG_final_results.pdf'}")


if __name__ == "__main__":
    main()
