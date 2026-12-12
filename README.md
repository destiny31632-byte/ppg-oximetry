# Red/IR PPG 산소포화도 측정 — 신호처리 분석 코드와 데이터

2026-2 바이오전기전자실험 PPG 프로젝트. KY-039 센서 하나에 Red LED와 IR LED를 한 번에 한 파장씩 켜서
손가락을 통과한 빛을 재고, 맥박 성분(AC)과 정상 성분(DC)으로 R과 SpO₂를 구한다.

```
R    = (AC_Red / DC_Red) / (AC_IR / DC_IR)
SpO₂ = -3.3 R² - 21.1 R + 109.6      (R 0.4 ~ 3.4에서만 사용)
```

## 폴더

| 경로 | 내용 |
|---|---|
| `src/analyze_ppg.py` | **주 분석 코드.** 구간 나누기 → DC → 맥박수 → AC(4가지 방법) → R, SpO₂, 잡음 표와 그림 |
| `src/report_figures.py` | 최종 측정(final_*)을 레포트용 그림 두 장과 표로 정리 |
| `src/discussion_analysis.py` | 결과레포트 분석질문의 계산: AC 방법·필터 범위·회로 필터·꺼짐 전압·LED 파장에 따른 R, LED 전류, 잡음 |
| `src/draw_circuit.py` | 회로도 그림 |
| `src/make_report_pdf.py` | 최종 결과 표와 그림을 `results/PPG_final_results.pdf` 한 파일로 정리 |
| `src/sim_filter_stage.py` | 측정 잡음을 그대로 써서, 뒤에 LPF나 AC 증폭단을 달면 R이 어떻게 달라지는지 시뮬레이션 |
| `src/read_scope.py` | 스코프(RTB2002) 파형을 USB(VISA)로 통째로 읽어 CSV로 저장 (수업 제공 코드) |
| `src/waveform.py`, `src/filter_example.py` | CSV 읽기, 대역통과 필터, 스펙트럼 (수업 제공 코드) |
| `data/raw/` | 측정 원본 CSV (시간 s, CH1 V) |
| `data/files.csv` | 파일마다 켠 LED, 분석 여부, 측정 조건 메모 |
| `data/runs.csv` | R을 계산할 Red/IR 파일 짝 |
| `data/README.md` | 측정 조건과 파일별 기록 |
| `results/` | 분석 결과 (`final_summary.md`, `discussion.md`, `summary.md`, CSV 표, `figures/`) |

## 실행

```powershell
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt
.venv\Scripts\python src\analyze_ppg.py
.venv\Scripts\python src\report_figures.py
.venv\Scripts\python src\discussion_analysis.py
.venv\Scripts\python src\draw_circuit.py
.venv\Scripts\python src\make_report_pdf.py
.venv\Scripts\python src\sim_filter_stage.py
```

새로 측정한 파일 하나만 빨리 확인할 때:

```powershell
.venv\Scripts\python src\analyze_ppg.py --file data\raw\새파일.csv --led red
```

새 측정을 정식으로 추가하려면 `data/raw/`에 CSV를 넣고 `data/files.csv`에 한 줄, Red/IR 짝이면
`data/runs.csv`에 한 줄을 추가한 뒤 다시 실행한다.

## 측정 방법 요약

- 회로: KY-039의 IR LED는 양쪽 다리를 잘라 모듈에서 떼고 브레드보드에 따로 꽂았다. Red LED 2개(병렬)는 AFG CH1,
  IR LED 1개는 CH2에 연결하고 LED마다 330 Ω을 하나씩 달았다. LED와 센서 사이의 거리는 두 파장이 비슷하도록 맞췄다.
  센서 출력 S = Vcc − I_photo × 10 kΩ 이므로 **빛이 강할수록 전압이 내려간다.**
- AFG1022: 부하 High-Z, 사각파 0.05 Hz (10초 켜짐 / 10초 꺼짐, 최종 IR은 15초 / 15초), Low 0 V, High = LED 구동 전압.
- 전원 NGE100: 센서 Vcc 5 V (전류 제한 0.1 A).
- 스코프 RTB2002: CH1 DC 결합, 10 s/div (120초), Single, High Res. 측정이 끝나면 `read_scope.py`로 저장.
  (USB 메모리에 CSV로 저장하면 롤 모드 화면의 일부만 저장되어 쓸 수 없었다 → `data/raw/p02~p04`)
- 손가락은 센서 위에 고정하고 암막으로 주변 빛을 막는다.

## 분석 방법 (`src/analyze_ppg.py`)

1. **구간 나누기**: 0.2초 이동평균 후 전압 수준을 k-평균으로 나누고, 가장 높은 수준을 LED OFF로 본다.
   전환 직후 1초와 전환 직전 0.3초는 버리고, 기록 시작에 걸친 구간과 4초보다 짧은 구간도 버린다.
2. **DC** = (바로 앞뒤 OFF 구간 평균) − (점등 구간 평균). 센서 자체의 오프셋과 주변광을 빼기 위해서다.
3. **맥박수**: 0.5–8 Hz 대역통과(2차 Butterworth, 양방향)한 파형의 봉우리 간격 중앙값.
   스펙트럼(0.6–3 Hz)에서 가장 큰 주파수도 구해 AC를 뽑을 때의 중심 주파수로 쓴다.
4. **AC** (방법별로 비교):
   - `fund` — 맥박 기본 주파수 ±0.3 Hz만 남긴 파형의 폭(2.5–97.5% 백분위). 잡음에 가장 강해서 기본값으로 쓴다.
   - `fund_corr` — `fund`에서 LED OFF 구간의 같은 대역 잡음을 제곱으로 뺀 값 √(AC² − noise²).
   - `beat` — 박동마다 골→봉우리 높이의 중앙값.
   - `maxmin` — 0.5–8 Hz 파형의 최댓값 − 최솟값 (잡음이 그대로 들어가서 과대평가됨).
5. **R**: 구간마다 AC/DC를 구해 중앙값을 쓰고, 모든 Red 구간 × IR 구간 짝의 최소–최대를 범위로 함께 적는다.
   비교용으로 OFF를 빼지 않은 R(DC = 점등 전압 그대로)도 계산한다.
6. **잡음**: LED OFF 구간의 0.5–8 Hz, 55–65 Hz, 70 Hz 이상 성분 rms.

## 최종 결과

손가락을 한 번 고정한 채로 Red 3회(f01–f03_red)를 잰 뒤 IR 3회(f02–f04_ir)를 연속으로 쟀다.
f01_ir은 측정 중 손가락이 움직여 제외하고 f04_ir로 다시 쟀다. 자세한 수치는 `results/final_summary.md`,
표와 그림을 모은 PDF는 [`results/PPG_final_results.pdf`](results/PPG_final_results.pdf).

| | Red AC/DC | IR AC/DC | R | SpO₂ |
|---|---|---|---|---|
| 통합 (Red 16구간, IR 12구간) | 1.76 % | 1.83 % | **0.96** (95 % 구간 0.87–1.11) | **약 86 %** |
| 회차별 (final_1 / 2 / 3) | 1.77 / 1.61 / 1.95 % | 1.95 / 1.97 / 1.44 % | 0.90 / 0.82 / 1.36 | 88 / 90 / 75 % |

![최종 파형](results/figures/final_waveforms.png)
![최종 R](results/figures/final_R.png)

- 맥박은 Red와 IR 모두 모든 점등 구간에서 보이고, 스펙트럼에 기본 주파수(약 72 BPM)와 2배·3배 고조파가 있다.
- R은 건강한 성인 기대값(0.47–0.63, SpO₂ 95–99 %)보다 크다. 원인으로 보는 것:
  - 경험식 계수는 상용 센서(660/940 nm LED, 전용 광검출기)에 맞춰 보정된 값이다. 이 실험의 LED 파장과
    KY-039 포토트랜지스터의 파장별 감도는 이와 달라 같은 혈액에서도 R이 달라진다.
  - Red 3회를 먼저, IR 3회를 나중에 쟀다. 그 사이 손가락 혈류(맥박 크기)가 바뀌면 R에 그대로 들어간다.
    IR의 AC/DC가 f02·f03(1.95, 1.97 %)에서 f04(1.44 %)로 줄어든 것이 그 예다. 그래서 회차 짝보다 통합 R을 대표값으로 쓴다.
  - 0.5–8 Hz 잡음이 약 1.1 mV rms로, Red 맥박(약 5 mV 폭)에 비해 작지 않다. 이 잡음은 스코프 설정과 무관해
    스코프 앞(센서·전원)에서 생기므로, 뒤에 LPF나 증폭단을 달아도 줄지 않는다(`src/sim_filter_stage.py`).

예비 측정(서로 다른 배치에서 잰 Red와 IR) 결과는 `results/summary.md`의 pilot_* 행에 있다.

## 참고

- 수업 자료: 2026-2 PPG 프로젝트 Red/IR Oximetry 학생용
- `src/read_scope.py`, `src/waveform.py`, `src/filter_example.py`, `src/plot_waveform.py`, `src/make_example.py`는
  수업에서 제공한 코드다.
