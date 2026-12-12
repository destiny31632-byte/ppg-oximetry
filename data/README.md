# 측정 데이터

모든 CSV는 스코프 CH1 한 채널: 첫 줄 `in s,CH1 in V`, 이후 시간(s, 화면 가운데가 0)과 전압(V).
`m01`–`m06`, `f01`–`f04`는 `src/read_scope.py`로 USB에서 읽은 120초 전체 기록이다.

## 공통 조건

| 항목 | 설정 |
|---|---|
| 센서 | KY-039 (IR LED 제거), 포토트랜지스터 + 10 kΩ 풀업, Vcc 5 V |
| LED | 최종 측정: Red 2개(병렬)와 IR 1개, LED마다 330 Ω 직렬, AFG1022 CH1 = Red, CH2 = IR |
| AFG | 부하 High-Z, 사각파 0.05 Hz (10초 켜짐 / 10초 꺼짐), Low 0 V. 최종 IR(f02–f04)은 주기 30초 (15초 / 15초) |
| 스코프 | RTB2002 CH1, DC 결합, 10 s/div (−60 ~ +60 s), Single, High Res |
| 차광 | 암막으로 손가락과 센서 주변의 빛을 막음 |

## 파일별 기록

| 파일 | LED | 구동 전압 | 결과 | 메모 |
|---|---|---|---|---|
| p01_setup_error.csv | — | — | 사용 안 함 | 가로 1 ms/div라 12 ms만 기록, 프로브 배율이 맞지 않아 34.7 V에서 잘림 |
| p02_partial_save.csv | — | — | 사용 안 함 | USB 메모리로 CSV 저장 시 앞 25초만 저장. 이후 손가락이 떨어져 화면 아래로 잘림 |
| p03_partial_save.csv | — | — | 사용 안 함 | 앞 8초만 저장. 약 1 V/div라 해상도 10 mV. 빛이 새서 2.8 V |
| p04_partial_save.csv | — | — | 사용 안 함 | 240초 화면 중 7초만 저장. 화면 아래(3.497 V)로 잘림 |
| m01_ir_5V.csv | IR | 5 V | 맥박 약함 | 200 mV/div. 빛이 약해 DC 약 160 mV |
| m02_ir_9V.csv | IR | 9 V | 맥박 검출 실패 | 200 mV/div. DC 약 173 mV |
| m03_ir_9V.csv | IR | 9 V | **성공** | 손가락 배치 조정 후 DC 약 597 mV (차광 보강 전) |
| m04_red_leak.csv | Red | — | 빛 샘 | 빛이 손가락 옆으로 새어 DC 약 2.8 V. AC/DC가 매우 작아 R이 0.15로 나옴 |
| m05_red_7V.csv | Red | 7 V | 맥박 약함 | 차광 보강 후 DC 약 167 mV. 맥박이 잡음과 비슷한 크기 |
| m06_red_7V.csv | Red | 7 V | **성공** | 차광 보강 + 배치 조정. DC 약 380–395 mV |
| p05_ir_ch1_on.csv | IR | 8.5 V | 사용 안 함 | AFG CH1(Red)도 켜져 있어 전압 수준이 4개 |
| f01_red.csv | Red | 7–8 V | **최종** | 손가락 고정 + 암막 차광. DC 약 304 mV |
| f02_red.csv | Red | 7–8 V | **최종** | DC 약 336 mV |
| f03_red.csv | Red | 7–8 V | **최종** | DC 약 319 mV |
| f01_ir.csv | IR | 8.5 V | 사용 안 함 | 첫 점등 구간 −39 s에 손가락이 움직여 약 60 mV 계단 → f04_ir로 재측정 |
| f02_ir.csv | IR | 8.5 V | **최종** | DC 약 611 mV. AFG 30 s 주기(15 s 켜짐) |
| f03_ir.csv | IR | 8.5 V | **최종** | DC 약 615 mV |
| f04_ir.csv | IR | 8.5 V | **최종** | DC 약 615 mV (f01_ir 재측정) |

최종 측정(f*)은 손가락을 한 번 고정한 채 Red 3회 → IR 3회 순서로 연속 측정했다.
전체 수치는 `results/files_summary.csv`, 구간별 수치는 `results/segments.csv`에 있다.

## 알려진 한계

- 예비 측정(m*)은 Red와 IR의 손가락 배치가 서로 달랐다. 최종 측정(f*)은 배치는 같지만 Red와 IR을
  약 12분 간격으로 따로 쟀다. Red와 IR을 번갈아 켜서(AFG CH1/CH2 위상을 엇갈림) 한 번에 재면 시간차도 없앨 수 있다.
- IR 9 V(m02, m03)는 330 Ω에서 약 20 mA로 LED 정격에 가까워, 최종 측정은 8.5 V로 낮췄다.
- LED OFF 구간에도 0.5–8 Hz 잡음이 약 1.1 mV rms 있다. 원인 후보는 센서 Vcc 리플이다.
  확인하려면 스코프 CH2로 Vcc를 같이 기록한다.
