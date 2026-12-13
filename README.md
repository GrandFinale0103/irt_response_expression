# BFI-2 응답형식에 따른 채점함수 간격의 차이: 명목반응모형(NRM) 분석 R 코드

「BFI-2의 응답형식에 따른 채점함수 간격의 차이: 명목반응모형을 활용한 분석 계획서」(2026-12-13 수정본)를
그대로 구현한 R 코드이다. IRT 추정은 모두 `mirt`를 쓰고, 서열 CFA는 `lavaan`을 쓴다.

> 이 저장소에는 **원 자료와 분석 결과가 들어 있지 않다.**
> `tools/simulate_example_data.R`가 만드는 모의자료는 코드가 끝까지 돌아가는지 확인하는 용도일 뿐이며,
> 모의자료로 얻은 결과나 그림은 어떤 의미도 없다.

## 1. 준비

1. **R 4.2 이상**과 패키지를 설치한다.
   ```r
   install.packages(c("mirt", "lavaan", "ggplot2", "ragg", "systemfonts", "readr"))
   ```
   개발·점검 환경: R 4.4, mirt 1.47, lavaan 0.7-2, ggplot2 4.0.5 (실행 후 `output/sessionInfo.txt`에 실제 버전이 기록됨)
2. OSF(Study 1)의 `study1data.csv`를 `data/` 폴더에 넣는다.
3. `R/00_settings.R`를 연다. 처음 한 번은 다음을 확인한다.
   - `FORMAT_RECODE`: CSV의 `self_condition` 값 → `L / E / ISF / ISL` 대응표.
     처음 실행하면 `01_preprocess.R`가 CSV의 실제 값을 출력하고, 표에 없는 값이 있으면 멈춘다.
   - `REVERSE_KEYED_ITEMS`: 묵인반응 방법요인(CFA-4)의 부호에만 쓴다. 논문 부록과 대조한다.
   - 재표집·민감도 분석 스위치(`RUN_PARAMETRIC_BOOTSTRAP` 등)는 기본으로 꺼져 있다.

## 2. 실행

R 콘솔에서 이 폴더를 작업 폴더로 두고:

```r
source("run_all.R")
```

또는 터미널에서:

```bash
Rscript run_all.R
```

- 적합한 모형은 `output/models/`에 저장되고, 다시 실행하면 재사용된다.
  자료 파일이나 추정 설정이 바뀌면 지문(MD5)이 달라져 자동으로 새로 적합한다.
- 코드 점검만 하려면 가벼운 설정으로 모의자료에 실행한다 (결과 해석 금지):

```bash
Rscript tools/simulate_example_data.R
```

```bash
BFI_DATA_PATH=data/example_simulated.csv BFI_OUTPUT_DIR=output_test BFI_RUN_MODE=quick Rscript run_all.R
```

## 3. 파일 구성과 실행 순서

| 파일 | 계획서 | 하는 일 |
|---|---|---|
| `R/00_settings.R` | §15 | 경로, 유의수준, 형식, 문항표, 시드, 추정 설정, 그래프 설정 (여기만 고치면 됨) |
| `R/functions_utils.R` | | 로그, 캐시, 다중검정 보정(계획 검정 수 유지), CSV 저장 |
| `R/functions_nrm.R` | §5, §7 | mirt 모수표·제약 생성(ak1~ak3만), 다중 시작값 적합, LRT, Wald, 자료 생성 |
| `R/functions_workflow.R` | | 영역 단위 모형 묶음(U1/U2/C1/C2, 형식 쌍, 단일집단, 문항별) 적합 |
| `R/functions_graph.R` | §14.2 | 공통 그래프 설정 (아래 4절) |
| `R/01_preprocess.R` | §2–3 | 자료 확인, 범주 빈도, 빈 범주 문항 제외, 표 1 |
| `R/02_dimensionality.R` | §4.1–4.2 | CFA-1~4(WLSMV; 보조 MLR), ECV·ωH·ωT·PUC |
| `R/03_nrm_verification.R` | §15.1 | 한 영역에서 자유모수 수·df=9·제약값·내포·잠재분포 고정 검증 (실패 시 중단) |
| `R/04_nrm_main_models.R` | §7–11 | 다집단 U1/U2/C1/C2, 형식 쌍 모형, 단일집단 U/C/GPCM 적합 |
| `R/05_item_level_tests.R` | §8.3 | 문항별 U2(i) 검정(df=9), BH/Holm(n=55), 영역별 집계, 문항 쌍별 후속 |
| `R/06_format_tests.R` | §8.1–8.4, §9 | 영역 omnibus, 형식 쌍 LRT, 평균 간격 공동 Wald(df=9), 간격 대비 |
| `R/07_scoring_estimates.R` | §6 | 채점함수, 간격, D, CBD(델타법 SE), 이상값 표시 |
| `R/08_model_fit.R` | §10, §4.3, §11 | U vs C LRT·정보준거·C2, 다집단 합 확인, Q3/AQ3, 범주 적합, GPCM |
| `R/09_bootstrap.R` | §12.2–12.3 | 모수적 부트스트랩 LRT, 비모수 부트스트랩 CI, AQ3 임계값 시뮬레이션 |
| `R/10_sensitivity.R` | §12.3 | 최소 빈도 5, 완전응답, 수치 설정, 비정규 잠재분포, 사전분포, bifactor NRM |
| `R/11_predictive_cv.R` | §10.3 | U와 C의 예측 로그우도 차이 (δ 미확정 → 탐색적) |
| `R/12_figures.R` | §14.2 | 그림 11종 |
| `run_all.R` | | 위 순서대로 실행 |
| `tools/simulate_example_data.R` | | 코드 점검용 모의자료 생성 |

### 모형 요약

| 모형 | 문항 간 채점함수 | 형식 간 채점함수 | 자유모수 |
|---|---|---|---:|
| U1 | 자유 | 자유 | 32J |
| U2 | 문항별 자유 | 같은 문항은 네 형식 동일 | 23J |
| C1 | 형식 안 모든 문항 동일 | 자유 | 20J+12 |
| C2 | 모든 문항 동일 | 네 형식 동일 | 20J+3 |

식별: `ak0 = 0, ak4 = 4, d0 = 0`, 네 형식 모두 θ ~ N(0, 1). 제약은 모수표(`pars = "values"`)에서
모수번호를 찾아 `constrain`으로 건다. `invariance = "intercepts"`는 쓰지 않는다.

## 4. 그림 설정

| 요구 | 구현 |
|---|---|
| 한글 문서에서 12pt | 그림을 본문 폭 **15 cm**(A4, 좌우 여백 30 mm)로 저장하고 글자를 12pt(눈금 11pt)로 지정. PNG 600 dpi + PDF |
| 한국어 라벨 | 축·범례·패널 모두 한국어. AIC, BIC, D, CBD, p처럼 바꿀 수 없는 것만 영문 |
| 패널 배치 통일 | 모든 그림이 5개 요인을 **3행 × 2열**(외향성·친화성 / 성실성·부정적 정서성 / 개방성·범례)에 배치 |
| 흑백 구분 | 형식 색의 명도(L*)가 9·42·63·81로 크게 다름 + 선 종류(실선·점선·1점쇄선·긴 파선) + 점 모양(원·삼각형·사각형·마름모, 검은 테두리). 면은 명도가 다른 채우기 + 검은 테두리 |

**한글(HWP)에 넣는 법:** [입력] → [그림]으로 PNG를 넣은 뒤 [그림 속성] → [크기]에서 너비가 15 cm인지 확인한다.
크기를 바꾸면 글자 크기도 같은 비율로 바뀐다(예: 12 cm로 줄이면 약 9.6pt). 본문 폭이 다르면
`00_settings.R`의 `FIG_WIDTH_CM`을 바꾸고 `12_figures.R`만 다시 실행한다.
글꼴은 `FIG_FONT_CANDIDATES` 순서(맑은 고딕 → 나눔고딕 → …)로 설치된 것을 쓴다.

## 5. 주요 출력 (`output/`)

| 파일 | 내용 |
|---|---|
| `tables/table01_data_summary.csv` | 표 1. 자료 특성 |
| `tables/table02_dimensionality.csv` (+ `table02a`, `table02b`) | 표 2. CFA 적합도, ECV·ωH·PUC, 최대 AQ3 |
| `tables/table03_single_group_fit.csv` | 표 3. 단일집단 U/C 적합도, U–C LRT |
| `tables/table04_format_omnibus.csv` | 표 4. U1–U2, C1–C2 (Holm 5개, 통합 Holm 10개, 부트스트랩 p) |
| `tables/table05_format_pairwise.csv` | 표 5. 형식 쌍별 LRT |
| `tables/scoring_estimates.csv` | 표 6. 채점함수·간격·SE/CI·D·CBD·이상값 표시 |
| `tables/table07_gap_contrasts.csv` | 표 7. 간격별 직접 비교 |
| `tables/table08_sensitivity.csv` | 표 8. 민감도 분석 |
| `tables/item_scoring_omnibus.csv` | 표 9. 60문항 행: 문항별 LRT, BH/Holm 보정 p, 판정, 제외·실패 사유 |
| `tables/item_scoring_summary_by_domain.csv` | 표 10. J0, J, T, S, S/T, S/J, S/J0, 유의·검정 불가 문항 번호 |
| `tables/item_scoring_pairwise.csv`, `item_scoring_pairwise_gaps.csv` | 표 11. 문항별 형식 쌍 LRT, 간격 차이 CI |
| `tables/item_scoring_pairwise_summary.csv` | 표 12. 영역 × 형식 쌍 집계 |
| `tables/common_scoring_summary.csv` | 제약 NRM의 영역 단위 집계 |
| `tables/model_estimation_checks.csv`, `verification_checks.csv` | 수렴·자유모수·시작값 재현·제약 점검 |
| `figures/fig01 ~ fig11` | 그림 (PNG, PDF) |
| `models/*.rds` | 적합 모형 캐시 (`nrm_main_<영역>.rds` 등) |
| `analysis_log.txt`, `sessionInfo.txt` | 실행 기록, 패키지 버전 |

## 6. 실행 시간과 주의 사항 (모의자료 점검 기준)

- 점검 환경(4코어 리눅스, `quick` 모드: 구적점 31, 시작값 2개)에서 01~08단계가 약 30분 걸렸다.
  `full` 모드(구적점 61, 시작값 6개)는 이보다 몇 배 오래 걸린다. 모형은 저장되므로 중간에 멈춰도 이어서 실행된다.
- 계산량이 큰 단계는 `00_settings.R`에서 기본으로 꺼 두었다.
  - 비정규 잠재분포(Davidian)와 bifactor NRM 민감도 분석은 `quick` 모드에서도 다집단 모형 하나에 수 분 이상 걸린다.
  - 부트스트랩은 반복마다 모형을 다시 적합하므로 B에 비례해 오래 걸린다. `N_CORES`로 병렬 처리할 수 있다(윈도우 가능).
- **비모수 부트스트랩의 실패율:** 최소 범주 빈도가 1~4인 문항×형식이 많아서, 응답자를 복원추출하면 어떤 범주가
  비는 반복이 자주 생긴다. 이런 반복은 계획서대로 범주를 합치지 않고 "실패"로 기록한다(`bootstrap_failure_rate.csv`).
  모의자료에서는 영역별 실패율이 40~80%였다. 실제 자료에서도 실패율이 높으면 유효 반복만으로 만든 CI는
  선택편향에 취약하므로, 계획서 §12.2의 기준(5%/10%)에 따라 해석을 제한해야 한다.
- 모수적 부트스트랩은 생성 자료에 빈 범주가 생긴 반복을 같은 방식으로 실패로 기록한다.

## 7. 실패·결측 처리 원칙

- 적합 실패·미수렴·내포 위반(자유모형 LL < 제약모형 LL)은 p = NA와 사유로 기록한다. 실패를 p = 1이나 비유의로 바꾸지 않는다.
- 내포 위반이 생기면 제약모형의 해에서 자유모형을 다시 적합하고, 개선되면 새 해로 바꾼 뒤 검정을 다시 한다.
- 다중검정 보정은 계획한 계열 크기(예: 문항별 55, 문항 쌍별 330, 간격 1,320)를 `p.adjust(n = )`로 유지한다.
- 빈 범주 문항은 네 형식 모두에서 제외하며, 결과표에는 60문항을 모두 남기고 "사전 제외"로 표시한다.
