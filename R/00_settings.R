# =============================================================================
# 00_settings.R
# 분석 전체에서 사용하는 설정을 한 곳에 모아 둔 파일
# -----------------------------------------------------------------------------
# - 경로, 유의수준, 응답형식, 문항 구성, 시드, 추정 설정, 그래프 설정을
#   모두 이 파일에서만 바꾸면 된다.
# - 다른 스크립트는 이 파일을 source()한 뒤 여기 정의된 객체를 그대로 사용한다.
# - 문항은 항상 BFI-2 원문항 번호(1~60)로 다룬다. 반복문의 위치(1번째, 2번째…)를
#   문항 번호 대신 쓰지 않는다.
# =============================================================================


# -----------------------------------------------------------------------------
# 0-1. 경로
# -----------------------------------------------------------------------------
# 이 프로젝트 폴더(= run_all.R이 있는 폴더)를 작업 폴더로 두고 실행한다.
# 원 자료(study1data.csv)는 OSF에서 내려받아 data/ 폴더에 넣는다.
#   (환경변수 BFI_DATA_PATH, BFI_OUTPUT_DIR가 있으면 그 값을 우선 사용한다.
#    모의자료로 코드를 점검할 때 원 자료 경로를 건드리지 않기 위한 장치이다.)
DATA_PATH   <- Sys.getenv("BFI_DATA_PATH", unset = file.path("data", "study1data.csv"))
OUTPUT_DIR  <- Sys.getenv("BFI_OUTPUT_DIR", unset = "output")   # 모든 결과의 최상위 폴더
TABLE_DIR   <- file.path(OUTPUT_DIR, "tables")   # CSV 결과표
FIGURE_DIR  <- file.path(OUTPUT_DIR, "figures")  # 그림(PNG, PDF)
MODEL_DIR   <- file.path(OUTPUT_DIR, "models")   # 적합한 모형 객체(RDS) 캐시
LOG_PATH    <- file.path(OUTPUT_DIR, "analysis_log.txt")

# (선택) 문항 내용을 결과표에 넣고 싶으면 아래 CSV를 만든다.
#   열: item(1~60), item_text(문항 내용)
#   파일이 없으면 "BFI-2 n번" 형태의 이름만 기록한다.
ITEM_TEXT_PATH <- file.path("data", "item_text.csv")


# -----------------------------------------------------------------------------
# 0-2. 실행 모드
# -----------------------------------------------------------------------------
# "full"  : 계획서의 설정 그대로 실행 (시간이 오래 걸림)
# "quick" : 코드가 끝까지 돌아가는지 확인하기 위한 가벼운 설정
#           (구적점·시작값·반복 수를 줄임). 결과를 해석하는 데 쓰지 않는다.
RUN_MODE <- Sys.getenv("BFI_RUN_MODE", unset = "full")

# 저장해 둔 모형/결과가 있으면 다시 쓰고, 없거나 설정·자료가 바뀌었으면 새로 적합한다.
USE_CACHE <- TRUE


# -----------------------------------------------------------------------------
# 0-3. 유의수준과 시드
# -----------------------------------------------------------------------------
ALPHA <- 0.05
SEED  <- 2026        # 기본 시드. 재표집 반복마다 SEED + 반복번호를 사용한다.


# -----------------------------------------------------------------------------
# 0-4. 응답형식(집단)
# -----------------------------------------------------------------------------
GROUP_VAR <- "self_condition"                  # 집단 변수 이름
FORMATS   <- c("L", "E", "ISF", "ISL")         # 분석에서 쓰는 형식 코드(순서 고정)

# CSV에 저장된 self_condition 값 → 위 형식 코드로 바꾸는 표.
#   이름(왼쪽) = CSV에 실제로 저장된 값, 값(오른쪽) = 형식 코드
#   예) CSV에 1,2,3,4로 저장되어 있다면 c("1"="L", "2"="E", "3"="ISF", "4"="ISL")
#   01_preprocess.R이 CSV의 실제 값을 출력해 주므로, 처음 실행할 때 확인하고 고친다.
FORMAT_RECODE <- c("L" = "L", "E" = "E", "ISF" = "ISF", "ISL" = "ISL")

# 그래프·표에 쓸 한국어 이름
FORMAT_LABELS_KO <- c(
  L   = "원형 리커트(L)",
  E   = "확장형(E)",
  ISF = "문항특정 전체표기(ISF)",
  ISL = "문항특정 양극표기(ISL)"
)

# 계획 대비로 따로 표시하는 형식 쌍 (중간범주 언어 표기 유무)
PLANNED_CONTRAST <- c("ISF", "ISL")

# 6개 형식 쌍 (L–E, L–ISF, L–ISL, E–ISF, E–ISL, ISF–ISL)
FORMAT_PAIRS <- combn(FORMATS, 2, simplify = FALSE)


# -----------------------------------------------------------------------------
# 0-5. 문항 구성 (BFI-2 원문항 번호 기준)
# -----------------------------------------------------------------------------
ITEM_PREFIX <- "self_BFI_"     # CSV 열 이름 = ITEM_PREFIX + 문항번호
N_CATEGORIES <- 5              # 응답범주 수 (CSV 값 1~5, 모형 수식에서는 0~4)

DOMAINS <- c("E", "A", "C", "N", "O")
DOMAIN_LABELS_KO <- c(
  E = "외향성",
  A = "친화성",
  C = "성실성",
  N = "부정적 정서성",
  O = "개방성"
)

# 하위요인별 문항 번호 (계획서 §2.2 표)
FACET_ITEMS <- list(
  E = list(Sociability            = c(1, 16, 31, 46),
           Assertiveness          = c(6, 21, 36, 51),
           EnergyLevel            = c(11, 26, 41, 56)),
  A = list(Compassion             = c(2, 17, 32, 47),
           Respectfulness         = c(7, 22, 37, 52),
           Trust                  = c(12, 27, 42, 57)),
  C = list(Organization           = c(3, 18, 33, 48),
           Productiveness         = c(8, 23, 38, 53),
           Responsibility         = c(13, 28, 43, 58)),
  N = list(Anxiety                = c(4, 19, 34, 49),
           Depression             = c(9, 24, 39, 54),
           EmotionalVolatility    = c(14, 29, 44, 59)),
  O = list(AestheticSensitivity   = c(5, 20, 35, 50),
           IntellectualCuriosity  = c(10, 25, 40, 55),
           CreativeImagination    = c(15, 30, 45, 60))
)

FACET_LABELS_KO <- c(
  Sociability = "사교성", Assertiveness = "주장성", EnergyLevel = "활력",
  Compassion = "연민", Respectfulness = "존중", Trust = "신뢰",
  Organization = "조직성", Productiveness = "생산성", Responsibility = "책임감",
  Anxiety = "불안", Depression = "우울", EmotionalVolatility = "정서적 변동성",
  AestheticSensitivity = "심미적 민감성", IntellectualCuriosity = "지적 호기심",
  CreativeImagination = "창의적 상상력"
)

# BFI-2 원척도에서 역문항(원래 부정 방향으로 채점되는 문항) 번호.
#   Soto & John(2017)의 채점키. CSV는 이미 역채점된 방향으로 저장되어 있으므로
#   여기서는 역채점에 쓰지 않고, CFA-4(묵인반응 방법요인)의 적재량 부호
#   (원 정문항 +1, 원 역문항 -1)에만 사용한다.
#   ※ 논문 부록의 문항표와 한 번 더 대조할 것.
REVERSE_KEYED_ITEMS <- c(3, 4, 5, 8, 9, 11, 12, 16, 17, 22, 23, 24, 25, 26, 28,
                         29, 30, 31, 36, 37, 42, 44, 45, 47, 48, 49, 50, 51, 55, 58)

# 계획서 §3.2에서 예상한 제외 문항 (어느 한 형식이라도 빈 범주가 있는 문항).
#   실제 제외는 01_preprocess.R이 자료에서 직접 계산하며, 이 목록과 다르면 로그에 경고한다.
EXPECTED_EXCLUDED_ITEMS <- c(2, 7, 10, 43, 47)

# 계획서 §3.1·§2.1에서 확인한 자료 특성 (재현 확인용)
EXPECTED_N_BY_FORMAT <- c(L = 341, E = 329, ISF = 331, ISL = 334)
EXPECTED_N_MISSING   <- 212


# -----------------------------------------------------------------------------
# 0-6. 희소 범주 기준 (본 연구의 수치적 안정성 점검 기준. 보편 규칙 아님)
# -----------------------------------------------------------------------------
SPARSE_VERY <- 5    # 최소 빈도 1~4  → "매우 희소"
SPARSE_LOW  <- 10   # 최소 빈도 5~9  → "희소"

# 최소 빈도 5 이상 문항만 쓰는 민감도 분석의 실행 조건
SENS_MIN_ITEMS        <- 6        # 남은 문항이 이 수보다 적으면 실행하지 않음
SENS_SKIP_DOMAINS     <- c("A")   # 친화성(3문항만 남음)은 자동 실행하지 않음 (§3.2)


# -----------------------------------------------------------------------------
# 0-7. NRM 추정 설정 (계획서 §5.4)
# -----------------------------------------------------------------------------
EST_MAIN <- list(
  quadpts       = 61,       # 구적점 수
  TOL           = 1e-5,     # 수렴 허용오차
  NCYCLES       = 5000,     # 최대 EM 반복 수
  n_random_starts = 5,      # 기본 시작값 외에 추가로 시도할 교란 시작값 수
  SE_type       = "Oakes"   # 관측정보행렬 기반 표준오차
)

EST_SENSITIVITY <- list(    # 수치 안정성 민감도 분석용
  quadpts       = 121,
  TOL           = 1e-6,
  NCYCLES       = 10000,
  n_random_starts = 10,
  SE_type       = "Oakes"
)

# 문항별 U2(i), 형식 쌍 모형처럼 "U1에서 제약 몇 개만 추가한" 모형은
# U1 추정값을 시작값으로 쓰고, 추가 교란 시작값은 이 수만큼만 시도한다.
N_RANDOM_STARTS_FOLLOWUP <- 1

# 교란 시작값의 크기
START_JITTER_SD <- 0.5      # ak, d 에 더하는 정규잡음의 표준편차
START_A_RANGE   <- c(0.7, 1.3)  # a 에 곱하는 균등분포 범위

# 로그우도 비교 허용치: 제약모형 LL이 자유모형 LL보다 이 값 이상 크면
# "자유모형이 최대점에 도달하지 못함"으로 보고 재추정한다.
LL_TOLERANCE <- 0.01

# 채점함수 절댓값이 이 값을 넘으면 추정 문제 신호로 표시(자동 제거 기준 아님, §12.1)
EXTREME_SCORING_ABS <- 10
# 공통 변별도가 이 값보다 작으면 "0 근접"으로 표시
NEAR_ZERO_A <- 0.10


# -----------------------------------------------------------------------------
# 0-8. 문항별 후속 검정 (§8.3)
# -----------------------------------------------------------------------------
N_PLANNED_ITEM_TESTS     <- 55     # 문항별 omnibus 보정 계열 크기 (전체 계획 검정 수)
N_PLANNED_ITEM_PAIR_TESTS <- 330   # 55 × 6
N_PLANNED_ITEM_GAP_TESTS  <- 1320  # 55 × 6 × 4

# 문항별 형식 쌍 LRT(df=3)를 어떤 문항에 실시할지
#   "significant" : 문항별 omnibus가 BH 보정 후 유의한 문항만 (계획서 기본)
#   "all"         : 55문항 모두
ITEM_PAIRWISE_SCOPE <- "significant"


# -----------------------------------------------------------------------------
# 0-9. 적합도
# -----------------------------------------------------------------------------
M2_IMPUTE <- 10          # 결측이 있을 때 C2 계산에 쓰는 대체 횟수 (mirt::M2의 impute)
AQ3_FLAG_1 <- 0.20       # 탐색적 표시
AQ3_FLAG_2 <- 0.30       # 보다 강한 국소의존 가능성


# -----------------------------------------------------------------------------
# 0-10. 재표집 (§12.2, §12.3, §4.3) — 계산량이 매우 크므로 기본값은 끔
# -----------------------------------------------------------------------------
RUN_PARAMETRIC_BOOTSTRAP    <- FALSE  # 주 omnibus(U1–U2, C1–C2)의 모수적 부트스트랩 LRT
B_PARAMETRIC                <- 200    # 예비 200, 최종 1000 이상 권장

RUN_NONPARAMETRIC_BOOTSTRAP <- FALSE  # 간격, 평균 간격, D, CBD의 부트스트랩 신뢰구간
B_NONPARAMETRIC             <- 1000

RUN_Q3_SIMULATION           <- FALSE  # 최대 AQ3의 경험적 95백분위수
R_Q3_SIMULATION             <- 200

BOOT_FAIL_CHECK <- 0.05  # 실패율이 이보다 크면 결과 점검 표시
BOOT_FAIL_STOP  <- 0.10  # 실패율이 이보다 크면 확증적 결론에 사용하지 않음 표시

N_CORES <- 1             # 병렬 처리 코어 수 (1이면 순차 실행)


# -----------------------------------------------------------------------------
# 0-11. 민감도 분석 및 예측 비교 (§10.3, §12.3) — 기본값은 끔
# -----------------------------------------------------------------------------
RUN_SENSITIVITY <- list(
  min_freq5      = FALSE,  # 최소 범주 빈도 5 이상 문항
  complete_case  = FALSE,  # 완전응답 사례
  numeric        = FALSE,  # 구적점·초기값·허용오차 변경 (EST_SENSITIVITY)
  nonnormal      = FALSE,  # 비정규 잠재분포 (Davidian curve)
  prior          = FALSE,  # 약한 사전분포 (주 분석 문항; 빈 범주 문항은 mirt가 허용하지 않음)
  bifactor       = FALSE   # 하위요인 bifactor NRM
)
DAVIDIAN_DEGREE <- 4                 # 비정규 잠재분포의 Davidian curve 차수
PRIOR_SD_SET    <- c(2, 4)           # 사전분포 표준편차 (사전분포 민감도 확인용 2개 이상)

RUN_PREDICTIVE_CV <- FALSE  # U와 C의 예측 로그우도 비교 (탐색적, δ 미확정)
CV_FOLDS   <- 5
CV_REPEATS <- 2
CV_BOOT_B  <- 1000
NONINFERIORITY_DELTA <- NA  # 비열등성 한계 δ (계획서에서 미확정 → NA면 탐색적 보고만)


# -----------------------------------------------------------------------------
# 0-12. 그래프 설정
# -----------------------------------------------------------------------------
# 목표: 한글(HWP) 문서에 "원래 크기"로 넣었을 때 글자가 12pt로 보이도록 한다.
#   → 그림을 실제 문서에 들어갈 크기(cm)로 저장하고, 글자 크기를 pt로 지정한다.
#   → A4, 한글 기본 여백(좌우 30mm)에서 본문 폭은 150mm이다.
#   한글에서 그림 크기를 바꾸면 글자 크기도 함께 바뀌므로, 넣은 뒤
#   [그림 속성 → 크기]의 너비가 FIG_WIDTH_CM과 같은지 확인한다.
FIG_WIDTH_CM   <- 15       # 본문 폭
FIG_HEIGHT_CM  <- 19       # 기본 3행 × 2열 배치의 높이
FIG_DPI        <- 600      # 해상도 (한글은 PNG의 dpi 정보로 원래 크기를 정함)
FIG_BASE_PT    <- 12       # 축 제목, 패널 제목, 범례 글자 크기
FIG_AXIS_PT    <- 11       # 눈금 숫자(조금 작게 하여 겹침 방지)
FIG_SAVE_PDF   <- TRUE     # PNG 외에 PDF도 저장

# 한글 글꼴 (위에서부터 설치된 첫 글꼴을 사용)
FIG_FONT_CANDIDATES <- c("Malgun Gothic", "맑은 고딕", "NanumGothic", "나눔고딕",
                         "AppleGothic", "Noto Sans CJK KR", "Noto Sans KR")


# -----------------------------------------------------------------------------
# 0-13. 빠른 점검 모드에서 덮어쓰는 설정
# -----------------------------------------------------------------------------
if (RUN_MODE == "quick") {
  EST_MAIN$quadpts         <- 31
  EST_MAIN$TOL             <- 1e-4
  EST_MAIN$n_random_starts <- 1
  EST_SENSITIVITY$quadpts  <- 41
  EST_SENSITIVITY$TOL      <- 1e-4
  EST_SENSITIVITY$n_random_starts <- 1
  N_RANDOM_STARTS_FOLLOWUP <- 0
  B_PARAMETRIC     <- 5
  B_NONPARAMETRIC  <- 5
  R_Q3_SIMULATION  <- 5
  CV_REPEATS <- 1
  CV_BOOT_B  <- 200
}
