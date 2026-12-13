# =============================================================================
# run_all.R
# BFI-2 응답형식에 따른 NRM 채점함수 간격 비교 — 전체 분석 실행
# -----------------------------------------------------------------------------
# 사용법
#   1) data/study1data.csv 를 넣는다 (Zhang et al., 2026 Study 1 OSF 자료).
#   2) R/00_settings.R 에서 경로·형식 코드(FORMAT_RECODE)·스위치를 확인한다.
#   3) R 콘솔에서 이 파일이 있는 폴더를 작업 폴더로 두고:
#        source("run_all.R")
#      또는 터미널에서:  Rscript run_all.R
#   이미 적합한 모형은 output/models/ 에 저장되어 다시 실행할 때 재사용된다.
#   자료나 추정 설정이 바뀌면 자동으로 새로 적합한다.
#
# 실행 순서 (각 스크립트 머리말에 목적·입력·출력이 적혀 있음)
#   01 전처리 → 02 CFA·bifactor → 03 모형 구성 검증 → 04 NRM 적합
#   → 05 문항별 검정 → 06 형식 차이 검정 → 07 채점함수·간격 추정
#   → 08 적합도·국소독립성·등간성 → 09 재표집 → 10 민감도 → 11 예측 비교
#   → 12 그림
# =============================================================================

# 필요한 패키지 확인
required <- c("mirt", "lavaan", "ggplot2", "ragg", "systemfonts", "readr")
missing_pkgs <- required[!sapply(required, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("다음 패키지를 먼저 설치하세요: ", paste(missing_pkgs, collapse = ", "),
       "\n  install.packages(c(", paste0('"', missing_pkgs, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(mirt)
  library(lavaan)
  library(ggplot2)
})

# 한국어 주석·라벨을 읽으려면 UTF-8 로캘이 필요하다.
#   (윈도우 R 4.2 이상과 macOS는 기본이 UTF-8이다. 리눅스 POSIX 로캘이면 바꿔 본다.)
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "ko_KR.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
  if (!isTRUE(l10n_info()[["UTF-8"]])) {
    stop("UTF-8 로캘을 설정할 수 없습니다. R 4.2 이상을 쓰거나 LANG=ko_KR.UTF-8 로 실행하세요.")
  }
}

source(file.path("R", "00_settings.R"))
source(file.path("R", "functions_utils.R"))
source(file.path("R", "functions_nrm.R"))
source(file.path("R", "functions_workflow.R"))
source(file.path("R", "functions_graph.R"))

make_output_dirs()
set.seed(SEED)

log_section(paste0("분석 시작 (RUN_MODE = ", RUN_MODE, ", 자료 = ", DATA_PATH, ")"))
if (RUN_MODE != "full") {
  log_msg("[주의] RUN_MODE가 'full'이 아닙니다. 코드 점검용 설정이므로 결과를 해석하지 마세요.")
}

steps <- c("01_preprocess.R", "02_dimensionality.R", "03_nrm_verification.R",
           "04_nrm_main_models.R", "05_item_level_tests.R", "06_format_tests.R",
           "07_scoring_estimates.R", "08_model_fit.R", "09_bootstrap.R",
           "10_sensitivity.R", "11_predictive_cv.R", "12_figures.R")

for (step in steps) {
  t0 <- Sys.time()
  source(file.path("R", step), echo = FALSE, encoding = "UTF-8")
  log_msg(sprintf("완료: %s (%.1f분)", step, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# 재현성 기록: 패키지 버전
writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
log_section("분석 종료")
