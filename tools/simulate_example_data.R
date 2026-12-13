# =============================================================================
# tools/simulate_example_data.R
# 코드 점검용 "가짜" 자료 만들기
# -----------------------------------------------------------------------------
# - 실제 study1data.csv와 같은 열 구조(self_condition, self_BFI_1 ~ self_BFI_60)를
#   가진 모의자료를 만든다. 분석 코드가 끝까지 돌아가는지 확인하는 용도일 뿐이며,
#   이 자료로 얻은 결과는 어떤 의미도 없다.
# - 형식별 N(341, 329, 331, 334), 결측 비율(약 0.27%), 계획서 §3.2의 빈 범주
#   (BFI2, 7, 10, 43, 47의 해당 형식)를 흉내 낸다.
#
# 사용법 (프로젝트 폴더에서):
#   Rscript tools/simulate_example_data.R            → data/example_simulated.csv
#   이후 BFI_DATA_PATH=data/example_simulated.csv 로 run_all.R 실행
# =============================================================================

source(file.path("R", "00_settings.R"))
set.seed(SEED)

n_by_format <- EXPECTED_N_BY_FORMAT
formats     <- rep(names(n_by_format), times = n_by_format)
N           <- length(formats)

# 요인마다 사람별 잠재특성 theta ~ N(0, 1)
theta <- matrix(rnorm(N * length(DOMAINS)), N, length(DOMAINS),
                dimnames = list(NULL, DOMAINS))

# 형식별로 채점함수 간격이 조금씩 다르게 만들기 위한 평균 간격 (합 = 4)
format_gap_pattern <- list(
  L   = c(1.10, 0.80, 0.95, 1.15),
  E   = c(1.00, 0.95, 1.00, 1.05),
  ISF = c(1.05, 1.00, 0.95, 1.00),
  ISL = c(1.15, 0.70, 0.90, 1.25)
)

# 한 문항×형식의 NRM 응답 생성
#   P(X = k) ∝ exp(a * s_k * theta + c_k),  s = cumsum(간격), c_k - c_{k-1} = -a Δs_k b_k
simulate_item <- function(theta_vec, a, gaps, b) {
  s  <- c(0, cumsum(gaps))
  cc <- c(0, cumsum(-a * gaps * b))
  logits <- outer(theta_vec, a * s) + matrix(cc, length(theta_vec), 5, byrow = TRUE)
  probs  <- exp(logits - apply(logits, 1, max))
  probs  <- probs / rowSums(probs)
  apply(probs, 1, function(p) sample(1:5, 1, prob = p))
}

dat <- data.frame(self_condition = formats, stringsAsFactors = FALSE)
for (dom in DOMAINS) {
  items <- sort(unlist(FACET_ITEMS[[dom]]))
  for (it in items) {
    b_item <- sort(rnorm(4, mean = c(-2.2, -1.0, 0.1, 1.3) - 0.4, sd = 0.3))
    a_item <- rlnorm(1, log(1.3), 0.25)
    x <- integer(N)
    for (f in names(n_by_format)) {
      rows <- which(formats == f)
      gaps <- format_gap_pattern[[f]] * exp(rnorm(4, 0, 0.15))
      gaps <- 4 * gaps / sum(gaps)
      x[rows] <- simulate_item(theta[rows, dom], a_item * exp(rnorm(1, 0, 0.1)),
                               gaps, b_item)
    }
    dat[[paste0(ITEM_PREFIX, it)]] <- x
  }
}

# 계획서 §3.2의 빈 범주를 흉내 냄: 해당 형식에서 가장 낮은 범주(1)를 2로 바꿈
empty_cells <- list(`2` = c("E", "ISF"), `7` = c("ISF", "ISL"), `10` = "ISF",
                    `43` = c("L", "E", "ISL"), `47` = "ISL")
for (it in names(empty_cells)) {
  col  <- paste0(ITEM_PREFIX, it)
  rows <- dat$self_condition %in% empty_cells[[it]] & dat[[col]] == 1
  dat[[col]][rows] <- 2
}

# 결측 212칸을 무작위로 넣음
item_cols <- paste0(ITEM_PREFIX, 1:60)
cells <- sample(N * 60, EXPECTED_N_MISSING)
m <- as.matrix(dat[, item_cols])
m[cells] <- NA
dat[, item_cols] <- m

# 실제 자료처럼 열 순서를 문항 번호 순으로
dat <- dat[, c("self_condition", item_cols)]
dir.create("data", showWarnings = FALSE)
write.csv(dat, file.path("data", "example_simulated.csv"), row.names = FALSE)
cat("모의자료 저장: data/example_simulated.csv (", nrow(dat), "명)\n")
