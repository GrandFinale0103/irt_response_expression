# =============================================================================
# 07_scoring_estimates.R
# 채점함수, 인접 간격, 비등간성 D, 범주 간 변별도 CBD (계획서 §6)
# -----------------------------------------------------------------------------
# 지표
#   채점함수 s_igk     : s0 = 0, s4 = 4 고정, s1~s3 자유
#   인접 간격 Δs_igk    : s_k − s_(k−1), k = 1..4  (네 간격의 합 = 4, 평균 = 1)
#   비등간성 D_ig       : sqrt( (1/4) Σ_k (Δs_igk − 1)² )   0 = 등간격
#   CBD_igk            : a_ig × Δs_igk  (인접범주 로그승산의 θ 기울기)
#   a > 0 에서 음의 간격 = 채점함수 전치
# 표준오차
#   s, Δs : 선형이므로 공분산행렬에서 정확히 계산
#   CBD   : 델타법 (a와 s에 대한 1차 근사)
#   D     : 0 근처에서 델타법이 부정확하므로 점추정만; CI는 08_bootstrap.R의 부트스트랩
# 주의
#   - 평균 간격으로 계산한 D와 문항별 D의 평균은 다른 추정량이다 (둘 다 보고).
#   - 간격이 작다는 것만으로 범주가 불필요하다거나 응답자가 구분하지 못한다고 결론짓지 않는다.
#
# 입력 : nrm_main_<영역>.rds
# 출력 : scoring_estimates.csv           (표 6: U1 문항별 + C1 공통)
#        nonequidistance_summary.csv     (형식별 D 요약)
#        output/models/scoring_estimates.rds
# =============================================================================

log_section("채점함수·간격·D·CBD 추정")

mains <- load_main_results()

# delta_se(): 비선형 추정량의 델타법 표준오차 (gradient를 모수번호 공간의 계수로 받음)
delta_se <- function(vc, L_grad) {
  w <- wald_linear(vc, L_grad)   # 선형화된 결합의 분산만 사용한다
  w$se
}

# nonequidistance(): 간격 벡터 4개로 D 계산
nonequidistance <- function(gaps) sqrt(mean((gaps - 1)^2))

# scoring_rows_for_model(): 한 모형(U1 또는 C1)의 문항×형식별 추정표
scoring_rows_for_model <- function(model, model_type) {
  vc <- vcov_by_parnum(model)
  pt <- extract_nrm_params(model)
  z  <- qnorm(1 - ALPHA / 2)
  out <- data.frame()
  for (r in seq_len(nrow(pt))) {
    p <- pt[r, ]
    s <- c(p$s0, p$s1, p$s2, p$s3, p$s4)
    gaps <- diff(s)
    G <- gap_coefficients(p$pn_s1, p$pn_s2, p$pn_s3)

    # s1~s3의 SE (단위행렬 대비)
    L_s <- diag(3); colnames(L_s) <- as.character(c(p$pn_s1, p$pn_s2, p$pn_s3))
    se_s   <- if (is.null(vc)) rep(NA, 3) else wald_linear(vc, L_s)$se
    se_gap <- if (is.null(vc)) rep(NA, 4) else wald_linear(vc, G$L, const = G$const)$se

    # CBD = a × Δs 의 델타법: ∂/∂a = Δs_k,  ∂/∂s = a × (간격 계수)
    cbd <- p$a * gaps
    se_cbd <- rep(NA, 4)
    if (!is.null(vc)) {
      L_cbd <- cbind(matrix(gaps, ncol = 1, dimnames = list(NULL, as.character(p$pn_a))),
                     p$a * G$L)
      se_cbd <- delta_se(vc, L_cbd)
    }

    row <- data.frame(model_type = model_type, format = p$group, item = p$item, a = p$a,
                      s0 = s[1], s1 = s[2], s2 = s[3], s3 = s[4], s4 = s[5],
                      se_s1 = se_s[1], se_s2 = se_s[2], se_s3 = se_s[3])
    for (k in 1:4) {
      row[[paste0("gap", k)]]         <- gaps[k]
      row[[paste0("gap", k, "_se")]]  <- se_gap[k]
      row[[paste0("gap", k, "_lo")]]  <- gaps[k] - z * se_gap[k]
      row[[paste0("gap", k, "_hi")]]  <- gaps[k] + z * se_gap[k]
    }
    for (k in 1:4) {
      row[[paste0("CBD", k)]]        <- cbd[k]
      row[[paste0("CBD", k, "_se")]] <- se_cbd[k]
    }
    row$D <- nonequidistance(gaps)
    # 점검 표시 (자동 제거 기준이 아님, §12.1)
    row$flag_extreme_s   <- any(abs(s) > EXTREME_SCORING_ABS)
    row$flag_a_near_zero <- abs(p$a) < NEAR_ZERO_A
    row$flag_a_negative  <- p$a <= 0
    row$flag_reversal    <- p$a > 0 && any(gaps < 0)   # 채점함수 전치
    out <- rbind(out, row)
  }
  out
}

scoring <- data.frame()
for (dom in DOMAINS) {
  for (mt in c("U1", "C1")) {
    fit <- mains[[dom]]$multi[[mt]]
    if (is.null(fit$model)) next
    label <- if (mt == "U1") "비제약(U1) 문항별" else "제약(C1) 공통"
    rows <- scoring_rows_for_model(fit$model, label)
    scoring <- rbind(scoring, cbind(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], rows))
  }
}
save_table(scoring, "scoring_estimates.csv")
saveRDS(scoring, file.path(MODEL_DIR, "scoring_estimates.rds"))

flags <- scoring[scoring$model_type == "비제약(U1) 문항별", ]
log_msg("U1 점검 표시: |s| > ", EXTREME_SCORING_ABS, " ", sum(flags$flag_extreme_s),
        "건, a 0 근접 ", sum(flags$flag_a_near_zero), "건, 채점함수 전치 ", sum(flags$flag_reversal), "건")


# -----------------------------------------------------------------------------
# 형식별 비등간성 요약
# -----------------------------------------------------------------------------
#   D_mean_items : U1 문항별 D의 평균
#   D_of_mean    : U1 문항 평균 간격으로 계산한 D (다른 추정량)
#   D_common     : C1 공통 채점함수의 D
D_summary <- data.frame()
for (dom in DOMAINS) {
  for (f in FORMATS) {
    u <- scoring[scoring$domain == dom & scoring$format == f & scoring$model_type == "비제약(U1) 문항별", ]
    c <- scoring[scoring$domain == dom & scoring$format == f & scoring$model_type == "제약(C1) 공통", ]
    mean_gaps <- colMeans(u[, paste0("gap", 1:4)])
    D_summary <- rbind(D_summary, data.frame(
      domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], format = f, J = nrow(u),
      D_mean_items = mean(u$D), D_sd_items = sd(u$D),
      D_of_mean = nonequidistance(mean_gaps),
      D_common = if (nrow(c) > 0) c$D[1] else NA))
  }
}
save_table(D_summary, "nonequidistance_summary.csv")
