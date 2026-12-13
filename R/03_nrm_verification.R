# =============================================================================
# 03_nrm_verification.R
# STEP 3-0. 한 영역에서 모형 구성을 먼저 검증 (계획서 §15.1)
# -----------------------------------------------------------------------------
# 목적 : 다섯 영역으로 확대하기 전에, 한 영역(기본: 외향성)에서
#        U1, U2, C1, C2와 한 문항의 U2(i)를 적합하여 다음을 확인한다.
#          ① 자유모수 수가 계획서 공식(32J, 23J, 20J+12, 20J+3)과 같은가
#          ② 문항별 검정의 자유도가 9인가
#          ③ 제약으로 묶인 모수의 추정값이 실제로 같은가
#          ④ 채점함수(ak1~ak3) 이외의 모수가 묶이지 않았는가 (make_constraint에서 확인)
#          ⑤ 로그우도 순서가 내포 관계와 맞는가 (U1 ≥ U2 ≥ C2, U1 ≥ C1 ≥ C2)
#          ⑥ 네 형식의 잠재분포 평균 0, 분산 1이 고정되어 있는가
#          ⑦ 수렴 여부
#        검증에 실패하면 분석을 멈춘다.
# 입력 : output/models/prep.rds
# 출력 : output/tables/verification_checks.csv
# 주의 : 속도를 위해 교란 시작값 없이(기본 시작값 1개) 적합한다.
#        여기서 적합한 모형은 이후 분석에 쓰지 않는다.
# =============================================================================

log_section("STEP 3-0. 모형 구성 검증 (한 영역)")

prep <- readRDS(file.path(MODEL_DIR, "prep.rds"))
VERIFY_DOMAIN <- "E"

verification <- run_cached("verification", {
  items <- prep$analysis_items[[VERIFY_DOMAIN]]
  J  <- length(items)
  dd <- make_domain_data(prep$dat, items)
  est_check <- EST_MAIN
  est_check$n_random_starts <- 0

  fits <- fit_multigroup_set(dd, paste0("verify_", VERIFY_DOMAIN), est = est_check, SE = FALSE)
  first_item <- items[1]
  fits$U2i <- fit_nrm(dd$resp, dd$group, rule = "U2_item", items = items, focal_item = first_item,
                      label = paste0("verify_U2item_", first_item), est = est_check,
                      start_model = fits$U1$model, n_random_starts = 0)

  # ① ③ ⑦ 자유모수 수·제약값 일치·수렴
  checks <- rbind(
    check_fit(fits$U1, expected_n_par("none", J)),
    check_fit(fits$U2, expected_n_par("U2", J)),
    check_fit(fits$C1, expected_n_par("C1", J)),
    check_fit(fits$C2, expected_n_par("C2", J)),
    check_fit(fits$U2i, expected_n_par("none", J) - 9)
  )

  # ② 문항별 검정 자유도
  lrt_item <- lrt_compare(fits$U2i, fits$U1, df_expected = 9)

  # ⑤ 로그우도 순서
  ll <- sapply(fits, function(x) x$logLik)
  order_ok <- ll["U1"] >= ll["U2"] - LL_TOLERANCE && ll["U2"] >= ll["C2"] - LL_TOLERANCE &&
              ll["U1"] >= ll["C1"] - LL_TOLERANCE && ll["C1"] >= ll["C2"] - LL_TOLERANCE &&
              ll["U1"] >= ll["U2i"] - LL_TOLERANCE

  # ⑥ 잠재분포 고정: 모수표의 GROUP 행 (MEAN_1 = 0, COV_11 = 1, 추정하지 않음)
  vals <- mirt::mod2values(fits$U1$model)
  grp_rows <- vals[vals$item == "GROUP", ]
  latent_ok <- all(!grp_rows$est) &&
               all(grp_rows$value[grp_rows$name == "MEAN_1"] == 0) &&
               all(grp_rows$value[grp_rows$name == "COV_11"] == 1)

  list(checks = checks, lrt_item = lrt_item, ll = ll,
       order_ok = unname(order_ok), latent_ok = latent_ok, J = J)
}, extra = prep$analysis_items)

checks <- verification$checks
checks$item_test_df   <- c(rep(NA, 4), verification$lrt_item$df)
checks$ll_order_ok    <- verification$order_ok
checks$latent_fixed_ok <- verification$latent_ok
save_table(checks, "verification_checks.csv")

log_msg("검증 영역: ", DOMAIN_LABELS_KO[[VERIFY_DOMAIN]], " (J = ", verification$J, ")")
for (r in seq_len(nrow(checks))) {
  log_msg(sprintf("  %-22s 자유모수 %s (예상 %s), 제약값 일치 %s, 수렴 %s",
                  checks$label[r], checks$n_par[r], checks$expected_n_par[r],
                  checks$constraint_equal[r], checks$converged[r]))
}
log_msg("  문항별 검정 df = ", verification$lrt_item$df, " (예상 9)")
log_msg("  로그우도 순서 정상: ", verification$order_ok,
        ", 잠재분포 N(0,1) 고정: ", verification$latent_ok)

structural_ok <- all(checks$n_par_ok, na.rm = TRUE) &&
                 all(checks$constraint_equal, na.rm = TRUE) &&
                 identical(as.numeric(verification$lrt_item$df), 9) &&
                 verification$latent_ok
if (!structural_ok) {
  stop("모형 구성 검증 실패: verification_checks.csv를 확인하세요. 분석을 멈춥니다.")
}
if (!verification$order_ok) {
  log_msg("  [주의] 로그우도 순서가 내포 관계와 맞지 않습니다. 본 분석에서는 여러 시작값과",
          " 내포 복구 절차가 적용됩니다.")
}
if (!all(checks$converged)) {
  log_msg("  [주의] 검증 모형 중 미수렴이 있습니다. NCYCLES 또는 시작값 설정을 확인하세요.")
}
log_msg("모형 구성 검증 통과 → 다섯 영역으로 확대")
