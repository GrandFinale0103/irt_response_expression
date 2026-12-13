# =============================================================================
# 04_nrm_main_models.R
# STEP 3. NRM 적합: 다집단 U1/U2/C1/C2, 형식 쌍 모형, 단일집단 U/C/GPCM
#         (계획서 §5, §7, §8.1–8.2, §9, §10.1, §11)
# -----------------------------------------------------------------------------
# 목적 : 검정에 필요한 모든 "영역 수준" 모형을 적합하여 저장한다.
#        검정표는 저장된 모형으로부터 06_format_tests.R에서 만든다.
# 입력 : output/models/prep.rds
# 출력 : output/models/nrm_main_<영역>.rds  (영역마다 하나)
#          $multi    : U1, U2, C1, C2 (모형 객체 포함; U1·C1은 표준오차 포함)
#          $pairwise : 형식 쌍 모형 요약 (U2_pair, C1_pair)
#          $single   : 형식별 NRM-U, NRM-C, GPCM (모형 객체 포함)
#        output/tables/model_estimation_checks.csv - 모든 모형의 수렴·자유모수·시작값 재현
#
# 각 영역에서 적합하는 모형 수
#   다집단 4개 + 형식 쌍 12개(U 6, C 6) + 단일집단 12개(4형식 × U, C, GPCM) = 28개
#   (각 모형은 기본 시작값 + 교란 시작값으로 여러 번 적합된다)
# =============================================================================

log_section("STEP 3. NRM 적합 (다집단·형식 쌍·단일집단)")

prep <- readRDS(file.path(MODEL_DIR, "prep.rds"))

for (dom in DOMAINS) {
  items <- prep$analysis_items[[dom]]
  log_msg(DOMAIN_LABELS_KO[[dom]], " (J = ", length(items), ") 적합 시작")

  run_cached(paste0("nrm_main_", dom), {
    dd <- make_domain_data(prep$dat, items)
    log_msg("  모든 문항이 결측이라 제외된 응답자: ", dd$n_dropped, "명")

    # (1) 다집단 네 모형
    multi <- fit_multigroup_set(dd, dom, est = EST_MAIN, SE = TRUE)

    # (2) 형식 쌍 모형 (기준 U1, C1이 개선되면 multi도 갱신)
    pw <- fit_pairwise_set(dd, dom, base = multi, est = EST_MAIN)
    multi <- pw$base

    # (3) 단일집단 모형
    single <- fit_single_group_set(dd, dom, est = EST_MAIN)

    list(domain = dom, items = items, multi = multi, pairwise = pw$pairwise,
         single = single, n_dropped = dd$n_dropped)
  }, extra = list(dom, items))
}


# -----------------------------------------------------------------------------
# 추정 점검표: 수렴, 자유모수 수(계획서 공식과 비교), 시작값 재현 수
# -----------------------------------------------------------------------------
estimation_checks <- data.frame()
for (dom in DOMAINS) {
  res <- readRDS(file.path(MODEL_DIR, paste0("nrm_main_", dom, ".rds")))$value
  J <- length(res$items)
  rules <- c(U1 = "none", U2 = "U2", C1 = "C1", C2 = "C2")
  for (m in names(rules)) {
    estimation_checks <- rbind(estimation_checks,
                               cbind(domain = dom, check_fit(res$multi[[m]], expected_n_par(rules[[m]], J))))
  }
  for (f in FORMATS) {
    s <- res$single[[f]]
    estimation_checks <- rbind(estimation_checks,
      cbind(domain = dom, check_fit(s$U, 8 * J)),
      cbind(domain = dom, check_fit(s$C, 5 * J + 3)),
      cbind(domain = dom, check_fit(s$GPCM, 5 * J)))
  }
}
save_table(estimation_checks, "model_estimation_checks.csv")

n_bad <- sum(!estimation_checks$converged | estimation_checks$n_par_ok %in% FALSE)
log_msg("모형 점검: 전체 ", nrow(estimation_checks), "개 중 미수렴 또는 자유모수 불일치 ", n_bad, "개")
