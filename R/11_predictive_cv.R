# =============================================================================
# 11_predictive_cv.R
# 예측적 비교: NRM-U와 NRM-C의 검증 자료 로그우도 차이 (계획서 §10.3, 탐색적)
# -----------------------------------------------------------------------------
# 절차
#   1. 각 형식 안에서 응답자를 CV_FOLDS개 fold로 나눈다 (반복 CV_REPEATS회, U와 C가 같은 분할 공유).
#   2. 훈련 자료로 U와 C를 적합한다.
#   3. 검증 응답자의 θ를 점추정하지 않고, 훈련 모형의 N(0,1)에 대해 적분한
#      주변 예측 로그확률을 계산한다 (person_marginal_loglik).
#   4. D_pred = (ℓ_U,test − ℓ_C,test) / 검증 자료의 관측 응답 셀 수
#   5. 응답자 단위 짝지은 차이를 응답자 복원추출하여 단측 95% 신뢰상한을 구한다.
#      (같은 응답자가 여러 반복에 들어가는 의존성을 고려해 응답자 단위로 묶어 재표집)
# 해석
#   - 비열등성 한계 δ(NONINFERIORITY_DELTA)가 정해지지 않았으면(NA) 탐색적 예측 차이와
#     신뢰구간만 보고한다. δ가 있으면 신뢰상한 < δ 일 때만 비열등성을 주장한다.
#   - 한계: 훈련 재적합 변동성은 반복 CV로만 부분 반영된다.
# 입력 : prep.rds, nrm_main_<영역>.rds
# 출력 : predictive_cv.csv
# =============================================================================

log_section("예측적 비교 (U vs C, 탐색적)")

if (!RUN_PREDICTIVE_CV) {
  log_msg("예측 비교: 꺼짐 (RUN_PREDICTIVE_CV = FALSE)")
} else {
  prep  <- readRDS(file.path(MODEL_DIR, "prep.rds"))
  mains <- load_main_results()
  EST_CV <- EST_MAIN
  EST_CV$n_random_starts <- 0

  cv_rows <- data.frame()
  for (dom in DOMAINS) {
    m  <- mains[[dom]]
    dd <- make_domain_data(prep$dat, m$items)
    for (f in FORMATS) {
      resp_f <- dd$resp[dd$group == f, , drop = FALSE]
      n <- nrow(resp_f)

      person <- run_cached(paste0("cv_", dom, "_", f), {
        res <- data.frame()
        for (rep_i in seq_len(CV_REPEATS)) {
          set.seed(SEED + 300000 + rep_i)
          fold <- sample(rep(seq_len(CV_FOLDS), length.out = n))
          for (k in seq_len(CV_FOLDS)) {
            train <- resp_f[fold != k, , drop = FALSE]
            test  <- resp_f[fold == k, , drop = FALSE]
            if (has_empty_category(train, rep("all", nrow(train)))) {
              log_msg("  CV 실패(훈련 자료 빈 범주): ", dom, " ", f, " 반복", rep_i, " fold", k)
              next
            }
            fU <- fit_nrm(train, NULL, rule = "none", items = m$items, label = "cv_U",
                          est = EST_CV, start_model = m$single[[f]]$U$model)
            fC <- fit_nrm(train, NULL, rule = "C_single", items = m$items, label = "cv_C",
                          est = EST_CV, start_model = m$single[[f]]$C$model)
            if (is.null(fU$model) || is.null(fC$model)) next
            res <- rbind(res, data.frame(
              repeat_id = rep_i, fold = k, person = which(fold == k),
              ll_U = person_marginal_loglik(fU$model, test),
              ll_C = person_marginal_loglik(fC$model, test),
              n_cells = rowSums(!is.na(test))))
          }
        }
        res
      }, extra = list(dom, f, CV_FOLDS, CV_REPEATS))

      if (nrow(person) == 0) next
      # 응답자 단위로 반복을 합친다
      by_person <- aggregate(cbind(diff = ll_U - ll_C, n_cells) ~ person, data = person, FUN = sum)
      D_pred <- sum(by_person$diff) / sum(by_person$n_cells)

      set.seed(SEED + 400000)
      boot <- replicate(CV_BOOT_B, {
        idx <- sample.int(nrow(by_person), replace = TRUE)
        sum(by_person$diff[idx]) / sum(by_person$n_cells[idx])
      })
      upper <- quantile(boot, 0.95)
      cv_rows <- rbind(cv_rows, data.frame(
        domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], format = f,
        n_persons = nrow(by_person), D_pred = D_pred,
        ci90_low = quantile(boot, 0.05), upper_one_sided_95 = upper,
        delta = NONINFERIORITY_DELTA,
        noninferior = if (is.na(NONINFERIORITY_DELTA)) NA else upper < NONINFERIORITY_DELTA,
        note = if (is.na(NONINFERIORITY_DELTA)) "δ 미확정: 탐색적 보고" else ""))
    }
  }
  save_table(cv_rows, "predictive_cv.csv")
}
