# =============================================================================
# 08_model_fit.R
# STEP 5. 채점함수 제약에 따른 적합도 비교 + 국소독립성 + 등간성 (계획서 §10, §4.3, §11)
# -----------------------------------------------------------------------------
# [단일 형식 내포모형 비교]  (§10.1)
#   NRM-U vs NRM-C : H0 형식 안의 모든 문항의 채점함수가 같다   df = 3(J − 1)
#   20개(5요인 × 4형식) → Holm
# [다집단 U1 vs C1]  df = 12(J − 1), 5개 → Holm(별도 보고)
#   제약이 집단 안에만 있으므로 다집단 LL·LR = 단일집단 결과의 합인지 수치 확인
# [정보준거] AIC, BIC, SABIC (낮을수록 선호)
# [제한정보 적합도] C2 (Cai & Monro, 2014): mirt::M2(type = "C2")
#   자유도가 부족하면 계산되지 않으므로 NA로 기록한다.
#   결측이 있으면 M2_IMPUTE회 대체(plausible value)를 사용한다.
# [국소독립성] Yen의 Q3, 평균 보정 AQ3 = Q3 − 평균 Q3  (단일집단 NRM-U 기준)
#   AQ3 > .20 탐색적 표시, > .30 강한 국소의존 가능성 (보편 절단점 아님)
# [범주별 관측–기대 빈도] 주변 기대빈도 = n_i × ∫ P(X = k | θ) φ(θ) dθ
# [등간성 (§11)] NRM-U vs GPCM (df = 3J), NRM-C vs GPCM (df = 3), 각각 20개 Holm(보조)
#   각 형식의 GPCM 기각 여부만 비교하여 형식 차이를 주장하지 않는다 (형식 차이는 D 대비로 판단).
#
# 입력 : prep.rds, nrm_main_<영역>.rds, cfa_summary.rds
# 출력 : table03_single_group_fit.csv, multigroup_U1_C1.csv, equidistance_tests.csv,
#        local_dependence_summary.csv, local_dependence_pairs.csv, category_fit.csv,
#        table02_dimensionality.csv, model_fit.csv
# =============================================================================

log_section("STEP 5. 적합도 비교, 국소독립성, 등간성")

prep  <- readRDS(file.path(MODEL_DIR, "prep.rds"))
mains <- load_main_results()


# -----------------------------------------------------------------------------
# 8-1. C2 계산 (실패하면 NA)
# -----------------------------------------------------------------------------
compute_C2 <- function(model, has_missing) {
  empty <- data.frame(C2 = NA, C2_df = NA, C2_p = NA, RMSEA = NA, RMSEA_lo = NA,
                      RMSEA_hi = NA, SRMSR = NA, C2_note = "")
  res <- tryCatch({
    if (has_missing) {
      mirt::M2(model, type = "C2", impute = M2_IMPUTE, verbose = FALSE)
    } else {
      mirt::M2(model, type = "C2", verbose = FALSE)
    }
  }, error = function(e) conditionMessage(e))
  if (is.character(res)) { empty$C2_note <- res; return(empty) }
  get <- function(nm) if (nm %in% names(res)) res[[nm]][1] else NA
  # mirt는 type = "C2"여도 통계량 열 이름을 "M2"로 줄 때가 있다
  stat <- if ("C2" %in% names(res)) get("C2") else get("M2")
  data.frame(C2 = stat, C2_df = get("df"), C2_p = get("p"),
             RMSEA = get("RMSEA"), RMSEA_lo = get("RMSEA_5"), RMSEA_hi = get("RMSEA_95"),
             SRMSR = get("SRMSR"), C2_note = if (has_missing) paste0("결측 대체 ", M2_IMPUTE, "회") else "")
}


# -----------------------------------------------------------------------------
# 8-2. 표 3. 단일집단 U/C 적합도와 LRT
# -----------------------------------------------------------------------------
fit_rows <- data.frame()
uc_tests <- data.frame()
eq_tests <- data.frame()

for (dom in DOMAINS) {
  m <- mains[[dom]]
  J <- length(m$items)
  dd <- make_domain_data(prep$dat, m$items)
  for (f in FORMATS) {
    s <- m$single[[f]]
    has_missing <- any(is.na(dd$resp[dd$group == f, ]))
    for (mt in c("U", "C", "GPCM")) {
      ft <- s[[mt]]
      c2 <- if (!is.null(ft$model) && mt != "GPCM") compute_C2(ft$model, has_missing) else
        data.frame(C2 = NA, C2_df = NA, C2_p = NA, RMSEA = NA, RMSEA_lo = NA, RMSEA_hi = NA,
                   SRMSR = NA, C2_note = if (mt == "GPCM") "보조 모형: 계산하지 않음" else "적합 실패")
      fit_rows <- rbind(fit_rows, cbind(
        data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], format = f, J = J,
                   model = mt, N = ft$N, logLik = ft$logLik, n_par = ft$n_par,
                   AIC = ft$ic[["AIC"]], BIC = ft$ic[["BIC"]], SABIC = ft$ic[["SABIC"]],
                   converged = ft$converged, n_at_best = ft$n_at_best, n_starts = ft$n_starts),
        c2))
    }
    # U vs C
    lr <- lrt_compare(s$C, s$U, df_expected = 3 * (J - 1))
    uc_tests <- rbind(uc_tests, data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
                                           format = f, J = J, LR = lr$LR, df = lr$df, p = lr$p,
                                           status = lr$status,
                                           dAIC_C_minus_U  = s$C$ic[["AIC"]]   - s$U$ic[["AIC"]],
                                           dBIC_C_minus_U  = s$C$ic[["BIC"]]   - s$U$ic[["BIC"]],
                                           dSABIC_C_minus_U = s$C$ic[["SABIC"]] - s$U$ic[["SABIC"]]))
    # 등간성: U vs GPCM, C vs GPCM
    lu <- lrt_compare(s$GPCM, s$U, df_expected = 3 * J)
    lc <- lrt_compare(s$GPCM, s$C, df_expected = 3)
    eq_tests <- rbind(eq_tests,
      data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], format = f,
                 comparison = "NRM-U vs GPCM", LR = lu$LR, df = lu$df, p = lu$p, status = lu$status),
      data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], format = f,
                 comparison = "NRM-C vs GPCM", LR = lc$LR, df = lc$df, p = lc$p, status = lc$status))
  }
}
uc_tests$p_holm <- adjust_p(uc_tests$p, "holm", n_planned = length(DOMAINS) * length(FORMATS))
# BIC가 C를 선호하는지 (ΔBIC < 0)
uc_tests$BIC_prefers_C <- uc_tests$dBIC_C_minus_U < 0
eq_tests$p_holm <- NA
for (cmp in unique(eq_tests$comparison)) {
  r <- eq_tests$comparison == cmp
  eq_tests$p_holm[r] <- adjust_p(eq_tests$p[r], "holm", n_planned = length(DOMAINS) * length(FORMATS))
}

table03 <- merge(fit_rows, uc_tests[, c("domain", "format", "LR", "df", "p", "p_holm", "status")],
                 by = c("domain", "format"), all.x = TRUE, sort = FALSE)
# LR, df, p는 U–C 비교 결과이므로 U 행과 C 행에 같은 값이 들어간다 (GPCM 행은 지움)
table03[table03$model == "GPCM", c("LR", "df", "p", "p_holm", "status")] <- NA
save_table(table03, "table03_single_group_fit.csv")
save_table(uc_tests, "single_group_U_vs_C.csv")
save_table(eq_tests, "equidistance_tests.csv")
save_table(fit_rows, "model_fit.csv")


# -----------------------------------------------------------------------------
# 8-3. 다집단 U1–C1과 단일집단 합의 일치 확인
# -----------------------------------------------------------------------------
mg <- data.frame()
for (dom in DOMAINS) {
  m <- mains[[dom]]
  J <- length(m$items)
  lr <- lrt_compare(m$multi$C1, m$multi$U1, df_expected = 12 * (J - 1))
  sum_U <- sum(sapply(FORMATS, function(f) m$single[[f]]$U$logLik))
  sum_C <- sum(sapply(FORMATS, function(f) m$single[[f]]$C$logLik))
  mg <- rbind(mg, data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], J = J,
                             LR = lr$LR, df = lr$df, p = lr$p, status = lr$status,
                             LL_U1 = m$multi$U1$logLik, sum_LL_single_U = sum_U,
                             LL_C1 = m$multi$C1$logLik, sum_LL_single_C = sum_C,
                             diff_U = m$multi$U1$logLik - sum_U,
                             diff_C = m$multi$C1$logLik - sum_C,
                             LR_sum_single = 2 * (sum_U - sum_C)))
}
mg$p_holm <- adjust_p(mg$p, "holm", n_planned = length(DOMAINS))
mg$sum_check_ok <- abs(mg$diff_U) < 0.1 & abs(mg$diff_C) < 0.1
save_table(mg, "multigroup_U1_C1.csv")
if (!all(mg$sum_check_ok, na.rm = TRUE)) {
  log_msg("  [확인 필요] 다집단 LL과 단일집단 LL 합이 0.1 이상 다른 영역이 있습니다 ",
          "(서로 다른 국소해 가능성). multigroup_U1_C1.csv 확인")
}


# -----------------------------------------------------------------------------
# 8-4. 국소독립성: Q3, AQ3 (단일집단 NRM-U)
# -----------------------------------------------------------------------------
ld_summary <- data.frame()
ld_pairs   <- data.frame()
for (dom in DOMAINS) {
  items <- mains[[dom]]$items
  facet_of <- setNames(prep$item_info$facet, prep$item_info$item)
  for (f in FORMATS) {
    U <- mains[[dom]]$single[[f]]$U
    if (is.null(U$model)) next
    q3 <- tryCatch(mirt::residuals(U$model, type = "Q3", verbose = FALSE),
                   error = function(e) NULL)
    if (is.null(q3)) next
    off <- q3[upper.tri(q3)]
    aq3_mat <- q3 - mean(off)
    for (a in 1:(length(items) - 1)) {
      for (b in (a + 1):length(items)) {
        ld_pairs <- rbind(ld_pairs, data.frame(
          domain = dom, format = f, item_a = items[a], item_b = items[b],
          Q3 = q3[a, b], AQ3 = aq3_mat[a, b],
          same_facet = facet_of[[as.character(items[a])]] == facet_of[[as.character(items[b])]],
          both_reverse_keyed = all(c(items[a], items[b]) %in% REVERSE_KEYED_ITEMS)))
      }
    }
    aq3 <- aq3_mat[upper.tri(aq3_mat)]
    ld_summary <- rbind(ld_summary, data.frame(
      domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], format = f,
      mean_Q3 = mean(off), max_AQ3 = max(aq3),
      n_pairs_AQ3_gt_20 = sum(aq3 > AQ3_FLAG_1), n_pairs_AQ3_gt_30 = sum(aq3 > AQ3_FLAG_2),
      AQ3_crit_95 = NA))   # 08_bootstrap.R의 시뮬레이션으로 채움
  }
}
ld_pairs$flag <- ifelse(ld_pairs$AQ3 > AQ3_FLAG_2, "> .30",
                 ifelse(ld_pairs$AQ3 > AQ3_FLAG_1, "> .20", ""))
save_table(ld_summary, "local_dependence_summary.csv")
save_table(ld_pairs, "local_dependence_pairs.csv")


# -----------------------------------------------------------------------------
# 8-5. 범주별 관측–기대 빈도 (U1, 희소 범주 기능 점검)
# -----------------------------------------------------------------------------
theta_grid <- matrix(seq(-6, 6, length.out = 121))
w_grid <- dnorm(theta_grid[, 1]); w_grid <- w_grid / sum(w_grid)
cat_fit <- data.frame()
for (dom in DOMAINS) {
  items <- mains[[dom]]$items
  dd <- make_domain_data(prep$dat, items)
  U1 <- mains[[dom]]$multi$U1$model
  if (is.null(U1)) next
  for (f in FORMATS) {
    sg <- mirt::extract.group(U1, f)
    for (j in seq_along(items)) {
      P <- mirt::probtrace(mirt::extract.item(sg, j), theta_grid)
      marginal_p <- as.vector(t(P) %*% w_grid)
      x <- dd$resp[dd$group == f, j]
      n_obs <- sum(!is.na(x))
      observed <- as.integer(table(factor(x, levels = 1:N_CATEGORIES)))
      cat_fit <- rbind(cat_fit, data.frame(
        domain = dom, format = f, item = items[j], category = 1:N_CATEGORIES,
        observed = observed, expected = n_obs * marginal_p,
        std_resid = (observed - n_obs * marginal_p) / sqrt(n_obs * marginal_p)))
    }
  }
}
save_table(cat_fit, "category_fit.csv")


# -----------------------------------------------------------------------------
# 8-6. 표 2. 일차원성 종합 (CFA + bifactor 지표 + AQ3)
# -----------------------------------------------------------------------------
cfa <- readRDS(file.path(MODEL_DIR, "cfa_summary.rds"))
cfa_main <- cfa$fit[cfa$fit$item_set == "main" & cfa$fit$estimator == "WLSMV",
                    c("domain", "format", "model", "converged", "admissible", "CFI", "TLI",
                      "RMSEA", "RMSEA_lo", "RMSEA_hi", "SRMR")]
cfa_wide <- reshape(cfa_main, idvar = c("domain", "format"), timevar = "model", direction = "wide")
bif_main <- cfa$bifactor[cfa$bifactor$item_set == "main",
                         c("domain", "format", "ECV", "omegaH", "omegaT", "PUC", "interpretable", "index_scale")]
table02 <- merge(cfa_wide, bif_main, by = c("domain", "format"), all.x = TRUE)
table02 <- merge(table02, ld_summary[, c("domain", "format", "max_AQ3", "n_pairs_AQ3_gt_20",
                                         "n_pairs_AQ3_gt_30")],
                 by = c("domain", "format"), all.x = TRUE)
table02$domain_ko <- DOMAIN_LABELS_KO[table02$domain]
# 참고 기준 충족 표시 (판정 규칙이 아니라 해석을 돕는 표시)
table02$ref_unidim <- with(table02,
  ifelse(is.na(ECV), "bifactor 지표 없음",
  ifelse(!interpretable, "부적절해: 지표 해석 보류",
  ifelse(ECV >= .70 & omegaH >= .80, "보수적 목표 충족",
  ifelse(ECV > .60 & omegaH > .70, "완화된 참고 기준 충족", "참고 기준 미충족")))))
table02 <- table02[order(match(table02$domain, DOMAINS), match(table02$format, FORMATS)), ]
save_table(table02, "table02_dimensionality.csv")
