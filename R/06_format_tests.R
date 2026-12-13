# =============================================================================
# 06_format_tests.R
# STEP 4. 응답형식 차이 검정: 영역 수준 (계획서 §8.1, §8.2, §8.4, §9, §8.3.4)
# -----------------------------------------------------------------------------
# [비제약 NRM 계열]
#   U1–U2 omnibus     : H0 모든 문항에서 네 형식의 채점함수가 동일     df = 9J
#   U 형식 쌍         : U1 vs U2_pair (두 형식만 모든 문항 동일)        df = 3J
#   평균 간격 배열     : μ_gk = J⁻¹ Σ_i Δs_igk (문항 동일 가중)
#                       4집단 평균 벡터 동일성 공동 Wald                df = 9
#                       (독립 간격 3개 × 형식 3개 대비)
#   평균 간격 쌍별 차이 : μ_g1k − μ_g2k, 95% CI, Wald df = 1 (Holm, 계열 120)
# [채점함수 제약 NRM 계열]
#   C1–C2 omnibus     : H0 네 형식의 공통 채점함수가 동일               df = 9
#   C 형식 쌍         : C1 vs C1_pair                                   df = 3
#   공통 간격 쌍별 차이 : Δs_g1k − Δs_g2k, 95% CI, Wald df = 1 (Holm, 계열 120)
#   ※ 공통 채점함수는 형식마다 하나이므로 문항 수만큼 복제하여 독립 관측치로 보지 않는다.
#
# 입력 : nrm_main_<영역>.rds
# 출력 : table04_format_omnibus.csv      (표 4)
#        table05_format_pairwise.csv     (표 5)
#        table07_gap_contrasts.csv       (표 7)
#        mean_gap_omnibus_U1.csv         (평균 간격 배열 공동 Wald)
#        common_scoring_summary.csv      (제약 NRM의 영역 단위 집계, §8.3.4)
# =============================================================================

log_section("STEP 4. 응답형식 차이 검정 (영역 수준)")

mains <- load_main_results()


# -----------------------------------------------------------------------------
# 6-1. 표 4. 다집단 omnibus (U1–U2, C1–C2)
# -----------------------------------------------------------------------------
omnibus <- domain_omnibus(mains)
omnibus$U_p_boot <- NA   # 08_bootstrap.R에서 모수적 부트스트랩을 실시하면 채워진다
omnibus$C_p_boot <- NA
save_table(omnibus, "table04_format_omnibus.csv")


# -----------------------------------------------------------------------------
# 6-2. 표 5. 형식 쌍별 LRT (U 계열 30개, C 계열 30개 각각 Holm)
# -----------------------------------------------------------------------------
pairwise <- data.frame()
for (dom in DOMAINS) {
  m <- mains[[dom]]
  J <- length(m$items)
  for (pn in names(m$pairwise)) {
    pw <- m$pairwise[[pn]]
    u <- lrt_compare(pw$U2_pair, m$multi$U1, df_expected = 3 * J)
    c <- lrt_compare(pw$C1_pair, m$multi$C1, df_expected = 3)
    planned <- setequal(pw$pair, PLANNED_CONTRAST)
    pairwise <- rbind(pairwise,
      data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], model_type = "비제약(U1)",
                 pair = pn, planned_contrast = planned, LR = u$LR, df = u$df, p = u$p,
                 status = u$status, stringsAsFactors = FALSE),
      data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], model_type = "제약(C1)",
                 pair = pn, planned_contrast = planned, LR = c$LR, df = c$df, p = c$p,
                 status = c$status, stringsAsFactors = FALSE))
  }
}
pairwise$p_holm <- NA
for (mt in unique(pairwise$model_type)) {
  r <- pairwise$model_type == mt
  pairwise$p_holm[r] <- adjust_p(pairwise$p[r], "holm", n_planned = 6 * length(DOMAINS))
}
save_table(pairwise, "table05_format_pairwise.csv")


# -----------------------------------------------------------------------------
# 6-3. 간격 추정과 대비에 쓰는 도우미
# -----------------------------------------------------------------------------
# gap_L_for_group(): 한 형식의 "문항 평균 간격" (U1) 또는 "공통 간격" (C1)을
#   모수번호의 선형결합(4행)으로 만든다.
#   - U1: 각 문항의 간격 계수행렬을 1/J 가중으로 더함
#   - C1: 모든 문항의 ak가 같은 열로 묶여 있으므로 첫 문항의 계수만 쓰면 된다
gap_L_for_group <- function(par_tab, g, average_items = TRUE) {
  p <- par_tab[par_tab$group == g, ]
  if (!average_items) p <- p[1, ]
  L_list <- lapply(seq_len(nrow(p)), function(r) gap_coefficients(p$pn_s1[r], p$pn_s2[r], p$pn_s3[r])$L)
  list(L = combine_L(L_list, weights = rep(1 / nrow(p), nrow(p))),
       const = c(0, 0, 0, 4))
}

# group_gap_estimates(): 형식별 (평균 또는 공통) 간격 추정값과 95% CI
group_gap_estimates <- function(model, average_items) {
  vc <- vcov_by_parnum(model)
  pt <- extract_nrm_params(model)
  out <- data.frame()
  for (g in FORMATS) {
    G <- gap_L_for_group(pt, g, average_items)
    w <- if (is.null(vc)) data.frame(estimate = NA, se = NA, ci_low = NA, ci_high = NA) else
      wald_linear(vc, G$L, const = G$const)
    out <- rbind(out, data.frame(format = g, gap = names(GAP_LABELS_KO),
                                 w[, c("estimate", "se", "ci_low", "ci_high")]))
  }
  out
}

# group_gap_contrasts(): 형식 쌍 × 간격별 차이와 Wald 검정 (df = 1)
group_gap_contrasts <- function(model, average_items) {
  vc <- vcov_by_parnum(model)
  pt <- extract_nrm_params(model)
  out <- data.frame()
  for (pair in FORMAT_PAIRS) {
    G1 <- gap_L_for_group(pt, pair[1], average_items)
    G2 <- gap_L_for_group(pt, pair[2], average_items)
    L  <- combine_L(list(G1$L, G2$L), weights = c(1, -1))
    w <- if (is.null(vc)) data.frame(estimate = NA, se = NA, z = NA, p = NA, ci_low = NA, ci_high = NA) else
      wald_linear(vc, L, const = G1$const - G2$const)
    out <- rbind(out, data.frame(pair = pair_name(pair), planned_contrast = setequal(pair, PLANNED_CONTRAST),
                                 gap = names(GAP_LABELS_KO), gap_label = unname(GAP_LABELS_KO),
                                 w[, c("estimate", "se", "ci_low", "ci_high", "z", "p")]))
  }
  out
}


# -----------------------------------------------------------------------------
# 6-4. 평균 간격 배열의 공동 Wald 검정 (U1, §8.4)
# -----------------------------------------------------------------------------
#   12개 모수: 형식 4개 × 독립 간격 3개(1–2, 2–3, 3–4)
#   9개 선형 제약: μ_Lk − μ_gk = 0  (g = E, ISF, ISL; k = 1, 2, 3)
#   4번째 간격은 합이 4라는 제약 때문에 앞의 셋으로 결정되므로 쓰지 않는다.
mean_gap_omnibus <- data.frame()
for (dom in DOMAINS) {
  U1 <- mains[[dom]]$multi$U1
  vc <- if (!is.null(U1$model)) vcov_by_parnum(U1$model) else NULL
  row <- data.frame(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], W = NA, df = NA, p = NA,
                    rank_ok = NA, note = "")
  if (is.null(vc)) {
    row$note <- "U1 공분산행렬 없음/비정칙: 검정하지 않음"
  } else {
    pt <- extract_nrm_params(U1$model)
    G  <- lapply(FORMATS, function(g) gap_L_for_group(pt, g, average_items = TRUE))
    names(G) <- FORMATS
    L_rows <- list()
    for (g in FORMATS[-1]) {
      L_rows[[g]] <- combine_L(list(G[["L"]]$L[1:3, , drop = FALSE], G[[g]]$L[1:3, , drop = FALSE]),
                               weights = c(1, -1))
    }
    all_cols <- unique(unlist(lapply(L_rows, colnames)))
    L <- do.call(rbind, lapply(L_rows, function(x) {
      y <- matrix(0, nrow(x), length(all_cols), dimnames = list(NULL, all_cols))
      y[, colnames(x)] <- x
      y
    }))
    w <- wald_linear(vc, L, joint = TRUE)
    row$W <- w$W; row$df <- w$df; row$p <- w$p; row$rank_ok <- w$rank_ok
    if (!w$rank_ok) row$note <- "공분산 랭크 부족: 검정을 강행하지 않음 (추정값과 CI만 보고)"
  }
  mean_gap_omnibus <- rbind(mean_gap_omnibus, row)
}
mean_gap_omnibus$p_holm <- adjust_p(mean_gap_omnibus$p, "holm", n_planned = length(DOMAINS))
save_table(mean_gap_omnibus, "mean_gap_omnibus_U1.csv")


# -----------------------------------------------------------------------------
# 6-5. 표 7. 간격별 직접 비교 (U1 평균 간격 / C1 공통 간격)
# -----------------------------------------------------------------------------
gap_contrasts <- data.frame()
group_gaps    <- data.frame()
for (dom in DOMAINS) {
  for (mt in c("U1", "C1")) {
    fit <- mains[[dom]]$multi[[mt]]
    if (is.null(fit$model)) next
    avg <- mt == "U1"
    label <- if (avg) "비제약(U1) 문항 평균 간격" else "제약(C1) 공통 간격"
    gc <- group_gap_contrasts(fit$model, average_items = avg)
    gap_contrasts <- rbind(gap_contrasts, cbind(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
                                                model_type = label, gc))
    ge <- group_gap_estimates(fit$model, average_items = avg)
    group_gaps <- rbind(group_gaps, cbind(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
                                          model_type = label, ge))
  }
}
# 계열별 Holm: 비제약 120개, 제약 120개 (각각 5영역 × 6쌍 × 4간격)
gap_contrasts$p_holm <- NA
for (mt in unique(gap_contrasts$model_type)) {
  r <- gap_contrasts$model_type == mt
  gap_contrasts$p_holm[r] <- adjust_p(gap_contrasts$p[r], "holm",
                                      n_planned = length(DOMAINS) * 6 * 4)
}
save_table(gap_contrasts, "table07_gap_contrasts.csv")
saveRDS(group_gaps, file.path(MODEL_DIR, "group_gap_estimates.rds"))


# -----------------------------------------------------------------------------
# 6-6. 제약 NRM의 영역 단위 집계 (§8.3.4)
# -----------------------------------------------------------------------------
#   C1–C2에서는 문항별 형식 차이를 검정할 수 없으므로 "유의한 영역 수"로 보고한다.
#   해당 영역의 모든 문항이 유의하다고 간주하거나 U1 유의 문항 수와 합산하지 않는다.
c_pairs <- pairwise[pairwise$model_type == "제약(C1)", ]
c_gaps  <- gap_contrasts[gap_contrasts$model_type == "제약(C1) 공통 간격", ]
common_summary <- data.frame()
for (dom in DOMAINS) {
  o <- omnibus[omnibus$domain == dom, ]
  sp <- c_pairs[c_pairs$domain == dom & c_pairs$p_holm < ALPHA & !is.na(c_pairs$p_holm), ]
  sg <- c_gaps[c_gaps$domain == dom & c_gaps$p_holm < ALPHA & !is.na(c_gaps$p_holm), ]
  common_summary <- rbind(common_summary, data.frame(
    domain = DOMAIN_LABELS_KO[[dom]],
    tested = !is.na(o$C_p), C1_C2_p_holm = o$C_p_holm,
    significant = !is.na(o$C_p_holm) & o$C_p_holm < ALPHA,
    significant_pairs = if (nrow(sp) > 0) paste(sp$pair, collapse = ", ") else "없음",
    significant_gaps  = if (nrow(sg) > 0) paste0(sg$pair, "(", sg$gap_label, ")", collapse = ", ") else "없음",
    stringsAsFactors = FALSE))
}
common_summary <- rbind(common_summary, data.frame(
  domain = "전체", tested = sum(common_summary$tested), C1_C2_p_holm = NA,
  significant = sum(common_summary$significant),
  significant_pairs = paste0("유의 영역: ",
                             if (any(common_summary$significant))
                               paste(common_summary$domain[common_summary$significant], collapse = ", ")
                             else "없음"),
  significant_gaps = "", stringsAsFactors = FALSE))
save_table(common_summary, "common_scoring_summary.csv")
log_msg("C1–C2 유의 영역 수: ", sum(omnibus$C_p_holm < ALPHA, na.rm = TRUE),
        " / 유효 검정 영역 ", sum(!is.na(omnibus$C_p)))
