# =============================================================================
# 05_item_level_tests.R
# STEP 4-1(b). 문항별 채점함수 차이 검정과 유의 문항 집계 (계획서 §8.3, 필수 산출물)
# -----------------------------------------------------------------------------
# [문항별 omnibus 검정]  (§8.3.1)
#   H0_i : 문항 i의 채점함수 벡터가 네 형식에서 같다  (s_iL = s_iE = s_iISF = s_iISL)
#   U2(i) : U1에서 문항 i의 ak1~ak3만 네 형식 간 동일 제약 (다른 문항은 U1처럼 자유)
#   LR_i = 2(LL_U1 - LL_U2(i)),  df = 3 × (4 - 1) = 9
#   - 영역 omnibus 유의 여부와 관계없이 55문항 모두 검정한다.
#   - 보정: 다섯 영역을 합친 계획 55개 검정 전체에 BH-FDR (주 집계),
#           같은 55개에 Holm (보수적 보조 집계).
#     검정 불가 문항을 계열에서 빼지 않도록 n = 55를 명시한다.
#
# [문항별 형식 쌍 후속 검정]  (§8.3.3)
#   U2(i, 쌍) : 문항 i의 ak1~ak3을 두 형식 간에만 동일 (df = 3)
#   - 기본: 문항별 omnibus가 BH 유의한 문항만 실시 (ITEM_PAIRWISE_SCOPE)
#   - 보정: 계획 330개(55 × 6) 전체를 한 Holm 계열로 둔다.
#   - 간격 차이 Δs_ig1k - Δs_ig2k 와 95% CI (U1 공분산 기반 Wald, df = 1)
#     계획 1,320개(55 × 6 × 4)를 별도 Holm 계열로 보정한다.
#     네 간격은 합이 4인 선형종속 관계이다.
#
# [집계 분모]  (§8.3.2)
#   J0 = 원래 문항 수, J = 공통 분석 예정 문항 수, T = 유효 검정 문항 수,
#   S = 보정 후 유의 문항 수. 차이 탐지 비율의 주 분모는 T (S/T).
#   S/J, S/J0도 함께 보고. 검정 불가와 비유의는 다른 상태이다.
#
# 입력 : output/models/prep.rds, nrm_main_<영역>.rds
# 출력 : item_scoring_omnibus.csv            (표 9: 60행)
#        item_scoring_summary_by_domain.csv  (표 10: 5개 영역 + 전체)
#        item_scoring_pairwise.csv           (표 11: 문항 × 형식 쌍 LRT)
#        item_scoring_pairwise_gaps.csv      (표 11 보충: 문항 × 형식 쌍 × 간격)
#        item_scoring_pairwise_summary.csv   (표 12: 영역 × 형식 쌍 집계)
# =============================================================================

log_section("STEP 4-1(b). 문항별 채점함수 차이 검정")

prep  <- readRDS(file.path(MODEL_DIR, "prep.rds"))
mains <- load_main_results()


# -----------------------------------------------------------------------------
# 5-1. 문항별 U2(i) 적합 (영역마다)
# -----------------------------------------------------------------------------
item_fits <- list()
for (dom in DOMAINS) {
  items <- prep$analysis_items[[dom]]
  log_msg(DOMAIN_LABELS_KO[[dom]], ": 문항별 U2(i) 적합 (", length(items), "문항)")

  res <- run_cached(paste0("nrm_items_", dom), {
    dd <- make_domain_data(prep$dat, items)
    fit_item_tests(dd, dom, mains[[dom]]$multi$U1, est = EST_MAIN)
  }, extra = list(dom, items, mains[[dom]]$multi$U1$logLik))

  # U1이 더 좋은 해로 개선되었으면 주 분석 결과에도 반영한다
  if (isTRUE(res$U1_updated) && res$U1$logLik > mains[[dom]]$multi$U1$logLik) {
    mains[[dom]]$multi$U1 <- res$U1
    update_cached(paste0("nrm_main_", dom), mains[[dom]], extra = list(dom, items))
    log_msg("  [주의] ", dom, "의 U1이 개선되어 저장된 주 분석 결과를 갱신함")
  }
  item_fits[[dom]] <- res$item_fits
}

# 영역 omnibus (문항 결과표에 "영역 omnibus 비유의인데 문항 유의" 표시용)
omnibus <- domain_omnibus(mains)


# -----------------------------------------------------------------------------
# 5-2. 표 9. 문항별 omnibus 결과 (60행)
# -----------------------------------------------------------------------------
item_table <- prep$item_info[, c("item", "domain", "domain_ko", "facet", "facet_ko",
                                 "item_text", "included", "exclusion_reason")]
item_table$LL_U1 <- NA; item_table$LL_U2i <- NA
item_table$LR <- NA; item_table$df <- NA; item_table$p <- NA
item_table$test_status <- ifelse(item_table$included, NA, "사전 제외")
item_table$U2i_converged <- NA; item_table$U2i_n_at_best <- NA
item_table$p_bootstrap <- NA   # 문항별 부트스트랩은 계획에 없음 (열만 유지)

for (dom in DOMAINS) {
  U1 <- mains[[dom]]$multi$U1
  for (it in prep$analysis_items[[dom]]) {
    f_i <- item_fits[[dom]][[as.character(it)]]
    lr  <- lrt_compare(f_i, U1, df_expected = 9)
    r <- item_table$item == it
    item_table$LL_U1[r]  <- lr$LL_full
    item_table$LL_U2i[r] <- lr$LL_restricted
    item_table$LR[r] <- lr$LR; item_table$df[r] <- lr$df; item_table$p[r] <- lr$p
    item_table$test_status[r]  <- lr$status
    item_table$U2i_converged[r] <- f_i$converged
    item_table$U2i_n_at_best[r] <- f_i$n_at_best
  }
}

# 보정: 다섯 영역을 합친 계획 55개 검정 (영역별로 따로 보정하지 않음)
item_table$p_BH   <- adjust_p(item_table$p, "BH",   n_planned = N_PLANNED_ITEM_TESTS)
item_table$p_Holm <- adjust_p(item_table$p, "holm", n_planned = N_PLANNED_ITEM_TESTS)

# 최종 판정
item_table$decision <- ifelse(!item_table$included, "사전 제외",
                       ifelse(is.na(item_table$p), "검정 불가",
                       ifelse(item_table$p_BH < ALPHA, "차이 탐지", "비유의")))
item_table$decision_Holm <- ifelse(!item_table$included, "사전 제외",
                            ifelse(is.na(item_table$p), "검정 불가",
                            ifelse(item_table$p_Holm < ALPHA, "차이 탐지", "비유의")))

# 영역 omnibus가 비유의인데 문항이 유의한 경우 표시 (탐색적으로 해석)
dom_sig <- setNames(omnibus$U_p_holm < ALPHA, omnibus$domain)
item_table$domain_omnibus_sig <- unname(dom_sig[item_table$domain])
item_table$note <- ifelse(item_table$decision == "차이 탐지" & item_table$domain_omnibus_sig %in% FALSE,
                          "영역 omnibus 비유의, 문항 유의 (탐색적 해석)", "")


# -----------------------------------------------------------------------------
# 5-3. 표 10. 영역별·전체 유의 문항 집계
# -----------------------------------------------------------------------------
# summarize_items(): 문항표 일부(한 영역 또는 전체)로 집계 한 행을 만든다.
#   decision_col로 BH 판정(주) 또는 Holm 판정(보조)을 고른다.
summarize_items <- function(tab, label, decision_col = "decision") {
  J0 <- nrow(tab)
  J  <- sum(tab$included)
  tested <- tab$included & !is.na(tab$p)
  T_ <- sum(tested)
  sig <- tab[[decision_col]] == "차이 탐지"
  S  <- sum(sig)
  untestable <- tab$item[tab$included & is.na(tab$p)]

  # 집계 관계 확인: J0 = J + 제외, J = T + 검정 불가, T = S + 비유의, 번호 중복 없음
  stopifnot(J0 == J + sum(!tab$included),
            J == T_ + length(untestable),
            T_ == S + sum(tab[[decision_col]] == "비유의"),
            !any(duplicated(tab$item)))

  data.frame(domain = label, J0 = J0, J = J, excluded = collapse_items(tab$item[!tab$included]),
             T = T_, S = S, nonsignificant = T_ - S, untestable = length(untestable),
             n_excluded = J0 - J,
             pct_S_T  = if (T_ > 0) 100 * S / T_ else NA,
             pct_S_J  = if (J > 0)  100 * S / J  else NA,
             pct_S_J0 = 100 * S / J0,
             significant_items = collapse_items(tab$item[sig]),
             untestable_items  = collapse_items(untestable),
             stringsAsFactors = FALSE)
}

summary_rows <- data.frame()
for (criterion in c("decision", "decision_Holm")) {
  rows <- data.frame()
  for (dom in DOMAINS) {
    rows <- rbind(rows, summarize_items(item_table[item_table$domain == dom, ],
                                        DOMAIN_LABELS_KO[[dom]], criterion))
  }
  # 전체 행: 영역 백분율의 단순 평균이 아니라 S와 T를 합산하여 계산
  rows <- rbind(rows, summarize_items(item_table, "전체", criterion))
  rows$correction <- ifelse(criterion == "decision", "BH-FDR (주 집계)", "Holm (보조 집계)")
  summary_rows <- rbind(summary_rows, rows)
}

save_table(item_table, "item_scoring_omnibus.csv")
save_table(summary_rows, "item_scoring_summary_by_domain.csv")

total_main <- summary_rows[summary_rows$domain == "전체" & summary_rows$correction == "BH-FDR (주 집계)", ]
log_msg(sprintf(paste0("원래 60문항 중 공통 분석 대상은 %d문항이었으며, 이 중 유효한 검정을 실시한 %d문항 가운데 ",
                       "%d문항(%.1f%%)에서 응답형식 간 채점함수 차이가 탐지되었다(BH-FDR 보정)."),
                total_main$J, total_main$T, total_main$S, total_main$pct_S_T))


# -----------------------------------------------------------------------------
# 5-4. 문항별 형식 쌍 후속 LRT (df = 3)
# -----------------------------------------------------------------------------
pair_rows <- data.frame()
for (dom in DOMAINS) {
  items <- prep$analysis_items[[dom]]
  sig_items <- item_table$item[item_table$domain == dom & item_table$decision == "차이 탐지"]
  target <- if (ITEM_PAIRWISE_SCOPE == "all") items else sig_items
  U1 <- mains[[dom]]$multi$U1

  pair_fits <- list()
  if (length(target) > 0) {
    log_msg(DOMAIN_LABELS_KO[[dom]], ": 문항별 형식 쌍 검정 (", length(target), "문항 × 6쌍)")
    pair_fits <- run_cached(paste0("nrm_itempairs_", dom), {
      dd <- make_domain_data(prep$dat, items)
      fit_item_pair_tests(dd, dom, U1, target, est = EST_MAIN)
    }, extra = list(dom, items, target, U1$logLik))
  }

  # 계획된 55 × 6 칸을 모두 행으로 남기고, 실시하지 않은 칸은 사유를 적는다
  for (it in items) {
    for (pair in FORMAT_PAIRS) {
      key <- paste(it, pair_name(pair), sep = "|")
      row <- data.frame(item = it, domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
                        pair = pair_name(pair), planned_contrast = setequal(pair, PLANNED_CONTRAST),
                        LR = NA, df = NA, p = NA, status = "미실시 (문항 omnibus 비유의 또는 검정 불가)",
                        stringsAsFactors = FALSE)
      if (!is.null(pair_fits[[key]])) {
        lr <- lrt_compare(pair_fits[[key]]$fit, U1, df_expected = 3)
        row$LR <- lr$LR; row$df <- lr$df; row$p <- lr$p; row$status <- lr$status
      }
      pair_rows <- rbind(pair_rows, row)
    }
  }
}
pair_rows$p_Holm <- adjust_p(pair_rows$p, "holm", n_planned = N_PLANNED_ITEM_PAIR_TESTS)
pair_rows$significant <- pair_rows$p_Holm < ALPHA
save_table(pair_rows, "item_scoring_pairwise.csv")

# 문항별 omnibus는 유의인데 모든 쌍별 비교가 비유의인 경우 표시 (그대로 보고)
for (it in item_table$item[item_table$decision == "차이 탐지"]) {
  pr <- pair_rows[pair_rows$item == it, ]
  if (all(!is.na(pr$p)) && !any(pr$significant)) {
    r <- item_table$item == it
    item_table$note[r] <- trimws(paste(item_table$note[r], "/ 문항 omnibus 유의, 쌍별 비교 모두 비유의"))
  }
}
save_table(item_table, "item_scoring_omnibus.csv")


# -----------------------------------------------------------------------------
# 5-5. 문항 × 형식 쌍 × 간격 차이 (Wald, df = 1) — U1 공분산 기반
# -----------------------------------------------------------------------------
gap_rows <- data.frame()
for (dom in DOMAINS) {
  U1 <- mains[[dom]]$multi$U1
  vc <- if (!is.null(U1$model)) vcov_by_parnum(U1$model) else NULL
  par_tab <- if (!is.null(U1$model)) extract_nrm_params(U1$model) else NULL
  for (it in prep$analysis_items[[dom]]) {
    for (pair in FORMAT_PAIRS) {
      base <- data.frame(item = it, domain = dom, pair = pair_name(pair), gap = names(GAP_LABELS_KO),
                         gap_label = unname(GAP_LABELS_KO), stringsAsFactors = FALSE)
      if (is.null(vc)) {
        gap_rows <- rbind(gap_rows, cbind(base, estimate = NA, se = NA, ci_low = NA,
                                          ci_high = NA, z = NA, p = NA))
        next
      }
      p1 <- par_tab[par_tab$group == pair[1] & par_tab$item == it, ]
      p2 <- par_tab[par_tab$group == pair[2] & par_tab$item == it, ]
      G1 <- gap_coefficients(p1$pn_s1, p1$pn_s2, p1$pn_s3)
      G2 <- gap_coefficients(p2$pn_s1, p2$pn_s2, p2$pn_s3)
      L  <- combine_L(list(G1$L, G2$L), weights = c(1, -1))
      w  <- wald_linear(vc, L, const = G1$const - G2$const)
      gap_rows <- rbind(gap_rows, cbind(base, w[, c("estimate", "se", "ci_low", "ci_high", "z", "p")]))
    }
  }
}
gap_rows$p_Holm <- adjust_p(gap_rows$p, "holm", n_planned = N_PLANNED_ITEM_GAP_TESTS)
save_table(gap_rows, "item_scoring_pairwise_gaps.csv")


# -----------------------------------------------------------------------------
# 5-6. 표 12. 영역 × 형식 쌍 집계
# -----------------------------------------------------------------------------
#   한 문항이 여러 쌍에서 유의할 수 있으므로, 6개 쌍의 유의 문항 수를 더한 값을
#   전체 유의 문항 수로 쓰지 않는다 (전체 수는 표 10의 문항별 omnibus 기준).
pair_summary <- data.frame()
for (dom in c(DOMAINS, "ALL")) {
  for (pair in FORMAT_PAIRS) {
    pn <- pair_name(pair)
    sub <- pair_rows[pair_rows$pair == pn & (dom == "ALL" | pair_rows$domain == dom), ]
    valid <- !is.na(sub$p)
    sig   <- valid & sub$significant
    pair_summary <- rbind(pair_summary, data.frame(
      domain = if (dom == "ALL") "전체" else DOMAIN_LABELS_KO[[dom]],
      pair = pn, planned_contrast = setequal(pair, PLANNED_CONTRAST),
      n_planned = nrow(sub), n_tested = sum(valid), n_significant = sum(sig),
      pct_significant = if (sum(valid) > 0) 100 * sum(sig) / sum(valid) else NA,
      significant_items = collapse_items(sub$item[sig]),
      stringsAsFactors = FALSE))
  }
}
save_table(pair_summary, "item_scoring_pairwise_summary.csv")
