# =============================================================================
# functions_workflow.R
# 한 영역에 대해 "모형 묶음"을 적합하는 절차 함수
#   - 주 분석(04), 문항별 검정(05), 민감도 분석(09)이 같은 절차를 공유한다.
# =============================================================================


# -----------------------------------------------------------------------------
# 내포 관계 복구
# -----------------------------------------------------------------------------
# repair_nesting(): 제약모형의 LL이 자유모형보다 크면 자유모형이 최대점에 도달하지
#   못한 것이다. 이 경우 제약모형의 해를 시작값으로 자유모형을 다시 적합하고,
#   LL이 좋아지면 새 해로 바꾼다 (계획서 §12.1).
#   입력: full, restricted - fit_nrm() 결과
#         refit - function(start_model) : 같은 설정으로 자유모형을 다시 적합하는 함수
#   출력: (필요하면 개선된) 자유모형 fit
repair_nesting <- function(full, restricted, refit) {
  if (is.null(full$model) || is.null(restricted$model)) return(full)
  if (restricted$logLik <= full$logLik + LL_TOLERANCE) return(full)

  log_msg(sprintf("  [내포 위반] %s(LL=%.3f) > %s(LL=%.3f) → 자유모형 재추정",
                  restricted$label, restricted$logLik, full$label, full$logLik))
  new_full <- refit(restricted$model)
  if (!is.null(new_full$model) && new_full$logLik > full$logLik) {
    log_msg(sprintf("    → %s 개선: LL %.3f → %.3f", full$label, full$logLik, new_full$logLik))
    return(new_full)
  }
  log_msg("    → 개선되지 않음. 해당 검정은 '재추정 필요'로 남는다.")
  full
}


# -----------------------------------------------------------------------------
# 다집단 네 모형 (U1, U2, C1, C2)
# -----------------------------------------------------------------------------
# fit_multigroup_set(): 한 영역의 U1, U2, C1, C2를 적합한다.
#   입력: dd       - make_domain_data() 결과
#         prefix   - 모형 이름 앞에 붙일 문자 (예: "E")
#         est      - 추정 설정
#         extra_args, bifactor_spec, values_modifier - fit_nrm()에 그대로 전달
#         SE       - U1, C1에서 표준오차를 계산할지
#   출력: list(U1, U2, C1, C2)  (각각 fit_nrm() 결과)
#   시작값: U2와 C1은 U1의 해에서, C2는 C1의 해에서도 출발해 본다.
fit_multigroup_set <- function(dd, prefix, est = EST_MAIN, extra_args = list(),
                               bifactor_spec = NULL, values_modifier = NULL, SE = TRUE) {
  items <- dd$items
  fit <- function(rule, start_model = NULL, se = FALSE, n_random = est$n_random_starts) {
    fit_nrm(dd$resp, dd$group, rule = rule, items = items,
            label = paste0(prefix, "_", ifelse(rule == "none", "U1", rule)),
            est = est, start_model = start_model, n_random_starts = n_random,
            SE = se, values_modifier = values_modifier, extra_args = extra_args,
            bifactor_spec = bifactor_spec)
  }

  log_msg("  ", prefix, ": U1 적합")
  U1 <- fit("none", se = SE)
  log_msg("  ", prefix, ": U2 적합")
  U2 <- fit("U2", start_model = U1$model)
  log_msg("  ", prefix, ": C1 적합")
  C1 <- fit("C1", start_model = U1$model, se = SE)
  log_msg("  ", prefix, ": C2 적합")
  C2 <- fit("C2", start_model = C1$model)

  # 내포 관계: C2 ⊂ U2 ⊂ U1,  C2 ⊂ C1 ⊂ U1
  U2 <- repair_nesting(U2, C2, function(s) fit("U2", start_model = s, n_random = 0))
  C1 <- repair_nesting(C1, C2, function(s) fit("C1", start_model = s, se = SE, n_random = 0))
  U1 <- repair_nesting(U1, U2, function(s) fit("none", start_model = s, se = SE, n_random = 0))
  U1 <- repair_nesting(U1, C1, function(s) fit("none", start_model = s, se = SE, n_random = 0))

  list(U1 = U1, U2 = U2, C1 = C1, C2 = C2)
}


# -----------------------------------------------------------------------------
# 형식 쌍 모형 (§8.2, §9.2)
# -----------------------------------------------------------------------------
# fit_pairwise_set(): 6개 형식 쌍마다
#   U2_pair : U1에서 "모든 문항의 채점함수를 두 형식 간 동일" 제약   (U1 대비 df = 3J)
#   C1_pair : C1에서 "두 형식의 공통 채점함수를 동일" 제약            (C1 대비 df = 3)
#   을 적합하고 요약(slim)만 남긴다. 기준 모형(U1, C1)이 개선되면 함께 돌려준다.
fit_pairwise_set <- function(dd, prefix, base, est = EST_MAIN, SE = TRUE) {
  items <- dd$items
  out <- list()
  for (pair in FORMAT_PAIRS) {
    pn <- pair_name(pair)
    U2p <- fit_nrm(dd$resp, dd$group, rule = "U2_pair", items = items, pair = pair,
                   label = paste0(prefix, "_U2pair_", pn), est = est,
                   start_model = base$U1$model, n_random_starts = N_RANDOM_STARTS_FOLLOWUP)
    C1p <- fit_nrm(dd$resp, dd$group, rule = "C1_pair", items = items, pair = pair,
                   label = paste0(prefix, "_C1pair_", pn), est = est,
                   start_model = base$C1$model, n_random_starts = N_RANDOM_STARTS_FOLLOWUP)

    base$U1 <- repair_nesting(base$U1, U2p, function(s)
      fit_nrm(dd$resp, dd$group, rule = "none", items = items, label = paste0(prefix, "_U1"),
              est = est, start_model = s, n_random_starts = 0, SE = SE))
    base$C1 <- repair_nesting(base$C1, C1p, function(s)
      fit_nrm(dd$resp, dd$group, rule = "C1", items = items, label = paste0(prefix, "_C1"),
              est = est, start_model = s, n_random_starts = 0, SE = SE))

    out[[pn]] <- list(pair = pair, U2_pair = slim_fit(U2p), C1_pair = slim_fit(C1p))
    log_msg("  ", prefix, ": 형식 쌍 ", pn, " 완료")
  }
  list(pairwise = out, base = base)
}


# -----------------------------------------------------------------------------
# 단일집단 모형 (§10.1, §11)
# -----------------------------------------------------------------------------
# fit_single_group_set(): 형식마다 NRM-U, NRM-C, GPCM을 적합한다.
#   NRM-U : 문항별 채점함수 자유                      자유모수 8J
#   NRM-C : 모든 문항이 공통 채점함수 (ak 동일 제약)   자유모수 5J + 3
#   GPCM  : 채점함수를 0,1,2,3,4로 고정 (같은 NRM 모수표에서 고정)  자유모수 5J
fit_single_group_set <- function(dd, prefix, est = EST_MAIN) {
  items <- dd$items
  out <- list()
  for (f in FORMATS) {
    resp_f <- dd$resp[dd$group == f, , drop = FALSE]
    lab <- paste0(prefix, "_", f)
    U <- fit_nrm(resp_f, NULL, rule = "none", items = items, label = paste0(lab, "_U"),
                 est = est, SE = TRUE)
    C <- fit_nrm(resp_f, NULL, rule = "C_single", items = items, label = paste0(lab, "_C"),
                 est = est, start_model = U$model, SE = TRUE)
    G <- fit_nrm(resp_f, NULL, rule = "none", items = items, label = paste0(lab, "_GPCM"),
                 est = est, values_modifier = fix_scoring_gpcm)
    # 내포: GPCM ⊂ C ⊂ U
    C <- repair_nesting(C, G, function(s)
      fit_nrm(resp_f, NULL, rule = "C_single", items = items, label = paste0(lab, "_C"),
              est = est, start_model = s, n_random_starts = 0, SE = TRUE))
    U <- repair_nesting(U, C, function(s)
      fit_nrm(resp_f, NULL, rule = "none", items = items, label = paste0(lab, "_U"),
              est = est, start_model = s, n_random_starts = 0, SE = TRUE))
    out[[f]] <- list(U = U, C = C, GPCM = G)
    log_msg("  ", prefix, ": 단일집단 ", f, " (U, C, GPCM) 완료")
  }
  out
}


# -----------------------------------------------------------------------------
# 문항별 채점함수 차이 검정 모형 (§8.3.1, §8.3.3)
# -----------------------------------------------------------------------------
# fit_item_tests(): 영역의 각 문항 i에 대해 U2(i)를 적합한다.
#   U2(i) = U1에서 "문항 i의 ak1~ak3만 네 형식 간 동일" 제약 (U1 대비 df = 9)
#   - 다른 문항은 U1과 똑같이 자유이며, 이전 문항의 제약을 누적하지 않는다.
#   - U2(i)의 LL이 U1보다 크면 U1을 개선하고 처음부터 다시 검정한다 (최대 2회).
#   출력: list(item_fits = 문항별 slim fit 목록, U1 = (개선되었을 수 있는) U1, U1_updated)
fit_item_tests <- function(dd, prefix, U1, est = EST_MAIN) {
  items <- dd$items
  U1_updated <- FALSE
  for (attempt in 1:3) {
    item_fits <- list()
    improved <- FALSE
    for (it in items) {
      f_i <- fit_nrm(dd$resp, dd$group, rule = "U2_item", items = items, focal_item = it,
                     label = paste0(prefix, "_U2item_", it), est = est,
                     start_model = U1$model, n_random_starts = N_RANDOM_STARTS_FOLLOWUP)
      new_U1 <- repair_nesting(U1, f_i, function(s)
        fit_nrm(dd$resp, dd$group, rule = "none", items = items, label = paste0(prefix, "_U1"),
                est = est, start_model = s, n_random_starts = 0, SE = TRUE))
      item_fits[[as.character(it)]] <- slim_fit(f_i)
      if (!identical(new_U1$logLik, U1$logLik)) {
        U1 <- new_U1; U1_updated <- TRUE; improved <- TRUE
        log_msg("  ", prefix, ": U1이 개선되어 문항별 검정을 처음부터 다시 실시")
        break
      }
    }
    if (!improved) break
  }
  list(item_fits = item_fits, U1 = U1, U1_updated = U1_updated)
}

# fit_item_pair_tests(): 선택된 문항 i와 형식 쌍마다
#   U2(i, pair) = U1에서 "문항 i의 ak1~ak3을 두 형식 간에만 동일" (U1 대비 df = 3)
fit_item_pair_tests <- function(dd, prefix, U1, target_items, est = EST_MAIN) {
  out <- list()
  for (it in target_items) {
    for (pair in FORMAT_PAIRS) {
      pn <- pair_name(pair)
      f_ip <- fit_nrm(dd$resp, dd$group, rule = "U2_item_pair", items = dd$items,
                      focal_item = it, pair = pair,
                      label = paste0(prefix, "_U2itempair_", it, "_", pn), est = est,
                      start_model = U1$model, n_random_starts = N_RANDOM_STARTS_FOLLOWUP)
      out[[paste(it, pn, sep = "|")]] <- list(item = it, pair = pair, fit = slim_fit(f_ip))
    }
  }
  out
}


# -----------------------------------------------------------------------------
# 영역 수준 omnibus 검정 (§8.1, §9.1)
# -----------------------------------------------------------------------------
# domain_omnibus(): 다섯 영역의 U1–U2(df = 9J), C1–C2(df = 9) 검정과
#   각 계열(5개)의 Holm 보정, 주 omnibus 10개 통합 Holm 보정을 계산한다.
#   입력: mains - 영역 코드를 이름으로 하는 nrm_main_<영역> 결과 목록
domain_omnibus <- function(mains) {
  out <- data.frame()
  for (dom in names(mains)) {
    m <- mains[[dom]]
    J <- length(m$items)
    u <- lrt_compare(m$multi$U2, m$multi$U1, df_expected = 9 * J)
    c <- lrt_compare(m$multi$C2, m$multi$C1, df_expected = 9)
    out <- rbind(out, data.frame(
      domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]], J = J,
      U_LR = u$LR, U_df = u$df, U_p = u$p, U_status = u$status,
      C_LR = c$LR, C_df = c$df, C_p = c$p, C_status = c$status,
      stringsAsFactors = FALSE))
  }
  out$U_p_holm <- adjust_p(out$U_p, "holm", n_planned = length(DOMAINS))
  out$C_p_holm <- adjust_p(out$C_p, "holm", n_planned = length(DOMAINS))
  both <- adjust_p(c(out$U_p, out$C_p), "holm", n_planned = 2 * length(DOMAINS))
  out$U_p_holm10 <- both[seq_len(nrow(out))]
  out$C_p_holm10 <- both[nrow(out) + seq_len(nrow(out))]
  out
}

# load_main_results(): 다섯 영역의 nrm_main_<영역> 결과를 목록으로 불러온다.
load_main_results <- function() {
  setNames(lapply(DOMAINS, function(d) load_cached(paste0("nrm_main_", d))), DOMAINS)
}
