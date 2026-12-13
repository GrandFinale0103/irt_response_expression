# =============================================================================
# 10_sensitivity.R
# 민감도 분석 (계획서 §12.3, §3.2, §4.4) — 00_settings.R의 RUN_SENSITIVITY로 켜고 끈다
# -----------------------------------------------------------------------------
# 조건                         | 바꾸는 것
# min_freq5   최소 빈도 5 이상  | 문항 집합 (친화성은 자동 실행하지 않음, 남은 문항 < 6이면 생략)
# complete_case 완전응답 사례   | 해당 영역 문항에 결측이 없는 응답자만
# numeric     수치 안정성       | 구적점 121, 허용오차 1e-6, 최대 반복 10000, 시작값 10회
# nonnormal   비정규 잠재분포   | Davidian curve(차수 DAVIDIAN_DEGREE). mirt에서 형식별로 추정됨
#                               | (계획서의 "공통" 비정규 분포와 다르다는 점을 표에 명시)
# prior       약한 사전분포     | 주 분석 문항 + ak, d에 정규 사전분포 (PRIOR_SD_SET 각각)
#                               | (빈 범주 문항 포함은 mirt 다집단 모형이 허용하지 않음; 아래 설명)
#                               | → MAP 추정이므로 LRT를 카이제곱으로 해석하지 않고 추정값만 보고
# bifactor    하위요인 NRM      | 일반요인 + 하위요인 bifactor NRM (채점함수는 차원 간 공통)
#
# 각 조건에서 영역별 U1–U2, C1–C2 검정을 다시 하고, 주 분석과 유의 판정이 같은지 표시한다.
# 입력 : prep.rds, nrm_main_<영역>.rds
# 출력 : table08_sensitivity.csv, sensitivity_prior_scoring.csv
# =============================================================================

log_section("민감도 분석")

prep  <- readRDS(file.path(MODEL_DIR, "prep.rds"))
mains <- load_main_results()
main_omnibus <- domain_omnibus(mains)

# run_condition(): 한 조건·한 영역에서 네 다집단 모형을 적합하고 omnibus 검정 한 행을 돌려준다.
run_condition <- function(condition, dom, dd, est = EST_MAIN, extra_args = list(),
                          bifactor_spec = NULL, values_modifier = NULL, note = "") {
  fits <- run_cached(paste0("sens_", condition, "_", dom), {
    f <- fit_multigroup_set(dd, paste0(condition, "_", dom), est = est, extra_args = extra_args,
                            bifactor_spec = bifactor_spec, values_modifier = values_modifier,
                            SE = FALSE)
    lapply(f, slim_fit)
  }, extra = list(condition, dom, dd$items, nrow(dd$resp), est, extra_args, bifactor_spec, note))

  J <- length(dd$items)
  u <- lrt_compare(fits$U2, fits$U1, df_expected = 9 * J)
  c <- lrt_compare(fits$C2, fits$C1, df_expected = 9)
  n_fail <- sum(sapply(fits, function(x) is.na(x$logLik) || !x$converged))
  main_row <- main_omnibus[main_omnibus$domain == dom, ]
  data.frame(condition = condition, domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
             items = collapse_items(dd$items), J = J, N = nrow(dd$resp),
             U_LR = u$LR, U_df = u$df, U_p = u$p, C_LR = c$LR, C_df = c$df, C_p = c$p,
             n_models_failed = n_fail, fail_rate = n_fail / 4,
             U_same_decision_as_main = (u$p < ALPHA) == (main_row$U_p < ALPHA),
             C_same_decision_as_main = (c$p < ALPHA) == (main_row$C_p < ALPHA),
             note = note, stringsAsFactors = FALSE)
}

sens_rows <- data.frame()

# --- 최소 빈도 5 이상 문항 --------------------------------------------------
if (RUN_SENSITIVITY$min_freq5) {
  for (dom in DOMAINS) {
    items5 <- prep$freq5_analysis_items[[dom]]
    if (dom %in% SENS_SKIP_DOMAINS || length(items5) < SENS_MIN_ITEMS) {
      log_msg("  min_freq5: ", DOMAIN_LABELS_KO[[dom]], " 생략 (남은 문항 ", length(items5), "개)")
      next
    }
    dd <- make_domain_data(prep$dat, items5)
    sens_rows <- rbind(sens_rows, run_condition("min_freq5", dom, dd,
                                                note = "문항 집합·구성개념 변화에 주의"))
  }
}

# --- 완전응답 사례 ------------------------------------------------------------
if (RUN_SENSITIVITY$complete_case) {
  for (dom in DOMAINS) {
    items <- prep$analysis_items[[dom]]
    cc <- prep$dat[complete.cases(prep$dat[, item_col(items)]), ]
    dd <- make_domain_data(cc, items)
    sens_rows <- rbind(sens_rows, run_condition("complete_case", dom, dd))
  }
}

# --- 수치 안정성 (구적점·허용오차·시작값) --------------------------------------
if (RUN_SENSITIVITY$numeric) {
  for (dom in DOMAINS) {
    dd <- make_domain_data(prep$dat, prep$analysis_items[[dom]])
    sens_rows <- rbind(sens_rows, run_condition("numeric", dom, dd, est = EST_SENSITIVITY,
                                                note = "quadpts 121, TOL 1e-6, NCYCLES 10000"))
  }
}

# --- 비정규 잠재분포 ----------------------------------------------------------
if (RUN_SENSITIVITY$nonnormal) {
  for (dom in DOMAINS) {
    dd <- make_domain_data(prep$dat, prep$analysis_items[[dom]])
    sens_rows <- rbind(sens_rows, run_condition(
      "nonnormal", dom, dd, extra_args = list(dentype = paste0("Davidian-", DAVIDIAN_DEGREE)),
      note = "Davidian curve; 형식별 분포 모양 추정 (공통 분포 아님)"))
  }
}

# --- 하위요인 bifactor NRM ----------------------------------------------------
if (RUN_SENSITIVITY$bifactor) {
  for (dom in DOMAINS) {
    items <- prep$analysis_items[[dom]]
    facet_names <- names(FACET_ITEMS[[dom]])
    spec <- sapply(items, function(it) which(sapply(FACET_ITEMS[[dom]], function(x) it %in% x)))
    dd <- make_domain_data(prep$dat, items)
    sens_rows <- rbind(sens_rows, run_condition(
      "bifactor", dom, dd, bifactor_spec = unname(spec),
      note = paste0("특수요인: ", paste(facet_names, collapse = ", "),
                    "; 채점함수는 일반·특수 차원 공통")))
  }
}

if (nrow(sens_rows) > 0) {
  save_table(sens_rows, "table08_sensitivity.csv")
} else {
  log_msg("민감도 분석: 켜진 조건 없음 (RUN_SENSITIVITY)")
}


# --- 약한 사전분포 (추정값만 보고) --------------------------------------------
#   계획서는 "사전분포로 빈 범주 문항까지 포함"하는 분석을 검토하도록 했으나,
#   mirt의 multipleGroup()은 어느 형식에서 범주가 비어 있으면 (형식별 범주 수 ≠ 전체 범주 수)
#   모형 식별이 안 된다며 적합을 거부한다. 가상의 응답자를 넣거나 범주를 합치는 것은
#   계획서가 금지하므로, 여기서는 주 분석 문항에 사전분포를 주어 희소 범주로 인한
#   극단 추정값이 결론을 좌우하는지 확인한다. 빈 범주 문항을 포함하는 분석은 mirt 밖의
#   방법(예: 베이지안 추정)이 필요하다.
if (RUN_SENSITIVITY$prior) {
  prior_rows <- data.frame()
  for (prior_sd in PRIOR_SD_SET) {
    for (dom in DOMAINS) {
      items <- prep$analysis_items[[dom]]
      dd <- make_domain_data(prep$dat, items)
      U1p <- run_cached(paste0("sens_prior", prior_sd, "_", dom), {
        f <- fit_nrm(dd$resp, dd$group, rule = "none", items = items,
                     label = paste0("prior", prior_sd, "_", dom, "_U1"),
                     values_modifier = function(v) add_weak_priors(v, prior_sd))
        if (is.null(f$model)) NULL else extract_nrm_params(f$model)
      }, extra = list(dom, items, prior_sd))
      if (is.null(U1p)) next

      # 주 분석(사전분포 없음) U1 추정값과 비교
      main_p <- extract_nrm_params(mains[[dom]]$multi$U1$model)
      key_prior <- paste(U1p$group, U1p$item)
      key_main  <- paste(main_p$group, main_p$item)
      m <- match(key_prior, key_main)
      gaps_prior <- cbind(U1p$s1 - U1p$s0, U1p$s2 - U1p$s1, U1p$s3 - U1p$s2, U1p$s4 - U1p$s3)
      gaps_main  <- cbind(main_p$s1 - main_p$s0, main_p$s2 - main_p$s1,
                          main_p$s3 - main_p$s2, main_p$s4 - main_p$s3)[m, , drop = FALSE]
      out <- data.frame(domain = dom, prior_sd = prior_sd, format = U1p$group, item = U1p$item,
                        a_prior = U1p$a, a_main = main_p$a[m])
      for (k in 1:4) {
        out[[paste0("gap", k, "_prior")]] <- gaps_prior[, k]
        out[[paste0("gap", k, "_main")]]  <- gaps_main[, k]
      }
      out$max_abs_gap_change <- apply(abs(gaps_prior - gaps_main), 1, max)
      prior_rows <- rbind(prior_rows, out)
    }
  }
  prior_rows$note <- "MAP 추정: LRT를 카이제곱으로 해석하지 않음"
  save_table(prior_rows, "sensitivity_prior_scoring.csv")
}
