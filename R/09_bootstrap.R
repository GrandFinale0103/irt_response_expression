# =============================================================================
# 09_bootstrap.R
# 재표집: 모수적 부트스트랩 LRT, 비모수 부트스트랩 CI, AQ3 임계값 시뮬레이션
#         (계획서 §12.2, §12.3, §4.3)
# -----------------------------------------------------------------------------
# 계산량이 매우 크므로 00_settings.R의 스위치로 켜고 끈다 (기본: 모두 끔).
#
# [A] 모수적 부트스트랩 LRT (RUN_PARAMETRIC_BOOTSTRAP)
#   1. 귀무모형(U2 또는 C2)의 추정 모수로, 같은 형식별 N과 원 자료의 결측 위치를
#      그대로 써서 자료를 생성한다.
#   2. 같은 문항·범주 구조로 귀무·대립모형을 같은 추정 설정으로 재적합하여 LR을 구한다.
#   3. p_boot = (1 + #{LR_b ≥ LR_obs}) / (B + 1)
#   - 생성 자료에서 어느 문항×형식에 빈 범주가 생기면 문항 제거·범주 병합을 하지 않고
#     그 반복을 "실패"로 기록한다. 실패율 > 5%면 점검, > 10%면 확증적 결론에 쓰지 않음.
#
# [B] 비모수 부트스트랩 (RUN_NONPARAMETRIC_BOOTSTRAP)
#   - 각 형식 안에서 응답자를 복원추출한다. 다섯 영역에 같은 추출 행 번호를 쓴다.
#   - U1, C1을 재적합하여 간격, 문항 평균 간격, D, CBD, 형식 대비의 백분위 95% CI를 구한다.
#
# [C] AQ3 임계값 시뮬레이션 (RUN_Q3_SIMULATION)
#   - 적합한 단일집단 NRM-U에서 자료를 생성하고 같은 절차로 재적합하여
#     최대 AQ3의 경험적 95백분위수를 구한다 (Christensen et al., 2017의 취지).
#
# 재현성: 반복 b의 시드 = SEED + b. 시드와 실패 원인을 모두 저장한다.
# 입력 : prep.rds, nrm_main_<영역>.rds
# 출력 : parametric_bootstrap.csv, table04_format_omnibus.csv(부트스트랩 p 추가),
#        bootstrap_gap_ci.csv, bootstrap_D_ci.csv, bootstrap_replicates.rds,
#        local_dependence_summary.csv(AQ3_crit_95 추가)
# =============================================================================

log_section("재표집 (부트스트랩, AQ3 시뮬레이션)")

prep  <- readRDS(file.path(MODEL_DIR, "prep.rds"))
mains <- load_main_results()

# 부트스트랩 재적합은 교란 시작값 없이(원 추정값에서 출발 + 기본 시작값) 진행한다.
EST_BOOT <- EST_MAIN
EST_BOOT$n_random_starts <- 0

# run_replicates(): 반복을 순차 또는 병렬(PSOCK, 윈도우 가능)로 실행한다.
run_replicates <- function(B, fun) {
  if (N_CORES <= 1) return(lapply(seq_len(B), fun))
  cl <- parallel::makeCluster(N_CORES)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, ls(globalenv()), envir = globalenv())
  parallel::clusterEvalQ(cl, { suppressMessages(library(mirt)); NULL })
  parallel::parLapply(cl, seq_len(B), fun)
}


# =============================================================================
# [A] 모수적 부트스트랩 LRT
# =============================================================================
if (RUN_PARAMETRIC_BOOTSTRAP) {
  boot_rows <- data.frame()
  for (dom in DOMAINS) {
    m  <- mains[[dom]]
    dd <- make_domain_data(prep$dat, m$items)
    tests <- list(
      list(name = "U1–U2", null = "U2", alt = "none", null_fit = m$multi$U2, alt_fit = m$multi$U1),
      list(name = "C1–C2", null = "C2", alt = "C1",   null_fit = m$multi$C2, alt_fit = m$multi$C1))

    for (tst in tests) {
      if (is.null(tst$null_fit$model) || is.null(tst$alt_fit$model)) next
      LR_obs <- 2 * (tst$alt_fit$logLik - tst$null_fit$logLik)
      log_msg(sprintf("  %s %s: 모수적 부트스트랩 B = %d (LR_obs = %.2f)",
                      DOMAIN_LABELS_KO[[dom]], tst$name, B_PARAMETRIC, LR_obs))

      reps <- run_cached(paste0("pboot_", dom, "_", tst$null), {
        run_replicates(B_PARAMETRIC, function(b) {
          set.seed(SEED + b)
          sim <- simulate_from_model(tst$null_fit$model, dd$resp, dd$group)
          if (has_empty_category(sim, dd$group)) {
            return(data.frame(b = b, seed = SEED + b, LR = NA, status = "실패: 생성 자료에 빈 범주"))
          }
          f0 <- fit_nrm(sim, dd$group, rule = tst$null, items = m$items, label = "boot_null",
                        est = EST_BOOT, start_model = tst$null_fit$model)
          f1 <- fit_nrm(sim, dd$group, rule = tst$alt, items = m$items, label = "boot_alt",
                        est = EST_BOOT, start_model = f0$model)
          f1 <- repair_nesting(f1, f0, function(s)
            fit_nrm(sim, dd$group, rule = tst$alt, items = m$items, label = "boot_alt",
                    est = EST_BOOT, start_model = s, n_random_starts = 0))
          lr <- lrt_compare(f0, f1)
          data.frame(b = b, seed = SEED + b, LR = if (is.na(lr$p)) NA else lr$LR,
                     status = if (is.na(lr$p)) paste("실패:", lr$status) else "정상")
        })
      }, extra = list(dom, tst$null, B_PARAMETRIC, LR_obs))
      reps <- do.call(rbind, reps)

      valid <- !is.na(reps$LR)
      fail_rate <- mean(!valid)
      p_boot <- (1 + sum(reps$LR[valid] >= LR_obs)) / (sum(valid) + 1)
      boot_rows <- rbind(boot_rows, data.frame(
        domain = dom, test = tst$name, LR_obs = LR_obs, B_attempted = nrow(reps),
        B_valid = sum(valid), fail_rate = fail_rate, p_boot = p_boot,
        fail_reasons = paste(unique(reps$status[!valid]), collapse = " | "),
        use_for_confirmatory = fail_rate <= BOOT_FAIL_STOP,
        check_needed = fail_rate > BOOT_FAIL_CHECK))
    }
  }
  save_table(boot_rows, "parametric_bootstrap.csv")

  # 표 4에 부트스트랩 p 추가
  t4 <- read.csv(file.path(TABLE_DIR, "table04_format_omnibus.csv"), fileEncoding = "UTF-8-BOM")
  for (r in seq_len(nrow(boot_rows))) {
    col <- if (boot_rows$test[r] == "U1–U2") "U_p_boot" else "C_p_boot"
    t4[[col]][t4$domain == boot_rows$domain[r]] <- boot_rows$p_boot[r]
  }
  save_table(t4, "table04_format_omnibus.csv")
} else {
  log_msg("모수적 부트스트랩: 꺼짐 (RUN_PARAMETRIC_BOOTSTRAP = FALSE)")
}


# =============================================================================
# [B] 비모수 부트스트랩: 간격·D·CBD·형식 대비의 CI
# =============================================================================
if (RUN_NONPARAMETRIC_BOOTSTRAP) {

  # 반복마다 같은 행 번호를 다섯 영역에 쓰기 위해, 형식 안 복원추출 행 번호를 먼저 만든다
  draw_rows <- function(b) {
    set.seed(SEED + 100000 + b)
    unlist(lapply(FORMATS, function(f) {
      ids <- prep$dat$row_id[prep$dat$format == f]
      ids[sample.int(length(ids), length(ids), replace = TRUE)]
    }))
  }

  # 한 반복: 모든 영역의 U1, C1 재적합 → 간격 요약
  one_replicate <- function(b) {
    rows <- draw_rows(b)
    boot_dat <- prep$dat[match(rows, prep$dat$row_id), ]
    out <- list()
    for (dom in DOMAINS) {
      m  <- mains[[dom]]
      dd <- make_domain_data(boot_dat, m$items)
      if (has_empty_category(dd$resp, dd$group)) {
        out[[dom]] <- list(status = "실패: 재표집 자료에 빈 범주"); next
      }
      res <- list(status = "정상")
      for (mt in c("U1", "C1")) {
        rule <- if (mt == "U1") "none" else "C1"
        f <- fit_nrm(dd$resp, dd$group, rule = rule, items = m$items, label = paste0("np_", mt),
                     est = EST_BOOT, start_model = m$multi[[mt]]$model)
        if (is.null(f$model) || !f$converged) { res$status <- paste("실패:", mt, f$status); break }
        pt <- extract_nrm_params(f$model)
        pt$gap1 <- pt$s1 - pt$s0; pt$gap2 <- pt$s2 - pt$s1
        pt$gap3 <- pt$s3 - pt$s2; pt$gap4 <- pt$s4 - pt$s3
        pt$D <- sqrt(rowMeans((as.matrix(pt[, paste0("gap", 1:4)]) - 1)^2))
        for (k in 1:4) pt[[paste0("CBD", k)]] <- pt$a * pt[[paste0("gap", k)]]
        res[[mt]] <- pt[, c("group", "item", "a", paste0("gap", 1:4), "D", paste0("CBD", 1:4))]
      }
      out[[dom]] <- res
    }
    out
  }

  log_msg("비모수 부트스트랩 B = ", B_NONPARAMETRIC)
  np_reps <- run_cached("npboot_replicates",
                        run_replicates(B_NONPARAMETRIC, one_replicate),
                        extra = list(B_NONPARAMETRIC, sapply(mains, function(m) m$multi$U1$logLik)))
  saveRDS(np_reps, file.path(MODEL_DIR, "bootstrap_replicates.rds"))

  # 반복 결과를 하나의 긴 표로
  long <- data.frame()
  status <- data.frame()
  for (b in seq_along(np_reps)) {
    for (dom in DOMAINS) {
      r <- np_reps[[b]][[dom]]
      status <- rbind(status, data.frame(b = b, domain = dom, status = r$status))
      if (r$status != "정상") next
      for (mt in c("U1", "C1")) long <- rbind(long, cbind(b = b, domain = dom, model = mt, r[[mt]]))
    }
  }
  q_lo <- ALPHA / 2; q_hi <- 1 - ALPHA / 2

  # (1) 형식별 문항 평균 간격, 평균 D, 공통 간격(C1) CI
  agg <- aggregate(cbind(gap1, gap2, gap3, gap4, D) ~ b + domain + model + group, data = long, FUN = mean)
  gap_ci <- data.frame()
  for (dom in DOMAINS) for (mt in c("U1", "C1")) for (g in FORMATS) {
    a <- agg[agg$domain == dom & agg$model == mt & agg$group == g, ]
    if (nrow(a) == 0) next
    for (v in c(paste0("gap", 1:4), "D")) {
      gap_ci <- rbind(gap_ci, data.frame(domain = dom, model = mt, format = g, quantity = v,
                                         boot_mean = mean(a[[v]]), boot_se = sd(a[[v]]),
                                         ci_low = quantile(a[[v]], q_lo), ci_high = quantile(a[[v]], q_hi),
                                         B_valid = nrow(a)))
    }
  }
  save_table(gap_ci, "bootstrap_gap_ci.csv")

  # (2) 형식 쌍별 평균 D 차이 CI (§8.4 평균 비등간성 차이)
  D_ci <- data.frame()
  for (dom in DOMAINS) for (mt in c("U1", "C1")) for (pair in FORMAT_PAIRS) {
    a1 <- agg[agg$domain == dom & agg$model == mt & agg$group == pair[1], c("b", "D")]
    a2 <- agg[agg$domain == dom & agg$model == mt & agg$group == pair[2], c("b", "D")]
    d <- merge(a1, a2, by = "b")
    if (nrow(d) == 0) next
    diff <- d$D.x - d$D.y
    D_ci <- rbind(D_ci, data.frame(domain = dom, model = mt, pair = pair_name(pair),
                                   D_diff_mean = mean(diff), ci_low = quantile(diff, q_lo),
                                   ci_high = quantile(diff, q_hi), B_valid = length(diff)))
  }
  save_table(D_ci, "bootstrap_D_ci.csv")

  # (3) 문항별 간격·D·CBD CI (U1)
  item_ci <- data.frame()
  u_long <- long[long$model == "U1", ]
  for (v in c(paste0("gap", 1:4), "D", paste0("CBD", 1:4))) {
    lo <- aggregate(u_long[[v]], by = list(domain = u_long$domain, format = u_long$group, item = u_long$item),
                    FUN = quantile, probs = q_lo)
    hi <- aggregate(u_long[[v]], by = list(domain = u_long$domain, format = u_long$group, item = u_long$item),
                    FUN = quantile, probs = q_hi)
    item_ci <- rbind(item_ci, data.frame(lo[, 1:3], quantity = v, ci_low = lo$x, ci_high = hi$x))
  }
  save_table(item_ci, "bootstrap_item_ci.csv")

  fail <- aggregate(status != "정상" ~ domain, data = status, FUN = mean)
  names(fail)[2] <- "fail_rate"
  save_table(fail, "bootstrap_failure_rate.csv")
} else {
  log_msg("비모수 부트스트랩: 꺼짐 (RUN_NONPARAMETRIC_BOOTSTRAP = FALSE)")
}


# =============================================================================
# [C] 최대 AQ3의 경험적 95백분위수
# =============================================================================
if (RUN_Q3_SIMULATION) {
  ld <- read.csv(file.path(TABLE_DIR, "local_dependence_summary.csv"), fileEncoding = "UTF-8-BOM")
  for (dom in DOMAINS) {
    m  <- mains[[dom]]
    dd <- make_domain_data(prep$dat, m$items)
    for (f in FORMATS) {
      U <- m$single[[f]]$U
      if (is.null(U$model)) next
      resp_f <- dd$resp[dd$group == f, , drop = FALSE]
      max_aq3 <- run_cached(paste0("q3sim_", dom, "_", f), {
        sapply(seq_len(R_Q3_SIMULATION), function(r) {
          set.seed(SEED + 200000 + r)
          sim <- simulate_from_model(U$model, resp_f)
          if (has_empty_category(sim, rep("all", nrow(sim)))) return(NA)
          fs <- fit_nrm(sim, NULL, rule = "none", items = m$items, label = "q3sim",
                        est = EST_BOOT, start_model = U$model)
          if (is.null(fs$model)) return(NA)
          q3 <- tryCatch(mirt::residuals(fs$model, type = "Q3", verbose = FALSE), error = function(e) NULL)
          if (is.null(q3)) return(NA)
          off <- q3[upper.tri(q3)]
          max(off - mean(off))
        })
      }, extra = list(dom, f, R_Q3_SIMULATION, U$logLik))
      ld$AQ3_crit_95[ld$domain == dom & ld$format == f] <- quantile(max_aq3, 0.95, na.rm = TRUE)
      log_msg(sprintf("  %s %s: 최대 AQ3 95백분위수 = %.3f (유효 %d/%d)", DOMAIN_LABELS_KO[[dom]], f,
                      quantile(max_aq3, 0.95, na.rm = TRUE), sum(!is.na(max_aq3)), length(max_aq3)))
    }
  }
  ld$exceeds_crit <- ld$max_AQ3 > ld$AQ3_crit_95
  save_table(ld, "local_dependence_summary.csv")
} else {
  log_msg("AQ3 임계값 시뮬레이션: 꺼짐 (RUN_Q3_SIMULATION = FALSE)")
}
