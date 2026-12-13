# =============================================================================
# 02_dimensionality.R
# STEP 2. 일차원성 검토: 서열 CFA와 bifactor 지표 (계획서 §4.1, §4.2)
# -----------------------------------------------------------------------------
# 목적 : 5개 요인 × 4개 형식의 20개 자료 각각에서 차원성을 확인한다.
#        국소독립성(Q3, AQ3)은 NRM을 적합한 뒤 07_model_fit.R에서 계산한다.
# 입력 : output/models/prep.rds
# 출력 : output/tables/table02a_cfa_fit.csv       - CFA 적합도 (모형별)
#        output/tables/table02b_bifactor_indices.csv - ECV, ωH, ωT, PUC
#        output/models/cfa_results.rds
#
# 적합하는 모형
#   CFA-1 : 모든 문항이 하나의 일반요인에 적재
#   CFA-2 : 세 하위요인에 적재, 하위요인 간 상관 허용
#   CFA-3 : bifactor — 일반요인 + 각 문항의 하위요인, 모든 요인 직교
#   CFA-4 : (L 형식) 일반요인 + 묵인반응 방법요인
#           방법요인 적재량은 원 정문항 +1, 원 역문항 -1로 고정, 일반요인과 직교
#
# 추정 : polychoric 상관 기반 WLSMV (ordered), 결측은 pairwise
#        보조: Pearson 상관 기반 강건 ML(MLR), 결측은 FIML
#        문항 집합은 ① IRT와 같은 주 분석 문항, ② 원래 12문항(보조) 두 가지
# 주의 : - 원 논문의 CFA와 같은 추정법이라고 주장하지 않는다.
#        - 부적절해(음의 분산 등)가 있으면 ECV·ωH를 해석하지 않는다고 표시한다.
#        - 적합도를 높이려고 문항을 사후에 빼지 않는다.
# =============================================================================

log_section("STEP 2. 일차원성 검토 (CFA, bifactor 지표)")

prep <- readRDS(file.path(MODEL_DIR, "prep.rds"))
dat  <- prep$dat

# 묵인반응 방법요인 모형을 적합할 형식 (계획서: L 추가)
ACQUIESCENCE_FORMATS <- c("L")


# -----------------------------------------------------------------------------
# 2-1. lavaan 모형식 만들기
# -----------------------------------------------------------------------------
# facets_of(): 영역의 하위요인별로, 주어진 문항 중 해당 하위요인 문항만 남긴 목록
facets_of <- function(dom, items) {
  out <- lapply(FACET_ITEMS[[dom]], function(x) intersect(x, items))
  out[lengths(out) > 0]
}

syntax_cfa1 <- function(dom, items) {
  paste0("G =~ ", paste(item_col(items), collapse = " + "))
}

syntax_cfa2 <- function(dom, items) {
  fac <- facets_of(dom, items)
  lines <- sapply(names(fac), function(f) paste0(f, " =~ ", paste(item_col(fac[[f]]), collapse = " + ")))
  paste(lines, collapse = "\n")
}

syntax_cfa3 <- function(dom, items) {
  fac <- facets_of(dom, items)
  # 문항이 1개뿐인 하위요인은 특수요인을 만들 수 없으므로 뺀다
  fac <- fac[lengths(fac) >= 2]
  lines <- c(syntax_cfa1(dom, items),
             sapply(names(fac), function(f) paste0("S_", f, " =~ ",
                                                   paste(item_col(fac[[f]]), collapse = " + "))))
  paste(lines, collapse = "\n")
}

syntax_cfa4 <- function(dom, items) {
  # 일반요인: 첫 적재량도 자유(NA*), 분산 1로 고정
  # 방법요인: 적재량 고정(+1 / -1), 분산 자유, 일반요인과 직교
  sign <- ifelse(items %in% REVERSE_KEYED_ITEMS, "-1", "1")
  paste0(
    "G =~ NA*", paste(item_col(items), collapse = " + "), "\n",
    "G ~~ 1*G\n",
    "ACQ =~ ", paste0(sign, "*", item_col(items), collapse = " + "), "\n",
    "ACQ ~~ ACQ\n",
    "G ~~ 0*ACQ"
  )
}


# -----------------------------------------------------------------------------
# 2-2. CFA 하나를 적합하고 결과 정리
# -----------------------------------------------------------------------------
# fit_one_cfa(): 모형 하나를 적합하고 적합도·수렴·부적절해 여부를 한 행으로 돌려준다.
#   입력: sub - 한 형식의 응답, model_name - "CFA-1" 등, syntax - lavaan 모형식,
#         estimator - "WLSMV" 또는 "MLR"
fit_one_cfa <- function(sub, model_name, syntax, estimator) {
  warn <- character(0)
  is_ordinal <- estimator == "WLSMV"
  fit <- tryCatch(
    withCallingHandlers(
      lavaan::cfa(syntax, data = sub,
                  ordered   = if (is_ordinal) names(sub) else NULL,
                  estimator = estimator,
                  missing   = if (is_ordinal) "pairwise" else "ml",
                  std.lv    = model_name != "CFA-4",
                  orthogonal = model_name == "CFA-3"),
      warning = function(w) {
        warn <<- c(warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) { warn <<- c(warn, paste("오류:", conditionMessage(e))); NULL })

  row <- data.frame(model = model_name, estimator = estimator, converged = FALSE,
                    admissible = NA, chisq = NA, df = NA, pvalue = NA,
                    CFI = NA, TLI = NA, RMSEA = NA, RMSEA_lo = NA, RMSEA_hi = NA, SRMR = NA,
                    warnings = paste(unique(warn), collapse = " | "),
                    stringsAsFactors = FALSE)
  if (is.null(fit)) return(list(row = row, fit = NULL))

  row$converged  <- lavaan::lavInspect(fit, "converged")
  row$admissible <- suppressWarnings(tryCatch(lavaan::lavInspect(fit, "post.check"),
                                              error = function(e) NA))
  if (row$converged) {
    # 서열자료(WLSMV)는 scaled 지표, MLR은 robust 지표를 쓴다
    suffix <- if (is_ordinal) ".scaled" else ".robust"
    fm <- lavaan::fitMeasures(fit)
    pick <- function(nm) {
      v <- fm[paste0(nm, suffix)]
      if (is.na(v)) v <- fm[nm]
      unname(v)
    }
    row$chisq  <- unname(fm[paste0("chisq", if (is_ordinal) ".scaled" else ".scaled")])
    row$df     <- unname(fm["df"])
    row$pvalue <- unname(fm[paste0("pvalue", ".scaled")])
    row$CFI    <- pick("cfi");   row$TLI <- pick("tli")
    row$RMSEA  <- pick("rmsea")
    row$RMSEA_lo <- pick("rmsea.ci.lower"); row$RMSEA_hi <- pick("rmsea.ci.upper")
    row$SRMR   <- unname(fm["srmr"])
  }
  list(row = row, fit = fit)
}


# -----------------------------------------------------------------------------
# 2-3. bifactor 지표 (ECV, ωH, ωT, PUC)  (§4.2)
# -----------------------------------------------------------------------------
#   ECV_G = Σλ_G² / (Σλ_G² + Σλ_S²)
#   ωH    = (Σλ_G)² / [ (Σλ_G)² + Σ_s(Σλ_s)² + Σ(1 - h²) ]
#   ωT    = [ (Σλ_G)² + Σ_s(Σλ_s)² ] / [ 같은 분모 ]
#   PUC   = 서로 다른 하위요인에 속한 문항 쌍의 비율
#   표준화 해(잠재반응변수 척도; WLSMV) 기준이다. 관측점수 척도 지표가 아님을 표에 적는다.
bifactor_indices <- function(fit, dom, items) {
  ss <- lavaan::standardizedSolution(fit)
  load <- ss[ss$op == "=~", ]
  lam_G <- load$est.std[load$lhs == "G"]
  spec  <- load[load$lhs != "G", ]
  sum_sq_S <- sum(spec$est.std^2)
  sum_by_S <- tapply(spec$est.std, spec$lhs, sum)
  resid <- ss$est.std[ss$op == "~~" & ss$lhs == ss$rhs & ss$lhs %in% item_col(items)]

  denom <- sum(lam_G)^2 + sum(sum_by_S^2) + sum(resid)
  fac <- facets_of(dom, items)
  n_pairs <- choose(length(items), 2)
  within_pairs <- sum(choose(lengths(fac), 2))

  data.frame(ECV = sum(lam_G^2) / (sum(lam_G^2) + sum_sq_S),
             omegaH = sum(lam_G)^2 / denom,
             omegaT = (sum(lam_G)^2 + sum(sum_by_S^2)) / denom,
             PUC = (n_pairs - within_pairs) / n_pairs,
             index_scale = "잠재반응변수(표준화 서열 CFA) 척도")
}


# -----------------------------------------------------------------------------
# 2-4. 20개 자료 × 모형 반복
# -----------------------------------------------------------------------------
cfa_results <- run_cached("cfa_results", {
  fit_rows <- data.frame()
  bif_rows <- data.frame()

  for (dom in DOMAINS) {
    item_sets <- list(main = prep$analysis_items[[dom]],                # 주 분석 문항
                      all12 = sort(unlist(FACET_ITEMS[[dom]])))         # 원래 12문항(보조)
    for (set_name in names(item_sets)) {
      items <- item_sets[[set_name]]
      for (f in FORMATS) {
        sub <- dat[dat$format == f, item_col(items), drop = FALSE]
        sub <- sub[rowSums(!is.na(sub)) > 0, , drop = FALSE]

        model_list <- list("CFA-1" = syntax_cfa1(dom, items),
                           "CFA-2" = syntax_cfa2(dom, items),
                           "CFA-3" = syntax_cfa3(dom, items))
        if (f %in% ACQUIESCENCE_FORMATS) model_list[["CFA-4"]] <- syntax_cfa4(dom, items)

        # 주 분석 문항에서는 보조 MLR도 적합한다
        estimators <- if (set_name == "main") c("WLSMV", "MLR") else "WLSMV"

        for (est_name in estimators) {
          for (mname in names(model_list)) {
            res <- fit_one_cfa(sub, mname, model_list[[mname]], est_name)
            fit_rows <- rbind(fit_rows, cbind(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
                                              item_set = set_name, format = f, J = length(items),
                                              res$row))
            # bifactor 지표는 WLSMV bifactor(CFA-3)에서만, 수렴했을 때만 계산
            if (mname == "CFA-3" && est_name == "WLSMV" && !is.null(res$fit) && res$row$converged) {
              bi <- bifactor_indices(res$fit, dom, items)
              bi$interpretable <- isTRUE(res$row$admissible)
              bif_rows <- rbind(bif_rows, cbind(domain = dom, domain_ko = DOMAIN_LABELS_KO[[dom]],
                                                item_set = set_name, format = f,
                                                J = length(items), bi))
            }
          }
        }
        log_msg(sprintf("  CFA 완료: %s / %s / %s", DOMAIN_LABELS_KO[[dom]], set_name, f))
      }
    }
  }
  list(fit = fit_rows, bifactor = bif_rows)
}, extra = prep$analysis_items)


# -----------------------------------------------------------------------------
# 2-5. 참고 기준 표시 (판정 규칙이 아니라 참고 표시, §4.2)
# -----------------------------------------------------------------------------
cfa_fit <- cfa_results$fit
cfa_fit$CFI_ge_90   <- cfa_fit$CFI   >= .90
cfa_fit$TLI_ge_90   <- cfa_fit$TLI   >= .90
cfa_fit$RMSEA_le_08 <- cfa_fit$RMSEA <= .08
cfa_fit$SRMR_le_08  <- cfa_fit$SRMR  <= .08
save_table(cfa_fit, "table02a_cfa_fit.csv")

bif <- cfa_results$bifactor
if (nrow(bif) > 0) {
  bif$ECV_ge_70    <- bif$ECV    >= .70
  bif$omegaH_ge_80 <- bif$omegaH >= .80
  bif$PUC_ge_80    <- bif$PUC    >= .80
  # PUC < .80일 때 ECV > .60, ωH > .70을 함께 참고하는 선행 제안
  bif$alt_rule_met <- bif$PUC < .80 & bif$ECV > .60 & bif$omegaH > .70
  bif$note <- ifelse(bif$interpretable, "", "부적절해 또는 사후점검 실패: ECV·ωH 해석하지 않음")
}
save_table(bif, "table02b_bifactor_indices.csv")
saveRDS(list(fit = cfa_fit, bifactor = bif), file.path(MODEL_DIR, "cfa_summary.rds"))
