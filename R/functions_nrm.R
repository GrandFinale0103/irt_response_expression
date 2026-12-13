# =============================================================================
# functions_nrm.R
# 명목반응모형(NRM)을 mirt로 적합하고, 채점함수 제약을 만들고, 검정하는 함수들
# -----------------------------------------------------------------------------
# [mirt의 nominal 모수화]  (계획서 §5.1, §5.3)
#   P(X = k | theta) ∝ exp( a1 * ak_k * theta + d_k ),  k = 0,...,4
#   - a1          : 문항×형식의 공통 변별도          (계획서의 a_ig)
#   - ak0 ~ ak4   : 범주별 채점함수                  (계획서의 s_igk)
#   - d0 ~ d4     : 범주별 절편                      (계획서의 c_igk)
#   mirt 기본 식별 제약: ak0 = 0, ak4 = 4, d0 = 0  → 계획서 §5.3과 동일
#   따라서 문항×형식마다 자유모수는 a1, ak1, ak2, ak3, d1~d4 의 8개이다.
#
# [네 가지 다집단 모형]  (계획서 §7)
#   U1 : 채점함수(ak1~ak3)를 문항별·형식별로 모두 자유 추정        자유모수 32J
#   U2 : 같은 문항의 채점함수를 네 형식에서 동일하게 제약           자유모수 23J
#   C1 : 한 형식 안의 모든 문항이 하나의 공통 채점함수를 가짐        자유모수 20J+12
#   C2 : 모든 문항·모든 형식이 하나의 공통 채점함수를 가짐           자유모수 20J+3
#   모든 모형에서 a1과 d1~d4는 문항×형식마다 자유 추정한다.
#   잠재특성 분포는 네 형식 모두 N(0,1)로 고정한다 (무선할당 근거, §5.3).
#
# [제약을 거는 방법]
#   mirt의 모수표(pars = "values")에서 각 모수의 고유번호(parnum)를 찾아
#   "같게 만들 모수번호 묶음"의 목록을 constrain 인자로 넘긴다.
#   모수번호는 항상 모수표에서 프로그램으로 찾는다(숫자를 직접 적지 않음).
#   multipleGroup의 invariance = "intercepts"는 nominal 모형에서 다른 모수까지
#   묶을 수 있으므로 사용하지 않는다 (계획서 §5.4, §15.1).
# =============================================================================

SCORING_NAMES   <- c("ak1", "ak2", "ak3")       # 자유 추정되는 중간 채점함수
INTERCEPT_NAMES <- c("d1", "d2", "d3", "d4")


# =============================================================================
# 1. 영역별 분석 자료 만들기
# =============================================================================

# make_domain_data(): 한 영역의 문항만 뽑고, 그 문항이 모두 결측인 사람을 뺀다.
#   입력: dat   - 전처리된 전체 자료 (format 열 + 문항 열)
#         items - 분석할 BFI-2 문항 번호 벡터
#   출력: list(resp = 문항 응답 data.frame, group = 형식 factor,
#              row_id = 원 자료의 행 번호, n_dropped = 제외된 사람 수)
#   주의: 결측은 NA 그대로 둔다. mirt의 MML은 관측된 응답만으로 우도를 계산한다.
make_domain_data <- function(dat, items) {
  resp <- dat[, item_col(items), drop = FALSE]
  all_missing <- rowSums(!is.na(resp)) == 0
  list(
    resp      = resp[!all_missing, , drop = FALSE],
    group     = factor(dat$format[!all_missing], levels = FORMATS),
    row_id    = dat$row_id[!all_missing],
    items     = items,
    n_dropped = sum(all_missing)
  )
}

# has_empty_category(): 어느 문항×형식에서든 관측되지 않은 범주가 있으면 TRUE
#   (재표집 자료에서 범주 구조가 바뀌었는지 확인할 때 사용)
has_empty_category <- function(resp, group) {
  for (g in unique(as.character(group))) {
    sub <- resp[group == g, , drop = FALSE]
    for (j in seq_len(ncol(sub))) {
      if (length(unique(na.omit(sub[[j]]))) < N_CATEGORIES) return(TRUE)
    }
  }
  FALSE
}


# =============================================================================
# 2. 모수표와 모수번호
# =============================================================================

# nrm_values(): 적합 전 모수표(어떤 모수가 있고 번호가 무엇인지)를 만든다.
#   입력: resp  - 문항 응답
#         group - 형식 factor (NULL이면 단일집단 모형)
#         extra_args - dentype 등 mirt에 추가로 넘길 인자(list)
#         bifactor_spec - bifactor NRM의 특수요인 번호 벡터(문항 순서). NULL이면 일차원
#   출력: data.frame (group, item, name, parnum, value, est, ...)
nrm_values <- function(resp, group = NULL, extra_args = list(), bifactor_spec = NULL) {
  args <- c(list(data = resp, itemtype = "nominal", pars = "values", verbose = FALSE),
            extra_args)
  if (!is.null(bifactor_spec)) {
    args$model <- bifactor_spec
    if (!is.null(group)) args$group <- group
    return(do.call(mirt::bfactor, args))
  }
  args$model <- 1
  if (is.null(group)) {
    do.call(mirt::mirt, args)
  } else {
    args$group <- group
    do.call(mirt::multipleGroup, args)
  }
}

# find_parnum(): 모수표에서 (형식, 문항, 모수이름)에 해당하는 모수번호를 찾는다.
#   group = NULL이면 모든 집단에서 찾는다.
find_parnum <- function(values, item_number, par_name, group = NULL) {
  rows <- values$item == item_col(item_number) & values$name == par_name
  if (!is.null(group)) rows <- rows & values$group %in% group
  values$parnum[rows]
}


# =============================================================================
# 3. 채점함수 제약 만들기
# =============================================================================
# 생각의 틀:
#   "어떤 (문항, 형식) 칸들의 채점함수를 서로 같게 할 것인가?"를
#   묶음 번호(set_id)로 표현한다. 같은 set_id를 가진 칸들은
#   ak1끼리, ak2끼리, ak3끼리 각각 같은 값으로 묶인다.
#   ak1과 ak2처럼 서로 다른 범주의 채점함수는 절대 묶지 않는다.

# make_constraint(): 제약 규칙 이름으로 constrain 목록을 만든다.
#   입력: values     - nrm_values()의 모수표
#         rule       - 아래 규칙 이름 중 하나
#         items      - 영역의 분석 문항 번호
#         groups     - 모수표에 있는 집단 이름 (다집단이면 FORMATS, 단일집단이면 "all")
#         focal_item - 한 문항만 제약하는 규칙에서 대상 문항 번호
#         pair       - 두 형식만 제약하는 규칙에서 대상 형식 쌍 (예: c("ISF","ISL"))
#   출력: constrain 인자로 넘길 정수 벡터들의 list
#
#   규칙 목록
#   "none"       : 제약 없음 (U1, 단일집단 U)
#   "U2"         : 모든 문항에서, 같은 문항의 채점함수를 네 형식 간 동일
#   "U2_item"    : focal_item 하나만 네 형식 간 동일                   → U2(i)
#   "U2_pair"    : 모든 문항에서, pair 두 형식 간에만 동일              → U1 대비 df = 3J
#   "U2_item_pair": focal_item 하나만 pair 두 형식 간 동일             → U1 대비 df = 3
#   "C1"         : 각 형식 안에서 모든 문항이 공통 채점함수
#   "C2"         : 모든 문항·모든 형식이 하나의 공통 채점함수
#   "C1_pair"    : C1에 더하여 pair 두 형식의 공통 채점함수를 동일      → C1 대비 df = 3
#   "C_single"   : 단일집단에서 모든 문항이 공통 채점함수 (NRM-C)
make_constraint <- function(values, rule, items, groups,
                            focal_item = NULL, pair = NULL) {

  # 모든 (문항, 형식) 칸의 목록
  cells <- expand.grid(item = items, group = groups, stringsAsFactors = FALSE)

  # 규칙에 따라 각 칸에 묶음 번호를 붙인다. NA인 칸은 제약하지 않는다.
  cells$set_id <- switch(
    rule,
    "none"         = NA,
    "U2"           = paste0("item", cells$item),
    "U2_item"      = ifelse(cells$item == focal_item, "focal", NA),
    "U2_pair"      = ifelse(cells$group %in% pair, paste0("item", cells$item), NA),
    "U2_item_pair" = ifelse(cells$item == focal_item & cells$group %in% pair, "focal", NA),
    "C1"           = paste0("group", cells$group),
    "C2"           = "all",
    "C1_pair"      = ifelse(cells$group %in% pair, "pair", paste0("group", cells$group)),
    "C_single"     = "all",
    stop("알 수 없는 제약 규칙: ", rule)
  )
  cells <- cells[!is.na(cells$set_id), , drop = FALSE]

  # 묶음 번호 × 채점함수 이름(ak1, ak2, ak3)마다 모수번호 묶음을 만든다.
  constraint_list <- list()
  for (sid in unique(cells$set_id)) {
    in_set <- cells[cells$set_id == sid, , drop = FALSE]
    for (nm in SCORING_NAMES) {
      parnums <- c()
      for (r in seq_len(nrow(in_set))) {
        parnums <- c(parnums, find_parnum(values, in_set$item[r], nm, in_set$group[r]))
      }
      if (length(parnums) >= 2) constraint_list[[length(constraint_list) + 1]] <- parnums
    }
  }
  check_constraint(values, constraint_list)
  constraint_list
}

# check_constraint(): 제약이 의도대로 만들어졌는지 확인한다.
#   - 모든 묶음이 ak1~ak3만 포함하는가?
#   - 한 묶음 안에 서로 다른 범주(ak1과 ak2 등)가 섞이지 않았는가?
#   - 같은 모수번호가 두 묶음에 중복으로 들어가지 않았는가?
#   - 묶인 모수가 모두 자유 추정 모수인가?
check_constraint <- function(values, constraint_list) {
  used <- c()
  for (set in constraint_list) {
    nm <- values$name[match(set, values$parnum)]
    if (!all(nm %in% SCORING_NAMES)) stop("채점함수(ak1~ak3) 이외의 모수가 제약에 포함됨")
    if (length(unique(nm)) != 1)     stop("서로 다른 범주의 채점함수가 한 묶음에 섞임")
    if (!all(values$est[match(set, values$parnum)])) stop("고정 모수가 제약에 포함됨")
    if (any(set %in% used))          stop("같은 모수번호가 여러 묶음에 중복됨")
    used <- c(used, set)
  }
  invisible(TRUE)
}

# fix_scoring_gpcm(): 중간 채점함수를 1, 2, 3으로 고정 → GPCM과 같은 모형 (§11)
#   같은 NRM 모수표에서 고정하므로 모수화 차이로 인한 비교 오류가 없다.
fix_scoring_gpcm <- function(values) {
  for (k in 1:3) {
    rows <- values$name == SCORING_NAMES[k]
    values$value[rows] <- k
    values$est[rows]   <- FALSE
  }
  values
}

# add_weak_priors(): 채점함수와 절편에 약한 정규 사전분포를 준다 (민감도 분석용, §12.3)
#   ak_k ~ N(k, prior_sd),  d_k ~ N(0, prior_sd)
#   주의: 사전분포를 쓰면 MAP 추정이 되어 일반 LRT의 카이제곱 기준을 적용할 수 없다.
add_weak_priors <- function(values, prior_sd) {
  for (k in 1:3) {
    rows <- values$name == SCORING_NAMES[k] & values$est
    values$prior.type[rows] <- "norm"
    values$prior_1[rows]    <- k
    values$prior_2[rows]    <- prior_sd
  }
  rows <- values$name %in% INTERCEPT_NAMES & values$est
  values$prior.type[rows] <- "norm"
  values$prior_1[rows]    <- 0
  values$prior_2[rows]    <- prior_sd
  values
}


# =============================================================================
# 4. 시작값 만들기
# =============================================================================

# equalize_constrained_starts(): 제약으로 묶인 모수들의 시작값을 평균으로 맞춘다.
equalize_constrained_starts <- function(values, constraint_list) {
  for (set in constraint_list) {
    rows <- match(set, values$parnum)
    values$value[rows] <- mean(values$value[rows])
  }
  values
}

# copy_estimates_as_start(): 이전에 적합한 모형의 추정값을 시작값으로 옮긴다.
#   (예: U1 추정값 → U2(i)의 시작값). 자유 모수만 옮긴다.
copy_estimates_as_start <- function(values, previous_model) {
  prev <- mirt::mod2values(previous_model)
  key_now  <- paste(values$group, values$item, values$name)
  key_prev <- paste(prev$group,   prev$item,   prev$name)
  m <- match(key_now, key_prev)
  rows <- values$est & !is.na(m)
  values$value[rows] <- prev$value[m[rows]]
  values
}

# jitter_start(): 시작값을 무작위로 흔든다 (국소 최대점 점검용, §5.4)
#   a1 : 균등분포 START_A_RANGE 를 곱함
#   ak, d : 평균 0, 표준편차 START_JITTER_SD 인 정규잡음을 더함
jitter_start <- function(values) {
  rows_a  <- values$est & grepl("^a[0-9]+$", values$name)
  rows_kd <- values$est & values$name %in% c(SCORING_NAMES, INTERCEPT_NAMES)
  values$value[rows_a]  <- values$value[rows_a] *
    runif(sum(rows_a), START_A_RANGE[1], START_A_RANGE[2])
  values$value[rows_kd] <- values$value[rows_kd] +
    rnorm(sum(rows_kd), 0, START_JITTER_SD)
  values
}


# =============================================================================
# 5. 모형 적합
# =============================================================================

# call_mirt_once(): 주어진 모수표(시작값 포함)와 제약으로 한 번 적합한다.
#   경고는 숨기지 않고 모아서 돌려준다. 오류가 나면 model = NULL.
call_mirt_once <- function(resp, group, values, constraint_list, est,
                           SE = FALSE, extra_args = list(), bifactor_spec = NULL) {
  args <- c(list(data = resp, itemtype = "nominal", pars = values,
                 constrain = constraint_list, quadpts = est$quadpts, TOL = est$TOL,
                 technical = list(NCYCLES = est$NCYCLES), SE = SE,
                 verbose = FALSE),
            extra_args)
  if (SE) args$SE.type <- est$SE_type

  fit_fun <- if (!is.null(bifactor_spec)) {
    args$model <- bifactor_spec
    if (!is.null(group)) args$group <- group
    mirt::bfactor
  } else if (is.null(group)) {
    args$model <- 1
    mirt::mirt
  } else {
    args$model <- 1
    args$group <- group
    mirt::multipleGroup
  }

  warnings_seen <- character(0)
  model <- tryCatch(
    withCallingHandlers(
      do.call(fit_fun, args),
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      warnings_seen <<- c(warnings_seen, paste("오류:", conditionMessage(e)))
      NULL
    }
  )
  list(model = model, warnings = unique(warnings_seen))
}

# fit_nrm(): 여러 시작값으로 적합하여 최대 로그우도 해를 고른다.
#   입력:
#     resp, group      - 응답과 형식 (group = NULL이면 단일집단)
#     rule, items, ... - make_constraint()의 규칙과 인자
#     label            - 결과에 붙일 이름 (예: "E_U1")
#     est              - 추정 설정 (EST_MAIN 또는 EST_SENSITIVITY)
#     start_model      - 시작값으로 쓸 이전 모형 (없으면 NULL)
#     n_random_starts  - 추가 교란 시작값 수
#     SE               - TRUE면 최종해에서 표준오차(공분산행렬) 계산
#     values_modifier  - 모수표를 바꾸는 함수 (예: fix_scoring_gpcm). 없으면 NULL
#     extra_args       - mirt에 추가로 넘길 인자 (예: list(dentype = "Davidian-4"))
#   출력: list(
#     label, model(최대 LL 해), logLik, n_par(자유모수 수), converged,
#     n_starts, n_at_best(최대 LL을 재현한 시작값 수), start_table, warnings,
#     constraint, status)
#   주의: 모든 시작값에서 실패하면 model = NULL, status = "적합 실패"
fit_nrm <- function(resp, group = NULL, rule = "none", items,
                    focal_item = NULL, pair = NULL,
                    label = rule, est = EST_MAIN,
                    start_model = NULL, n_random_starts = est$n_random_starts,
                    SE = FALSE, values_modifier = NULL, extra_args = list(),
                    bifactor_spec = NULL) {

  groups <- if (is.null(group)) "all" else FORMATS

  # (1) 모수표와 제약
  base_values <- nrm_values(resp, group, extra_args, bifactor_spec)
  if (!is.null(values_modifier)) base_values <- values_modifier(base_values)
  constraint_list <- make_constraint(base_values, rule, items, groups,
                                     focal_item = focal_item, pair = pair)

  # (2) 시작값 후보: [이전 모형 추정값] + [mirt 기본값] + [교란 시작값들]
  starts <- list()
  if (!is.null(start_model)) {
    starts[["previous"]] <- copy_estimates_as_start(base_values, start_model)
  }
  starts[["default"]] <- base_values
  for (r in seq_len(n_random_starts)) {
    jitter_base <- if (!is.null(start_model)) starts[["previous"]] else base_values
    starts[[paste0("random", r)]] <- jitter_start(jitter_base)
  }

  # (3) 각 시작값으로 적합
  start_table <- data.frame()
  fits <- list()
  for (s in names(starts)) {
    start_vals <- equalize_constrained_starts(starts[[s]], constraint_list)
    res <- call_mirt_once(resp, group, start_vals, constraint_list, est,
                          SE = FALSE, extra_args = extra_args,
                          bifactor_spec = bifactor_spec)
    fits[[s]] <- res
    ll   <- if (is.null(res$model)) NA else as.numeric(mirt::logLik(res$model))
    conv <- if (is.null(res$model)) FALSE else mirt::extract.mirt(res$model, "converged")
    start_table <- rbind(start_table, data.frame(
      start = s, logLik = ll, converged = conv,
      warnings = paste(res$warnings, collapse = " | "), stringsAsFactors = FALSE))
  }

  # (4) 최대 로그우도 해 선택 (수렴한 해 우선)
  ok <- !is.na(start_table$logLik)
  if (!any(ok)) {
    log_msg("  [적합 실패] ", label, " : ", paste(start_table$warnings, collapse = " / "))
    return(list(label = label, model = NULL, logLik = NA, n_par = NA, N = nrow(resp),
                ic = c(AIC = NA, BIC = NA, SABIC = NA), converged = FALSE,
                n_starts = nrow(start_table), n_at_best = 0, start_table = start_table,
                warnings = start_table$warnings, constraint = constraint_list,
                status = "적합 실패"))
  }
  candidates <- if (any(ok & start_table$converged)) ok & start_table$converged else ok
  best <- which(candidates)[which.max(start_table$logLik[candidates])]
  best_ll <- start_table$logLik[best]
  n_at_best <- sum(abs(start_table$logLik[ok] - best_ll) < LL_TOLERANCE)
  best_model <- fits[[best]]$model
  best_warn  <- fits[[best]]$warnings

  # (5) 표준오차: 최대 LL 해에서 다시 시작하여 정보행렬을 계산
  if (SE) {
    se_vals <- copy_estimates_as_start(base_values, best_model)
    res_se  <- call_mirt_once(resp, group, se_vals, constraint_list, est,
                              SE = TRUE, extra_args = extra_args,
                              bifactor_spec = bifactor_spec)
    if (!is.null(res_se$model)) {
      best_model <- res_se$model
      # 최대점에서 다시 출발했으므로 "M-step optimizer converged immediately"는
      # 의도된 상황이다. 이 경고만 빼고 나머지 경고는 그대로 기록한다.
      se_warn <- res_se$warnings[!grepl("converged immediately", res_se$warnings)]
      best_warn  <- unique(c(best_warn, se_warn))
    } else {
      best_warn <- c(best_warn, "표준오차 계산 실패")
    }
  }

  converged <- mirt::extract.mirt(best_model, "converged")
  status <- if (converged) "정상" else "미수렴"
  if (length(best_warn) > 0) {
    log_msg("  [경고] ", label, " : ", paste(best_warn, collapse = " / "))
  }

  list(label = label, model = best_model,
       logLik = as.numeric(mirt::logLik(best_model)),
       n_par = mirt::extract.mirt(best_model, "nest"),
       N = nrow(resp),
       ic = c(AIC   = mirt::extract.mirt(best_model, "AIC"),
              BIC   = mirt::extract.mirt(best_model, "BIC"),
              SABIC = mirt::extract.mirt(best_model, "SABIC")),
       converged = converged, n_starts = nrow(start_table), n_at_best = n_at_best,
       start_table = start_table, warnings = best_warn,
       constraint = constraint_list, status = status)
}


# =============================================================================
# 6. 적합 결과 점검
# =============================================================================

# expected_n_par(): 계획서 §7의 자유모수 수 공식
expected_n_par <- function(rule, J, n_groups = length(FORMATS)) {
  switch(rule,
         "none"     = if (n_groups == 1) 8 * J else 32 * J,
         "U2"       = 23 * J,
         "C1"       = 20 * J + 12,
         "C2"       = 20 * J + 3,
         "C_single" = 5 * J + 3,
         "GPCM"     = 5 * J,
         NA)
}

# check_fit(): 자유모수 수, 제약된 모수값 일치, 수렴을 확인하고 결과를 data.frame으로 돌려준다.
check_fit <- function(fit, expected_par = NA) {
  if (is.null(fit$model)) {
    return(data.frame(label = fit$label, status = fit$status, n_par = NA,
                      expected_n_par = expected_par, n_par_ok = NA,
                      constraint_equal = NA, converged = FALSE, n_at_best = 0,
                      n_starts = fit$n_starts, second_order_ok = NA))
  }
  vals <- mirt::mod2values(fit$model)
  equal_ok <- TRUE
  for (set in fit$constraint) {
    v <- vals$value[match(set, vals$parnum)]
    if (max(v) - min(v) > 1e-6) equal_ok <- FALSE
  }
  so <- tryCatch(mirt::extract.mirt(fit$model, "secondordertest"), error = function(e) NA)
  data.frame(label = fit$label, status = fit$status, n_par = fit$n_par,
             expected_n_par = expected_par,
             n_par_ok = if (is.na(expected_par)) NA else fit$n_par == expected_par,
             constraint_equal = equal_ok, converged = fit$converged,
             n_at_best = fit$n_at_best, n_starts = fit$n_starts,
             second_order_ok = if (length(so) == 1) so else NA)
}


# =============================================================================
# 7. 우도비 검정 (내포모형 비교)
# =============================================================================

# lrt_compare(): 제약모형(restricted)과 자유모형(full)을 비교한다.
#   LR = 2 * (LL_full - LL_restricted),  df = 자유모수 수의 차이
#   입력: df_expected - 계획서에서 정한 자유도 (다르면 status에 표시)
#   출력: 한 행짜리 data.frame
#   규칙:
#   - 어느 한 모형이라도 적합에 실패하면 p = NA ("검정 불가")
#   - 제약모형 LL이 자유모형 LL보다 LL_TOLERANCE 이상 크면 자유모형이 최대점에
#     도달하지 못한 것이므로 p = NA ("재추정 필요")
#   - 아주 작은 음수 LR(허용치 이내)은 수치 오차로 보고 0으로 둔다
#   - 실패를 p = 1이나 "비유의"로 바꾸지 않는다
lrt_compare <- function(restricted, full, df_expected = NA) {
  out <- data.frame(
    model_restricted = restricted$label, model_full = full$label,
    LL_restricted = restricted$logLik, LL_full = full$logLik,
    npar_restricted = restricted$n_par, npar_full = full$n_par,
    LR = NA_real_, df = NA_real_, p = NA_real_, status = "정상",
    stringsAsFactors = FALSE)

  if (is.na(restricted$logLik) || is.na(full$logLik)) {
    out$status <- "검정 불가: 적합 실패"
    return(out)
  }
  LR <- 2 * (full$logLik - restricted$logLik)
  df <- full$n_par - restricted$n_par
  out$df <- df

  if (!is.na(df_expected) && df != df_expected) {
    out$status <- paste0("검정 불가: df 불일치(", df, " ≠ ", df_expected, ")")
    return(out)
  }
  if (LR < -LL_TOLERANCE) {
    out$LR <- LR
    out$status <- "재추정 필요: 자유모형 LL < 제약모형 LL"
    return(out)
  }
  LR <- max(LR, 0)
  out$LR <- LR
  out$p  <- pchisq(LR, df = df, lower.tail = FALSE)
  if (!restricted$converged || !full$converged) {
    out$status <- "검정 불가: 미수렴"
    out$p <- NA
  }
  out
}


# =============================================================================
# 8. 모수 추출과 선형 대비(Wald) 계산
# =============================================================================

# extract_nrm_params(): 적합한 모형에서 문항×형식별 a1, ak0~ak4, d1~d4와
#                       a1, ak1~ak3의 모수번호를 넓은 형식으로 뽑는다.
extract_nrm_params <- function(model) {
  vals <- mirt::mod2values(model)
  vals <- vals[vals$item != "GROUP", ]
  out <- data.frame()
  for (g in unique(vals$group)) {
    for (it in unique(vals$item[vals$group == g])) {
      v <- vals[vals$group == g & vals$item == it, ]
      get <- function(nm) v$value[v$name == nm]
      pn  <- function(nm) v$parnum[v$name == nm]
      a_name <- if ("a1" %in% v$name) "a1" else v$name[grepl("^a[0-9]+$", v$name)][1]
      out <- rbind(out, data.frame(
        group = g, item = col_item(it),
        a  = get(a_name),
        s0 = get("ak0"), s1 = get("ak1"), s2 = get("ak2"), s3 = get("ak3"), s4 = get("ak4"),
        d1 = get("d1"), d2 = get("d2"), d3 = get("d3"), d4 = get("d4"),
        pn_a = pn(a_name), pn_s1 = pn("ak1"), pn_s2 = pn("ak2"), pn_s3 = pn("ak3"),
        stringsAsFactors = FALSE))
    }
  }
  out
}

# vcov_by_parnum(): mirt의 공분산행렬 열 이름("ak1.3" 또는 제약 시 "ak1.3.60")에서
#                   모수번호를 읽어, "모수번호 → 공분산행렬 열" 대응표를 만든다.
#   제약으로 같은 값이 된 모수들은 공분산행렬에서 하나의 열로 합쳐져 있으므로
#   여러 모수번호가 같은 열에 대응된다 (계획서 §9.2).
vcov_by_parnum <- function(model) {
  V <- mirt::vcov(model)
  if (is.null(V) || any(!is.finite(diag(V)))) return(NULL)
  map <- data.frame()
  for (j in seq_len(ncol(V))) {
    pieces  <- strsplit(colnames(V)[j], ".", fixed = TRUE)[[1]]
    parnums <- suppressWarnings(as.integer(pieces[-1]))
    parnums <- parnums[!is.na(parnums)]
    map <- rbind(map, data.frame(parnum = parnums, col = j))
  }
  vals <- mirt::mod2values(model)
  list(V = V, map = map, value = setNames(vals$value, vals$parnum))
}

# wald_linear(): 모수의 선형결합 L %*% theta + const 를 추정하고 Wald 검정한다.
#   입력: vc     - vcov_by_parnum() 결과
#         L      - 행 = 대비, 열 이름 = 모수번호(문자) 인 계수 행렬
#         const  - 상수항 벡터 (예: 간격 4 - s3 의 4)
#         r      - 귀무가설 값 (기본 0)
#         joint  - TRUE면 모든 행을 묶은 공동검정 1개, FALSE면 행별 검정
#   출력: joint = FALSE → 행별 estimate, se, z, p, ci_low, ci_high
#         joint = TRUE  → W, df(= 대비 행렬의 랭크), p, rank_ok
#   주의: 공분산행렬이 비정칙이면 공동검정을 강행하지 않고 NA (계획서 §8.4)
wald_linear <- function(vc, L, const = rep(0, nrow(L)), r = rep(0, nrow(L)),
                        joint = FALSE) {
  # 모수번호 공간의 계수를 공분산행렬 열 공간으로 옮긴다
  Lc <- matrix(0, nrow(L), ncol(vc$V))
  for (cn in colnames(L)) {
    col <- vc$map$col[vc$map$parnum == as.integer(cn)]
    if (length(col) == 1) Lc[, col] <- Lc[, col] + L[, cn]
    # col이 없으면 고정 모수(분산 0)이므로 추정값에만 반영된다
  }
  est <- as.vector(L %*% vc$value[colnames(L)]) + const
  cov_est <- Lc %*% vc$V %*% t(Lc)

  if (!joint) {
    se <- sqrt(pmax(diag(cov_est), 0))
    z  <- (est - r) / se
    return(data.frame(estimate = est, se = se, z = z,
                      p = 2 * pnorm(-abs(z)),
                      ci_low = est - qnorm(1 - ALPHA / 2) * se,
                      ci_high = est + qnorm(1 - ALPHA / 2) * se))
  }

  rank_L <- qr(Lc)$rank
  rank_C <- qr(cov_est)$rank
  if (rank_L < nrow(L) || rank_C < nrow(L)) {
    return(data.frame(W = NA, df = rank_L, p = NA, rank_ok = FALSE))
  }
  diff <- est - r
  W <- as.numeric(t(diff) %*% solve(cov_est) %*% diff)
  data.frame(W = W, df = nrow(L), p = pchisq(W, nrow(L), lower.tail = FALSE),
             rank_ok = TRUE)
}

# gap_coefficients(): 한 문항×형식의 인접 간격 Δs_k를 모수번호의 선형결합으로 표현
#   Δs = A s + b,  s = (s1, s2, s3)      (계획서 §9.2)
#     Δs1 =  s1          + 0
#     Δs2 = -s1 + s2     + 0
#     Δs3 =      -s2 + s3 + 0
#     Δs4 =           -s3 + 4
#   출력: list(L = 4×3 계수행렬(열 이름 = 모수번호), const = c(0,0,0,4))
gap_coefficients <- function(pn_s1, pn_s2, pn_s3) {
  A <- rbind(c( 1,  0,  0),
             c(-1,  1,  0),
             c( 0, -1,  1),
             c( 0,  0, -1))
  colnames(A) <- as.character(c(pn_s1, pn_s2, pn_s3))
  list(L = A, const = c(0, 0, 0, 4))
}

# combine_L(): 열 이름(모수번호)이 서로 다른 계수행렬들을 행으로 합친다.
#   같은 모수번호가 겹치면 같은 열로 합친다.
combine_L <- function(L_list, weights = rep(1, length(L_list))) {
  all_cols <- unique(unlist(lapply(L_list, colnames)))
  out <- matrix(0, nrow(L_list[[1]]), length(all_cols), dimnames = list(NULL, all_cols))
  for (i in seq_along(L_list)) {
    for (cn in colnames(L_list[[i]])) out[, cn] <- out[, cn] + weights[i] * L_list[[i]][, cn]
  }
  out
}


# =============================================================================
# 9. 적합 모형에서 자료 생성 (모수적 부트스트랩, Q3 임계값 시뮬레이션)
# =============================================================================

# simulate_from_model(): 적합한 모형의 모수로 같은 집단별 N의 자료를 만들고
#                        원 자료의 결측 위치를 그대로 적용한다 (§12.2).
#   입력: model - 단일집단 또는 다집단 mirt 모형
#         resp, group - 원 자료 (집단별 N과 결측 마스크를 가져옴)
#   출력: resp와 같은 모양의 data.frame (값 1~5)
simulate_from_model <- function(model, resp, group = NULL) {
  # simdata()가 돌려주는 범주 번호가 0부터인지 1부터인지 확인하여 1~5로 맞춘다
  to_1_based <- function(y) if (min(y, na.rm = TRUE) == 0) y + 1 else y
  sim <- resp
  sim[] <- NA
  if (is.null(group)) {
    y <- mirt::simdata(model = model, N = nrow(resp))
    sim[] <- to_1_based(y)
  } else {
    for (g in levels(group)) {
      rows <- which(group == g)
      sg <- mirt::extract.group(model, g)
      y  <- mirt::simdata(model = sg, N = length(rows))
      sim[rows, ] <- to_1_based(y)
    }
  }
  sim[is.na(resp)] <- NA
  sim
}


# =============================================================================
# 10. 응답자별 주변 로그우도 (예측 비교, §10.3)
# =============================================================================

# person_marginal_loglik(): 고정된(훈련 자료에서 추정한) 단일집단 모형으로
#   새로운 응답자 각각의 주변 로그우도 log ∫ Π_i P(x_pi | θ) φ(θ) dθ 를 계산한다.
#   검증 응답자의 θ를 점추정하지 않고 잠재분포에 대해 적분한다.
#   입력: model - 단일집단 mirt 모형, resp - 검증 응답 (1~5, NA 허용)
#   출력: 응답자별 로그우도 벡터
person_marginal_loglik <- function(model, resp, n_quad = 101) {
  theta   <- matrix(seq(-6, 6, length.out = n_quad))
  weights <- dnorm(theta[, 1]); weights <- weights / sum(weights)
  log_like <- matrix(0, nrow(resp), n_quad)
  for (j in seq_len(ncol(resp))) {
    item_obj <- mirt::extract.item(model, j)
    P <- mirt::probtrace(item_obj, theta)          # n_quad × 5
    x <- resp[[j]]
    obs <- !is.na(x)
    log_like[obs, ] <- log_like[obs, ] + t(log(P[, x[obs]]))
  }
  # 수치 안정을 위해 log-sum-exp
  m <- apply(log_like, 1, max)
  m + log(as.vector(exp(log_like - m) %*% weights))
}


# slim_fit(): 모형 객체(용량이 큼)를 빼고 검정에 필요한 요약만 남긴다.
#   문항별·형식 쌍 모형처럼 개수가 많은 모형은 이것만 저장한다.
slim_fit <- function(fit) {
  fit$model <- NULL
  fit$constraint <- NULL
  fit
}
