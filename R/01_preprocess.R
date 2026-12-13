# =============================================================================
# 01_preprocess.R
# STEP 1. 데이터 전처리 (계획서 §2.2, §3)
# -----------------------------------------------------------------------------
# 목적 : 자료를 읽고, 형식 코드를 정리하고, 결측·범주 빈도를 확인하여
#        분석에 쓸 공통 문항(빈 범주가 없는 문항)을 정한다.
# 입력 : DATA_PATH (study1data.csv)
# 출력 : output/models/prep.rds           - 이후 단계가 쓰는 전처리 결과
#        output/tables/table01_data_summary.csv     - 표 1. 자료 특성
#        output/tables/category_frequencies.csv     - 문항×형식×범주 빈도
#        output/tables/item_min_frequency.csv       - 문항×형식 최소 빈도와 희소 표시
#        output/tables/direction_check_means.csv    - 역채점 방향 확인용 평균
# 주의 : - 결측은 대체하지 않고 NA로 둔다 (§3.1).
#        - 어느 한 형식이라도 빈 범주가 있으면 그 문항을 네 형식 모두에서 뺀다 (§3.2).
#        - 응답범주를 합치거나 가상의 응답자를 넣지 않는다.
# =============================================================================

log_section("STEP 1. 데이터 전처리")


# -----------------------------------------------------------------------------
# 1-1. 자료 읽기와 열 확인
# -----------------------------------------------------------------------------
raw <- read.csv(DATA_PATH, stringsAsFactors = FALSE, check.names = FALSE)
log_msg("자료 읽음: ", DATA_PATH, " (", nrow(raw), "행, ", ncol(raw), "열)")

needed_cols <- c(GROUP_VAR, item_col(1:60))
missing_cols <- setdiff(needed_cols, names(raw))
if (length(missing_cols) > 0) {
  stop("자료에 다음 열이 없습니다: ", paste(missing_cols, collapse = ", "))
}


# -----------------------------------------------------------------------------
# 1-2. 형식 코드 정리 (self_condition → L / E / ISF / ISL)
# -----------------------------------------------------------------------------
raw_codes <- as.character(raw[[GROUP_VAR]])
log_msg("self_condition에 저장된 값: ",
        paste(names(table(raw_codes)), table(raw_codes), sep = "=", collapse = ", "))

unknown <- setdiff(unique(raw_codes), names(FORMAT_RECODE))
if (length(unknown) > 0) {
  stop("00_settings.R의 FORMAT_RECODE에 없는 self_condition 값이 있습니다: ",
       paste(unknown, collapse = ", "),
       "\n  → 위에 출력된 실제 값을 보고 FORMAT_RECODE를 고친 뒤 다시 실행하세요.")
}

dat <- data.frame(
  row_id = seq_len(nrow(raw)),                         # 원 자료의 행 번호 (부트스트랩에서 사용)
  format = unname(FORMAT_RECODE[raw_codes]),
  raw[, item_col(1:60)],
  stringsAsFactors = FALSE, check.names = FALSE
)
dat$format <- factor(dat$format, levels = FORMATS)


# -----------------------------------------------------------------------------
# 1-3. 기본 특성 확인 (계획서의 수치와 같은지 재현 확인)
# -----------------------------------------------------------------------------
n_by_format <- table(dat$format)
log_msg("형식별 N: ", paste(names(n_by_format), n_by_format, sep = "=", collapse = ", "))
if (!all(n_by_format[names(EXPECTED_N_BY_FORMAT)] == EXPECTED_N_BY_FORMAT)) {
  log_msg("  [확인 필요] 형식별 N이 계획서(341/329/331/334)와 다릅니다.")
}

item_matrix <- as.matrix(dat[, item_col(1:60)])
n_missing <- sum(is.na(item_matrix))
log_msg("결측 셀: ", n_missing, " / ", length(item_matrix),
        sprintf(" (%.3f%%)", 100 * n_missing / length(item_matrix)))
if (n_missing != EXPECTED_N_MISSING) {
  log_msg("  [확인 필요] 결측 셀 수가 계획서(212)와 다릅니다.")
}

observed_values <- sort(unique(as.vector(item_matrix[!is.na(item_matrix)])))
log_msg("관측된 응답값: ", paste(observed_values, collapse = ", "))
if (!all(observed_values %in% 1:N_CATEGORIES)) {
  stop("1~5 이외의 응답값이 있습니다. 자료를 확인하세요.")
}

# 역채점 방향 확인 (§2.2): CSV가 이미 역채점된 방향인지 논문 부록 Table 1과 대조한다.
#   역문항(예: BFI16, BFI31)의 형식별 평균을 출력하여 부록의 역채점 방향 평균과 비교한다.
direction_check <- data.frame()
for (it in 1:60) {
  for (f in FORMATS) {
    x <- dat[[item_col(it)]][dat$format == f]
    direction_check <- rbind(direction_check, data.frame(
      item = it, reverse_keyed_original = it %in% REVERSE_KEYED_ITEMS,
      format = f, mean = mean(x, na.rm = TRUE)))
  }
}
save_table(direction_check, "direction_check_means.csv")
log_msg("역채점 방향 확인용 평균 (BFI16, BFI31) → 논문 부록 Table 1과 대조할 것:")
for (it in c(16, 31)) {
  m <- direction_check$mean[direction_check$item == it]
  log_msg(sprintf("  BFI%d: %s", it, paste(sprintf("%s=%.2f", FORMATS, m), collapse = ", ")))
}


# -----------------------------------------------------------------------------
# 1-4. 문항 × 형식 × 범주 빈도 (§3.2)
# -----------------------------------------------------------------------------
freq_long <- data.frame()
for (it in 1:60) {
  for (f in FORMATS) {
    x <- dat[[item_col(it)]][dat$format == f]
    counts <- table(factor(x, levels = 1:N_CATEGORIES))
    freq_long <- rbind(freq_long, data.frame(
      item = it, format = f, category = 1:N_CATEGORIES, count = as.integer(counts)))
  }
}
save_table(freq_long, "category_frequencies.csv")

# 문항 × 형식의 최소 빈도와 희소 상태 표시
#   0       : 빈 범주
#   1~4     : 매우 희소
#   5~9     : 희소
#   10 이상 : 충분
min_freq <- aggregate(count ~ item + format, data = freq_long, FUN = min)
names(min_freq)[names(min_freq) == "count"] <- "min_count"
min_freq$sparsity <- cut(min_freq$min_count,
                         breaks = c(-Inf, 0, SPARSE_VERY - 1, SPARSE_LOW - 1, Inf),
                         labels = c("빈 범주", "매우 희소", "희소", "충분"))
min_freq <- min_freq[order(min_freq$item, match(min_freq$format, FORMATS)), ]
save_table(min_freq, "item_min_frequency.csv")

log_msg("문항-형식 조합 240개 중 최소 빈도 0: ", sum(min_freq$min_count == 0),
        ", 5 미만: ", sum(min_freq$min_count < SPARSE_VERY),
        ", 10 미만: ", sum(min_freq$min_count < SPARSE_LOW))


# -----------------------------------------------------------------------------
# 1-5. 공통 분석 문항 정하기
# -----------------------------------------------------------------------------
# 규칙: 네 형식 중 하나라도 빈 범주(최소 빈도 0)가 있으면 그 문항을 분석에서 뺀다.
item_overall_min <- aggregate(min_count ~ item, data = min_freq, FUN = min)
excluded_items <- item_overall_min$item[item_overall_min$min_count == 0]
freq5_items    <- item_overall_min$item[item_overall_min$min_count >= SPARSE_VERY]

log_msg("빈 범주로 제외되는 문항: ", collapse_items(excluded_items))
if (!setequal(excluded_items, EXPECTED_EXCLUDED_ITEMS)) {
  log_msg("  [확인 필요] 계획서의 예상 제외 문항(", collapse_items(EXPECTED_EXCLUDED_ITEMS),
          ")과 다릅니다. 자료에서 계산한 목록을 사용합니다.")
}

item_info <- make_item_info()
item_info$included <- !(item_info$item %in% excluded_items)
item_info$exclusion_reason <- ""
for (it in excluded_items) {
  empty_formats <- min_freq$format[min_freq$item == it & min_freq$min_count == 0]
  item_info$exclusion_reason[item_info$item == it] <-
    paste0("빈 범주 (", paste(empty_formats, collapse = ", "), ")")
}
item_info$all_formats_min5 <- item_info$item %in% freq5_items

# 영역별 분석 문항 목록 (원래 BFI-2 번호, 오름차순)
analysis_items <- list()
freq5_analysis_items <- list()
for (dom in DOMAINS) {
  dom_items <- item_info$item[item_info$domain == dom]
  analysis_items[[dom]]       <- sort(dom_items[item_info$included[match(dom_items, item_info$item)]])
  freq5_analysis_items[[dom]] <- sort(intersect(dom_items, freq5_items))
  log_msg(sprintf("  %s: 원래 12, 제외 %s → 주 분석 J = %d (최소 빈도 5 이상 J = %d)",
                  DOMAIN_LABELS_KO[[dom]],
                  collapse_items(setdiff(dom_items, analysis_items[[dom]])),
                  length(analysis_items[[dom]]), length(freq5_analysis_items[[dom]])))
}
if (sum(lengths(analysis_items)) != N_PLANNED_ITEM_TESTS) {
  log_msg("  [확인 필요] 공통 분석 문항 수(", sum(lengths(analysis_items)),
          ")가 계획 검정 수 N_PLANNED_ITEM_TESTS(", N_PLANNED_ITEM_TESTS, ")와 다릅니다.",
          " 보정 계열 크기는 계획 값을 유지합니다.")
}


# -----------------------------------------------------------------------------
# 1-6. 표 1. 자료 특성 (요인 × 형식)
# -----------------------------------------------------------------------------
table01 <- data.frame()
for (dom in DOMAINS) {
  items <- analysis_items[[dom]]
  dd <- make_domain_data(dat, items)
  for (f in FORMATS) {
    in_f <- dd$group == f
    mf <- min_freq[min_freq$item %in% items & min_freq$format == f, ]
    table01 <- rbind(table01, data.frame(
      domain = DOMAIN_LABELS_KO[[dom]], format = f,
      N_total = sum(dat$format == f),
      N_analyzed = sum(in_f),
      N_all_missing_dropped = sum(dat$format == f) - sum(in_f),
      J = length(items),
      missing_cells = sum(is.na(dd$resp[in_f, ])),
      n_items_min_lt5 = sum(mf$min_count < SPARSE_VERY),
      n_items_min_lt10 = sum(mf$min_count < SPARSE_LOW),
      smallest_min_count = min(mf$min_count),
      excluded_items = collapse_items(setdiff(unlist(FACET_ITEMS[[dom]]), items)),
      stringsAsFactors = FALSE))
  }
}
save_table(table01, "table01_data_summary.csv")


# -----------------------------------------------------------------------------
# 1-7. 저장
# -----------------------------------------------------------------------------
prep <- list(
  dat                  = dat,                 # 전처리된 전체 자료 (row_id, format, 문항 60개)
  item_info            = item_info,           # 60문항 정보 (영역, 하위요인, 포함 여부, 제외 사유)
  analysis_items       = analysis_items,      # 영역별 주 분석 문항
  freq5_analysis_items = freq5_analysis_items,# 영역별 최소 빈도 5 이상 문항 (민감도)
  excluded_items       = excluded_items,
  freq_long            = freq_long,
  min_freq             = min_freq
)
saveRDS(prep, file.path(MODEL_DIR, "prep.rds"))
log_msg("전처리 결과 저장: ", file.path(MODEL_DIR, "prep.rds"))
