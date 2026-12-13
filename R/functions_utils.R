# =============================================================================
# functions_utils.R
# 여러 단계에서 공통으로 쓰는 작은 도구 함수들
#   - 로그 기록
#   - 결과 캐시(저장한 결과 재사용)
#   - 문항 번호 ↔ 열 이름 변환
#   - 다중검정 보정
#   - CSV 저장
# =============================================================================


# -----------------------------------------------------------------------------
# 로그 기록
# -----------------------------------------------------------------------------
# log_msg(): 화면에 출력하고 동시에 analysis_log.txt에 덧붙여 기록한다.
#   입력: ... (paste0로 이어 붙일 문자열들)
#   출력: 없음 (부수효과로 로그 파일에 기록)
log_msg <- function(...) {
  msg  <- paste0(...)
  line <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", msg)
  cat(line, "\n")
  cat(line, "\n", file = LOG_PATH, append = TRUE)
}

# log_section(): 단계 제목을 눈에 띄게 기록한다.
log_section <- function(title) {
  bar <- strrep("=", 70)
  log_msg(bar)
  log_msg(title)
  log_msg(bar)
}


# -----------------------------------------------------------------------------
# 출력 폴더 만들기
# -----------------------------------------------------------------------------
make_output_dirs <- function() {
  for (d in c(OUTPUT_DIR, TABLE_DIR, FIGURE_DIR, MODEL_DIR)) {
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
  }
}


# -----------------------------------------------------------------------------
# 결과 캐시
# -----------------------------------------------------------------------------
# 오래 걸리는 계산(모형 적합)을 RDS로 저장해 두고, 다시 실행할 때 재사용한다.
# 단, "자료 파일 + 설정"이 바뀌면 이전 결과를 쓰면 안 되므로,
# 그 둘로 만든 지문(fingerprint)을 함께 저장하고 일치할 때만 재사용한다.

# analysis_fingerprint(): 자료 파일의 MD5와 추정 관련 설정의 MD5를 이어 붙인 문자열
analysis_fingerprint <- function(extra = NULL) {
  data_md5 <- unname(tools::md5sum(DATA_PATH))
  settings <- list(RUN_MODE, EST_MAIN, N_RANDOM_STARTS_FOLLOWUP,
                   START_JITTER_SD, START_A_RANGE, SEED, FORMATS, FORMAT_RECODE,
                   FACET_ITEMS, extra)
  tmp <- tempfile()
  saveRDS(settings, tmp)
  settings_md5 <- unname(tools::md5sum(tmp))
  unlink(tmp)
  paste(data_md5, settings_md5, sep = "_")
}

# run_cached(): name 이름으로 저장된 결과가 있고 지문이 같으면 불러오고,
#               아니면 expr을 실행하여 저장한다.
#   입력: name  - 캐시 파일 이름 (MODEL_DIR/name.rds)
#         expr  - 실행할 R 코드 (중괄호 블록)
#         extra - 지문에 추가로 반영할 객체 (예: 문항 목록)
#   출력: expr의 결과
run_cached <- function(name, expr, extra = NULL) {
  path <- file.path(MODEL_DIR, paste0(name, ".rds"))
  key  <- analysis_fingerprint(extra)

  if (USE_CACHE && file.exists(path)) {
    saved <- readRDS(path)
    if (identical(saved$key, key)) {
      log_msg("  [캐시 사용] ", name)
      return(saved$value)
    }
    log_msg("  [캐시 무시] 자료 또는 설정이 바뀌어 다시 계산: ", name)
  }

  value <- expr   # 여기서 실제 계산이 일어난다 (지연 평가)
  saveRDS(list(key = key, value = value, created = Sys.time()), path)
  value
}


# update_cached(): 이미 저장된 결과를 고쳐 다시 저장한다 (예: 05 단계에서 U1이 개선된 경우).
#   extra는 처음 run_cached()에 준 것과 같아야 지문이 일치한다.
update_cached <- function(name, value, extra = NULL) {
  path <- file.path(MODEL_DIR, paste0(name, ".rds"))
  saveRDS(list(key = analysis_fingerprint(extra), value = value, created = Sys.time()), path)
  log_msg("  [캐시 갱신] ", name)
}

# load_cached(): 저장된 결과의 값만 불러온다 (지문 확인 없이; 앞 단계가 방금 만든 결과용)
load_cached <- function(name) {
  path <- file.path(MODEL_DIR, paste0(name, ".rds"))
  if (!file.exists(path)) stop("저장된 결과가 없습니다: ", path, " → 앞 단계를 먼저 실행하세요.")
  readRDS(path)$value
}


# -----------------------------------------------------------------------------
# 문항 번호 ↔ 열 이름
# -----------------------------------------------------------------------------
# item_col(16)   → "self_BFI_16"
# col_item("self_BFI_16") → 16
item_col <- function(item_numbers) paste0(ITEM_PREFIX, item_numbers)
col_item <- function(col_names)   as.integer(sub(ITEM_PREFIX, "", col_names, fixed = TRUE))

# 모든 60문항의 기본 정보표 (영역, 하위요인, 역문항 여부)
make_item_info <- function() {
  rows <- list()
  for (dom in DOMAINS) {
    for (facet in names(FACET_ITEMS[[dom]])) {
      for (it in FACET_ITEMS[[dom]][[facet]]) {
        rows[[length(rows) + 1]] <- data.frame(
          item       = it,
          domain     = dom,
          domain_ko  = DOMAIN_LABELS_KO[[dom]],
          facet      = facet,
          facet_ko   = FACET_LABELS_KO[[facet]],
          reverse_keyed_original = it %in% REVERSE_KEYED_ITEMS,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  info <- do.call(rbind, rows)
  info <- info[order(info$item), ]

  # 문항 내용 파일이 있으면 붙인다
  info$item_text <- paste0("BFI-2 ", info$item, "번")
  if (file.exists(ITEM_TEXT_PATH)) {
    txt <- read.csv(ITEM_TEXT_PATH, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    matched <- match(info$item, txt$item)
    info$item_text[!is.na(matched)] <- txt$item_text[matched[!is.na(matched)]]
  }
  rownames(info) <- NULL
  info
}


# -----------------------------------------------------------------------------
# 다중검정 보정
# -----------------------------------------------------------------------------
# adjust_p(): 계획된 전체 검정 수(n_planned)를 유지한 채 보정한다.
#   - 실패/검정 불가(NA)인 검정을 계열에서 빼면 보정이 약해지므로,
#     p.adjust()의 n 인자에 "계획한 검정 수"를 명시한다.
#   - NA인 검정의 보정 p는 NA로 남는다.
#   입력: p - p값 벡터(NA 허용), method - "holm" 또는 "BH", n_planned - 계열 크기
#   출력: 보정된 p값 벡터 (입력과 같은 길이)
adjust_p <- function(p, method, n_planned = length(p)) {
  out <- rep(NA_real_, length(p))
  ok  <- !is.na(p)
  if (sum(ok) == 0) return(out)
  if (n_planned < sum(ok)) {
    stop("계획 검정 수(n_planned)가 실제 유효 검정 수보다 작습니다: ",
         n_planned, " < ", sum(ok))
  }
  out[ok] <- p.adjust(p[ok], method = method, n = n_planned)
  out
}


# -----------------------------------------------------------------------------
# CSV 저장 (한글이 엑셀에서 깨지지 않도록 UTF-8 BOM 포함)
# -----------------------------------------------------------------------------
save_table <- function(df, file_name) {
  path <- file.path(TABLE_DIR, file_name)
  readr::write_excel_csv(df, path, na = "NA")
  log_msg("  [표 저장] ", path, " (", nrow(df), "행)")
  invisible(path)
}

# 형식 쌍 이름: c("ISF","ISL") → "ISF–ISL"
pair_name <- function(pair) paste(pair, collapse = "–")

# 숫자 벡터를 "1, 16, 31" 같은 문자열로 (비어 있으면 "없음")
collapse_items <- function(x) {
  x <- sort(unique(x))
  if (length(x) == 0) return("없음")
  paste(x, collapse = ", ")
}
