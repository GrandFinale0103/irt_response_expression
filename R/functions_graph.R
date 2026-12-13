# =============================================================================
# functions_graph.R
# 모든 그림이 같은 모양을 갖도록 하는 공통 그래프 설정
# -----------------------------------------------------------------------------
# [요구사항과 구현]
# 1) 한글 문서에 넣었을 때 글자가 약 12pt
#    → 그림을 문서 본문 폭(15cm)으로 저장하고 글자 크기를 pt로 지정한다.
#      한글에서 그림을 "원래 크기"로 넣으면 12pt로 보인다.
# 2) 한국어 라벨 (Bias, RMSE, theta, AIC, BIC, D, CBD처럼 바꾸기 어려운 것 제외)
# 3) 모든 그림의 패널 배치 통일
#    → 5개 성격 요인을 항상 "3행 × 2열" 격자에 같은 순서로 배치한다.
#        [외향성      ] [친화성        ]
#        [성실성      ] [부정적 정서성 ]
#        [개방성      ] [  범례 자리   ]
#      범례는 비어 있는 6번째 칸에 넣는다.
# 4) 흑백 인쇄에서도 형식이 구분되도록
#    → 네 형식의 색은 명도(L*)가 9, 42, 63, 81로 크게 다르다.
#    → 선 종류(실선/점선/1점쇄선/긴 파선)와 점 모양(원/삼각형/사각형/마름모)을
#      색과 함께 바꾼다. 색이 없어도 선과 점 모양만으로 구분된다.
#    → 면(상자그림 등)은 명도가 다른 채우기 색 + 검은 테두리를 쓴다.
#    → 등간격 기준선은 형식 선과 겹치지 않도록 굵고 옅은 회색 실선으로 그린다.
# =============================================================================

library(ggplot2)


# -----------------------------------------------------------------------------
# 1. 글꼴 고르기
# -----------------------------------------------------------------------------
# choose_korean_font(): FIG_FONT_CANDIDATES 중 컴퓨터에 설치된 첫 글꼴 이름을 돌려준다.
choose_korean_font <- function() {
  installed <- unique(systemfonts::system_fonts()$family)
  for (f in FIG_FONT_CANDIDATES) {
    if (f %in% installed) return(f)
  }
  warning("한글 글꼴을 찾지 못했습니다. FIG_FONT_CANDIDATES에 설치된 글꼴 이름을 추가하세요.")
  "sans"
}
FIG_FONT <- choose_korean_font()


# -----------------------------------------------------------------------------
# 2. 형식별 시각 부호 (색, 선, 점)
# -----------------------------------------------------------------------------
# 선과 점에 쓰는 색: 명도 차이가 커서 흑백으로 바꿔도 구분된다.
#   L   #1A1A1A  거의 검정   (L* ≈  9)
#   E   #2166AC  짙은 파랑   (L* ≈ 42)
#   ISF #E08214  주황        (L* ≈ 63)
#   ISL #A6D96A  연두        (L* ≈ 81)
FORMAT_COLORS <- c(L = "#1A1A1A", E = "#2166AC", ISF = "#E08214", ISL = "#A6D96A")

# 면(상자그림, 막대)에 쓰는 채우기 색: 검은 테두리·중앙선이 보이도록 조금 더 밝게
#   L* ≈ 37, 56, 74, 92
FORMAT_FILLS  <- c(L = "#585858", E = "#5E8FCC", ISF = "#F4A259", ISL = "#DDF2C6")

# 선 종류: 실선 / 점선 / 1점쇄선 / 긴 파선
#   가장 밝은 ISL에는 잉크가 많은 긴 파선을, 짙은 E에 점선을 배정하여
#   흑백에서도 선이 흐려지지 않게 했다.
FORMAT_LINETYPES <- c(L = "solid", E = "dotted", ISF = "dotdash", ISL = "longdash")

# 점 모양: 채울 수 있는 모양(21~24)을 쓰고 테두리는 검정 → 밝은 색 점도 잘 보인다.
FORMAT_SHAPES <- c(L = 21, E = 24, ISF = 22, ISL = 23)

# 정보준거 등 형식이 아닌 범주를 구분할 때 쓰는 회색조 부호
GRAY_FILLS     <- c("#1A1A1A", "#7F7F7F", "#D9D9D9")
GRAY_LINETYPES <- c("solid", "dashed", "dotted")

LINE_WIDTH  <- 0.8    # 형식별 선 굵기(mm)
POINT_SIZE  <- 2.6    # 점 크기
REF_COLOR   <- "grey70"
REF_WIDTH   <- 1.6    # 기준선은 굵고 옅게


# -----------------------------------------------------------------------------
# 3. 형식·요인을 factor로 (순서 고정)
# -----------------------------------------------------------------------------
as_format_factor <- function(x) factor(x, levels = FORMATS)
as_domain_factor <- function(x) {
  # 영역 코드(E, A, …)나 한국어 이름 모두 받아서 한국어 이름 factor로 만든다
  ko <- ifelse(x %in% names(DOMAIN_LABELS_KO), DOMAIN_LABELS_KO[x], x)
  factor(ko, levels = unname(DOMAIN_LABELS_KO))
}


# -----------------------------------------------------------------------------
# 4. ggplot 척도: 형식 범례 (색 + 선 + 점을 한 범례로 합침)
# -----------------------------------------------------------------------------
# 같은 name과 labels를 주면 ggplot이 색·선·점 범례를 하나로 합친다.
scale_format <- function(use_fill_for_points = TRUE) {
  labs_ko <- FORMAT_LABELS_KO[FORMATS]
  list(
    scale_colour_manual(name = "응답형식", values = FORMAT_COLORS, labels = labs_ko,
                        drop = FALSE),
    scale_linetype_manual(name = "응답형식", values = FORMAT_LINETYPES, labels = labs_ko,
                          drop = FALSE),
    scale_shape_manual(name = "응답형식", values = FORMAT_SHAPES, labels = labs_ko,
                       drop = FALSE),
    scale_fill_manual(name = "응답형식",
                      values = if (use_fill_for_points) FORMAT_COLORS else FORMAT_FILLS,
                      labels = labs_ko, drop = FALSE)
  )
}


# -----------------------------------------------------------------------------
# 5. 공통 테마
# -----------------------------------------------------------------------------
# theme_paper(): 모든 그림에 같은 글자 크기·격자·여백을 적용한다.
#   - 축 제목, 패널 제목, 범례: FIG_BASE_PT (12pt)
#   - 눈금 숫자: FIG_AXIS_PT (11pt)
#   - 그림 제목은 넣지 않는다 (한글 문서의 캡션으로 단다)
theme_paper <- function() {
  theme_bw(base_size = FIG_BASE_PT, base_family = FIG_FONT) +
    theme(
      text              = element_text(size = FIG_BASE_PT, colour = "black"),
      axis.title        = element_text(size = FIG_BASE_PT),
      axis.text         = element_text(size = FIG_AXIS_PT, colour = "black"),
      strip.text        = element_text(size = FIG_BASE_PT, face = "bold",
                                       margin = margin(3, 3, 3, 3)),
      strip.background  = element_rect(fill = "grey92", colour = "black", linewidth = 0.4),
      legend.title      = element_text(size = FIG_BASE_PT, face = "bold"),
      legend.text       = element_text(size = FIG_BASE_PT),
      legend.key.width  = unit(1.6, "cm"),     # 선 종류가 보이도록 범례 기호를 넓게
      legend.key.height = unit(0.55, "cm"),
      legend.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "grey88", linewidth = 0.3),
      panel.border      = element_rect(colour = "black", linewidth = 0.5),
      panel.spacing     = unit(0.45, "cm"),
      plot.margin       = margin(4, 6, 4, 4)
    )
}


# -----------------------------------------------------------------------------
# 6. 표준 패널 배치 (5개 요인 → 3행 × 2열, 6번째 칸에 범례)
# -----------------------------------------------------------------------------
# facet_domains(): 모든 그림에서 같은 배치를 쓰기 위한 facet 설정
#   입력 자료에 domain_ko 열(as_domain_factor()로 만든 factor)이 있어야 한다.
facet_domains <- function(scales = "fixed") {
  facet_wrap(~ domain_ko, ncol = 2, nrow = 3, scales = scales, drop = FALSE)
}

# legend_in_empty_cell(): 범례를 비어 있는 오른쪽 아래 칸(6번째 칸)에 넣는다.
#   좌표는 패널 영역 기준 (가로 0~1, 세로 0~1). 오른쪽 열 가운데 = 0.75,
#   맨 아래 행 가운데 ≈ 1/6.
legend_in_empty_cell <- function() {
  theme(legend.position = "inside",
        legend.position.inside = c(0.76, 0.155),
        legend.justification.inside = c(0.5, 0.5))
}

# no_legend(): 범례가 필요 없는 그림 (6번째 칸은 비워 둠)
no_legend <- function() theme(legend.position = "none")


# -----------------------------------------------------------------------------
# 7. 저장
# -----------------------------------------------------------------------------
# save_figure(): PNG(600 dpi)와 PDF를 실제 문서 크기로 저장한다.
#   입력: plot - ggplot 객체, name - 파일 이름(확장자 없이)
#         width_cm, height_cm - 저장 크기 (기본: 15 × 19 cm)
#   한글에 넣는 법: [입력 → 그림] 후 그림 속성에서 너비가 15cm인지 확인.
#                  크기를 줄이거나 늘리면 글자 크기도 같은 비율로 바뀐다.
save_figure <- function(plot, name, width_cm = FIG_WIDTH_CM, height_cm = FIG_HEIGHT_CM) {
  png_path <- file.path(FIGURE_DIR, paste0(name, ".png"))
  ragg::agg_png(png_path, width = width_cm, height = height_cm, units = "cm",
                res = FIG_DPI, background = "white")
  print(plot)
  grDevices::dev.off()

  if (FIG_SAVE_PDF && capabilities("cairo")) {
    pdf_path <- file.path(FIGURE_DIR, paste0(name, ".pdf"))
    grDevices::cairo_pdf(pdf_path, width = width_cm / 2.54, height = height_cm / 2.54,
                         family = FIG_FONT)
    print(plot)
    grDevices::dev.off()
  }
  log_msg("  [그림 저장] ", png_path)
  invisible(png_path)
}

# 인접 범주 간격의 한국어 축 이름: 응답 1–2, 2–3, 3–4, 4–5
GAP_LABELS_KO <- c(gap1 = "1–2", gap2 = "2–3", gap3 = "3–4", gap4 = "4–5")
