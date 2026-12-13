# =============================================================================
# 12_figures.R
# 그림 (계획서 §14.2) — 저장된 결과표로부터 자동 생성
# -----------------------------------------------------------------------------
# 모든 그림의 공통 규칙 (functions_graph.R)
#   - 크기 15 × 19 cm, 글자 12pt(눈금 11pt) → 한글에 원래 크기로 넣으면 12pt
#   - 패널 배치: 5개 요인을 3행 × 2열에 같은 순서로, 범례는 6번째(오른쪽 아래) 칸
#   - 형식 구분: 명도가 다른 색 + 선 종류 + 점 모양 (흑백 인쇄에서도 구분)
#   - 그림 제목은 넣지 않고 한글 문서의 캡션으로 단다
#
# 그림 목록
#   fig01_scoring_U        비제약 NRM(U1): 형식별 문항 평균 채점함수 ± 문항 간 1 SD
#   fig02_scoring_C        제약 NRM(C1): 형식별 공통 채점함수와 95% CI
#   fig03_gaps_U           U1 문항 평균 인접 간격과 95% CI (기준 y = 1)
#   fig04_gaps_C           C1 공통 인접 간격과 95% CI (기준 y = 1)
#   fig05_item_gaps_box    U1 문항별 간격 분포 (상자그림)
#   fig06_item_gap_link_k  같은 문항을 형식별로 연결 (간격 k마다 한 장, 보조)
#   fig07_D_by_format      문항별 비등간성 D 분포 + C1 공통 D
#   fig08_CBD_box          U1 문항별 범주 간 변별도(CBD) 분포
#   fig09_UC_fit_diff      단일 형식 U와 C의 정보준거 차이 (C − U)
#   fig10_sparse_category  문항×형식 최소 범주 빈도 (희소 범주 진단)
#   fig11_item_tests       문항별 채점함수 차이 검정 (−log10 BH 보정 p)
# =============================================================================

log_section("그림 생성")

prep    <- readRDS(file.path(MODEL_DIR, "prep.rds"))
scoring <- readRDS(file.path(MODEL_DIR, "scoring_estimates.rds"))
gaps    <- readRDS(file.path(MODEL_DIR, "group_gap_estimates.rds"))

read_table <- function(name) read.csv(file.path(TABLE_DIR, name), fileEncoding = "UTF-8-BOM",
                                      stringsAsFactors = FALSE)

# x축에 형식을 둘 때 쓰는 짧은 한국어 이름
FORMAT_SHORT_KO <- c(L = "리커트", E = "확장형", ISF = "전체표기", ISL = "양극표기")

DODGE <- position_dodge(width = 0.45)

# 공통: 형식별 선+점+오차막대 그림 (fig01~fig04)
plot_format_lines <- function(df, x_breaks, x_labels, x_title, y_title, ref_layer) {
  ggplot(df, aes(x = x, y = y, colour = format, linetype = format, shape = format,
                 fill = format, group = format)) +
    ref_layer +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.5,
                  linetype = "solid", position = DODGE, show.legend = FALSE) +
    geom_line(linewidth = LINE_WIDTH, position = DODGE) +
    geom_point(size = POINT_SIZE, colour = "black", stroke = 0.5, position = DODGE) +
    scale_x_continuous(breaks = x_breaks, labels = x_labels) +
    scale_format() +
    facet_domains() +
    labs(x = x_title, y = y_title) +
    theme_paper() + legend_in_empty_cell()
}


# -----------------------------------------------------------------------------
# fig01, fig02: 채점함수
# -----------------------------------------------------------------------------
u <- scoring[scoring$model_type == "비제약(U1) 문항별", ]
c1 <- scoring[scoring$model_type == "제약(C1) 공통", ]

# 넓은 형식(s0~s4) → 긴 형식(범주 0~4)
s_long <- function(df) {
  out <- data.frame()
  for (k in 0:4) {
    out <- rbind(out, data.frame(domain = df$domain, format = df$format, item = df$item,
                                 category = k, s = df[[paste0("s", k)]],
                                 se = if (k %in% 1:3) df[[paste0("se_s", k)]] else 0))
  }
  out
}

# U1: 문항 평균 ± 문항 간 1 SD
su <- s_long(u)
su_mean <- aggregate(s ~ domain + format + category, data = su, FUN = mean)
su_sd   <- aggregate(s ~ domain + format + category, data = su, FUN = sd)
fig1_df <- data.frame(domain_ko = as_domain_factor(su_mean$domain),
                      format = as_format_factor(su_mean$format),
                      x = su_mean$category, y = su_mean$s,
                      lo = su_mean$s - su_sd$s, hi = su_mean$s + su_sd$s)
ref_identity <- geom_abline(intercept = 0, slope = 1, colour = REF_COLOR, linewidth = REF_WIDTH)
save_figure(plot_format_lines(fig1_df, 0:4, as.character(1:5), "응답범주",
                              "채점함수 (문항 평균 ± 1 SD)", ref_identity),
            "fig01_scoring_U")

# C1: 공통 채점함수 ± 95% CI
sc <- s_long(c1[!duplicated(c1[, c("domain", "format")]), ])
z <- qnorm(1 - ALPHA / 2)
fig2_df <- data.frame(domain_ko = as_domain_factor(sc$domain), format = as_format_factor(sc$format),
                      x = sc$category, y = sc$s, lo = sc$s - z * sc$se, hi = sc$s + z * sc$se)
save_figure(plot_format_lines(fig2_df, 0:4, as.character(1:5), "응답범주",
                              "공통 채점함수 (95% CI)", ref_identity),
            "fig02_scoring_C")


# -----------------------------------------------------------------------------
# fig03, fig04: 인접 간격 (기준 y = 1)
# -----------------------------------------------------------------------------
ref_one <- geom_hline(yintercept = 1, colour = REF_COLOR, linewidth = REF_WIDTH)
gap_plot_df <- function(model_label) {
  g <- gaps[gaps$model_type == model_label, ]
  data.frame(domain_ko = as_domain_factor(g$domain), format = as_format_factor(g$format),
             x = match(g$gap, names(GAP_LABELS_KO)), y = g$estimate, lo = g$ci_low, hi = g$ci_high)
}
# 음의 추정 간격이 잘리지 않도록 축 범위는 자료에 맞춰 자동으로 잡는다 (고정 한계 없음)
save_figure(plot_format_lines(gap_plot_df("비제약(U1) 문항 평균 간격"), 1:4, unname(GAP_LABELS_KO),
                              "인접 응답범주", "문항 평균 간격 (95% CI)", ref_one),
            "fig03_gaps_U")
save_figure(plot_format_lines(gap_plot_df("제약(C1) 공통 간격"), 1:4, unname(GAP_LABELS_KO),
                              "인접 응답범주", "공통 간격 (95% CI)", ref_one),
            "fig04_gaps_C")


# -----------------------------------------------------------------------------
# fig05, fig08: 문항별 간격·CBD 분포 (상자그림)
# -----------------------------------------------------------------------------
item_long <- function(prefix) {
  out <- data.frame()
  for (k in 1:4) {
    out <- rbind(out, data.frame(domain_ko = as_domain_factor(u$domain), format = as_format_factor(u$format),
                                 item = u$item, gap = factor(GAP_LABELS_KO[k], levels = GAP_LABELS_KO),
                                 value = u[[paste0(prefix, k)]]))
  }
  out
}
plot_box <- function(df, y_title, ref_layer = NULL) {
  ggplot(df, aes(x = gap, y = value, fill = format)) +
    ref_layer +
    geom_boxplot(colour = "black", linewidth = 0.45, outlier.size = 1.2, outlier.shape = 21,
                 outlier.fill = "white", width = 0.75, position = position_dodge(width = 0.85)) +
    scale_fill_manual(name = "응답형식", values = FORMAT_FILLS, labels = FORMAT_LABELS_KO[FORMATS],
                      drop = FALSE) +
    facet_domains() +
    labs(x = "인접 응답범주", y = y_title) +
    theme_paper() + legend_in_empty_cell() +
    theme(legend.key.width = unit(0.8, "cm"))
}
save_figure(plot_box(item_long("gap"), "문항별 간격", ref_one), "fig05_item_gaps_box")
save_figure(plot_box(item_long("CBD"), "범주 간 변별도 (CBD)"), "fig08_CBD_box")


# -----------------------------------------------------------------------------
# fig06: 같은 문항의 형식 간 연결 (간격마다 한 장)
# -----------------------------------------------------------------------------
for (k in 1:4) {
  df <- data.frame(domain_ko = as_domain_factor(u$domain), format = as_format_factor(u$format),
                   item = u$item, value = u[[paste0("gap", k)]])
  p <- ggplot(df, aes(x = format, y = value)) +
    ref_one +
    geom_line(aes(group = item), colour = "grey45", linewidth = 0.35) +
    geom_point(aes(shape = format, fill = format), size = POINT_SIZE, colour = "black", stroke = 0.5) +
    scale_x_discrete(labels = FORMAT_SHORT_KO, drop = FALSE) +
    scale_shape_manual(values = FORMAT_SHAPES, guide = "none") +
    scale_fill_manual(values = FORMAT_COLORS, guide = "none") +
    facet_domains() +
    labs(x = "응답형식", y = paste0("문항별 간격 (범주 ", GAP_LABELS_KO[k], ")")) +
    theme_paper() + no_legend()
  save_figure(p, paste0("fig06_item_gap_link_", k))
}


# -----------------------------------------------------------------------------
# fig07: 비등간성 D (문항별 분포 + C1 공통 D)
# -----------------------------------------------------------------------------
dU <- data.frame(domain_ko = as_domain_factor(u$domain), format = as_format_factor(u$format), D = u$D)
c1u <- c1[!duplicated(c1[, c("domain", "format")]), ]
dC <- data.frame(domain_ko = as_domain_factor(c1u$domain), format = as_format_factor(c1u$format),
                 D = c1u$D, kind = "제약(C1) 공통 채점함수")
p7 <- ggplot(dU, aes(x = format, y = D)) +
  geom_boxplot(aes(fill = format), colour = "black", linewidth = 0.45, width = 0.6,
               outlier.shape = 21, outlier.fill = "white", outlier.size = 1.2, show.legend = FALSE) +
  geom_point(data = dC, aes(shape = kind), size = 3.2, stroke = 1.1, colour = "black") +
  scale_fill_manual(values = FORMAT_FILLS, guide = "none") +
  scale_shape_manual(name = NULL, values = c("제약(C1) 공통 채점함수" = 4)) +
  scale_x_discrete(labels = FORMAT_SHORT_KO, drop = FALSE) +
  facet_domains() +
  labs(x = "응답형식", y = "비등간성 D (0 = 등간격)") +
  theme_paper() + legend_in_empty_cell()
save_figure(p7, "fig07_D_by_format")


# -----------------------------------------------------------------------------
# fig09: 단일 형식 U와 C의 정보준거 차이 (C − U; 음수면 C 선호)
# -----------------------------------------------------------------------------
uc <- read_table("single_group_U_vs_C.csv")
ic_long <- data.frame()
for (ic in c("AIC", "BIC", "SABIC")) {
  ic_long <- rbind(ic_long, data.frame(domain_ko = as_domain_factor(uc$domain),
                                       format = as_format_factor(uc$format),
                                       criterion = factor(ic, levels = c("AIC", "BIC", "SABIC")),
                                       diff = uc[[paste0("d", ic, "_C_minus_U")]]))
}
p9 <- ggplot(ic_long, aes(x = criterion, y = diff, fill = format)) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
  geom_col(colour = "black", linewidth = 0.35, width = 0.75, position = position_dodge(width = 0.8)) +
  scale_fill_manual(name = "응답형식", values = FORMAT_FILLS, labels = FORMAT_LABELS_KO[FORMATS],
                    drop = FALSE) +
  facet_domains() +
  labs(x = "정보준거", y = "정보준거 차이 (C − U)") +
  theme_paper() + legend_in_empty_cell() + theme(legend.key.width = unit(0.8, "cm"))
save_figure(p9, "fig09_UC_fit_diff")


# -----------------------------------------------------------------------------
# fig10: 문항×형식 최소 범주 빈도 (기준선 5, 10)
# -----------------------------------------------------------------------------
mf <- prep$min_freq
mf$domain <- prep$item_info$domain[match(mf$item, prep$item_info$item)]
mf$domain_ko <- as_domain_factor(mf$domain)
mf$format <- as_format_factor(mf$format)
# 제외 문항은 번호 뒤에 * 표시
mf$item_label <- ifelse(mf$item %in% prep$excluded_items, paste0(mf$item, "*"), as.character(mf$item))
mf$item_label <- factor(mf$item_label, levels = unique(mf$item_label[order(mf$item)]))
p10 <- ggplot(mf, aes(x = item_label, y = min_count, shape = format, fill = format)) +
  geom_hline(yintercept = SPARSE_LOW,  colour = REF_COLOR, linewidth = REF_WIDTH) +
  geom_hline(yintercept = SPARSE_VERY, colour = "grey40", linewidth = 0.6, linetype = "dashed") +
  geom_point(size = 2.2, colour = "black", stroke = 0.45, position = position_dodge(width = 0.6)) +
  scale_shape_manual(name = "응답형식", values = FORMAT_SHAPES, labels = FORMAT_LABELS_KO[FORMATS]) +
  scale_fill_manual(name = "응답형식", values = FORMAT_COLORS, labels = FORMAT_LABELS_KO[FORMATS]) +
  scale_y_sqrt() +
  facet_domains(scales = "free_x") +
  labs(x = "문항 번호 (* 분석 제외)", y = "최소 범주 빈도 (제곱근 척도)") +
  theme_paper() + legend_in_empty_cell() +
  theme(axis.text.x = element_text(size = FIG_AXIS_PT, angle = 90, vjust = 0.5, hjust = 1),
        legend.key.width = unit(0.8, "cm"))
save_figure(p10, "fig10_sparse_category")


# -----------------------------------------------------------------------------
# fig11: 문항별 채점함수 차이 검정 (BH 보정 p)
# -----------------------------------------------------------------------------
it <- read_table("item_scoring_omnibus.csv")
it$domain_ko <- as_domain_factor(it$domain)
it$item_label <- ifelse(it$included, as.character(it$item), paste0(it$item, "*"))
it$item_label <- factor(it$item_label, levels = unique(it$item_label[order(it$item)]))
it$neglogp <- ifelse(is.na(it$p_BH), 0, -log10(it$p_BH))
it$result <- factor(ifelse(it$decision == "차이 탐지", "차이 탐지", "비유의·제외·검정 불가"),
                    levels = c("차이 탐지", "비유의·제외·검정 불가"))
p11 <- ggplot(it, aes(x = item_label, y = neglogp, fill = result)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.7) +
  geom_hline(yintercept = -log10(ALPHA), colour = "black", linewidth = 0.6, linetype = "dashed") +
  scale_fill_manual(name = "판정 (BH-FDR)", values = c("차이 탐지" = "#1A1A1A",
                                                    "비유의·제외·검정 불가" = "#D9D9D9")) +
  facet_domains(scales = "free_x") +
  labs(x = "문항 번호 (* 분석 제외)", y = "\u2212log10(BH 보정 p)") +
  theme_paper() + legend_in_empty_cell() +
  theme(axis.text.x = element_text(size = FIG_AXIS_PT, angle = 90, vjust = 0.5, hjust = 1),
        legend.key.width = unit(0.8, "cm"))
save_figure(p11, "fig11_item_tests")
