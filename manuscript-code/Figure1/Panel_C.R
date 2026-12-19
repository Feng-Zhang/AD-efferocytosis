# GSE188545 | Efferocytosis AUCell：AD vs HC 可视化（R）
#
# 本脚本只读取既有的 Python AUCell 输出 CSV，不会重新计算 AUCell 或进行 Harmony。
# - 统计单位：每位供体在每种细胞类型内的平均 AUCell 评分。
# - 检验：双侧 Wilcoxon 秩和检验，使用原始 P 值（不做多重检验校正）。
# - 可视化：参考 The FASEB Journal 2026 Figure 3F–G 的各细胞类型组间比较风格。
# - 输入：05_Donor_CellType_AUCell.csv，可选 03_SingleCell_AUCell_scores.csv.gz。
# - 图注：不显示“nominal”，但请在论文 Methods 中如实交代未进行多重校正。
#
# 依赖：ggplot2, dplyr, readr, tidyr
# install.packages(c("ggplot2", "dplyr", "readr", "tidyr"), repos = "https://cloud.r-project.org")
rm(list=ls());options(stringsAsFactors=FALSE)
# 0. Packages, paths and parameters ----------------------------------------
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)

# Project-relative paths (same convention as the Python notebook)
find_project_root <- function() {
  override <- Sys.getenv("AD_EFFEROCYTOSIS_ROOT", unset = "")
  start <- if (nzchar(override)) path.expand(override) else getwd()
  root <- normalizePath(start, winslash = "/", mustWork = TRUE)
  repeat {
    if (dir.exists(file.path(root, "temp-data")) &&
        dir.exists(file.path(root, "manuscript-code"))) {
      return(root)
    }
    parent <- dirname(root)
    if (nzchar(override) || identical(parent, root)) {
      stop("Cannot locate project root from ", start,
           ". Expected temp-data/ and manuscript-code/. ",
           "Set AD_EFFEROCYTOSIS_ROOT to the project directory if needed.")
    }
    root <- parent
  }
}

PROJECT_DIR <- find_project_root()
TEMP_DIR <- file.path(PROJECT_DIR, "temp-data")
FIGDIR <- file.path(PROJECT_DIR, "manuscript-code", "Figure1")
RESULT_DIR <- file.path(PROJECT_DIR, "output-results", "Figure1")
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)

cat("Project root:", PROJECT_DIR, "\n")
cat("Input directory:", TEMP_DIR, "\n")
cat("Figure directory:", FIGDIR, "\n")

DONOR_FILE <- file.path(TEMP_DIR, "05_Donor_CellType_AUCell.csv")
CELL_FILE  <- file.path(TEMP_DIR, "03_SingleCell_AUCell_scores.csv.gz")
# 统计表格写入结果目录 ------
TABLEDIR <- RESULT_DIR

MIN_CELLS_PER_DONOR_CELLTYPE <- 10L
MIN_DONORS_PER_GROUP <- 3L
N_BOOTSTRAP <- 4000L
set.seed(42)

CELLTYPE_ORDER <- c(
  "Excitatory Neurons", "Inhibitory Neurons", "Astrocytes", "Microglial",
  "Oligodendrocytes", "OPCs", "Endothelial", "Pericyte"
)
CELLTYPE_LABELS <- c(
  "Excitatory Neurons" = "Excitatory\nNeurons",
  "Inhibitory Neurons" = "Inhibitory\nNeurons",
  "Astrocytes" = "Astrocytes",
  "Microglial" = "Microglia",
  "Oligodendrocytes" = "Oligodendrocytes",
  "OPCs" = "OPCs",
  "Endothelial" = "Endothelial",
  "Pericyte" = "Pericytes"
)
GROUP_ORDER <- c("HC", "AD")
GROUP_COLORS <- c("HC" = "#4E79A7", "AD" = "#E15759")
SIGNATURES <- c("Efferocytosis_Top50", "Efferocytosis_All336")
SIGNATURE_TITLES <- c(
  "Efferocytosis_Top50" = "Efferocytosis (Top 50)",
  "Efferocytosis_All336" = "Efferocytosis (all genes)"
)

theme_set(theme_classic(base_size = 12, base_family = "sans"))

# 1. Read donor-level AUCell results (Python export 05_...csv) -------------
stopifnot(file.exists(DONOR_FILE))
donor <- read_csv(DONOR_FILE, show_col_types = FALSE)
cell_score <- read_csv(CELL_FILE, show_col_types = FALSE)
head(cell_score)
print(dim(cell_score))
print(dim(donor))

required_cols <- c("group", "sample", "CellType", "n_cells", SIGNATURES)
missing_cols <- setdiff(required_cols, names(donor))
if (length(missing_cols) > 0) {
  stop("05_Donor_CellType_AUCell.csv is missing columns: ", paste(missing_cols, collapse = ", "))
}

donor <- donor %>%
  mutate(
    group = toupper(trimws(as.character(group))),
    sample = trimws(as.character(sample)),
    CellType = trimws(as.character(CellType)),
    n_cells = as.integer(n_cells)
  ) %>%
  filter(group %in% GROUP_ORDER, CellType %in% CELLTYPE_ORDER)

if ("eligible" %in% names(donor)) {
  # Python csv writes True/False; works whether readr parsed logical or character.
  donor$eligible <- tolower(as.character(donor$eligible)) %in% c("true", "t", "1")
  donor$eligible <- donor$eligible & !is.na(donor$n_cells) &
    donor$n_cells >= MIN_CELLS_PER_DONOR_CELLTYPE
} else {
  donor$eligible <- !is.na(donor$n_cells) &
    donor$n_cells >= MIN_CELLS_PER_DONOR_CELLTYPE
}

if (anyNA(donor[, required_cols])) stop("Donor input contains missing required values")
if (anyDuplicated(donor[, c("sample", "CellType")]) > 0) {
  stop("Found duplicate sample + CellType combinations; check the donor export")
}
donor_group_check <- donor %>%
  group_by(sample) %>% summarise(n_groups = n_distinct(group), .groups = "drop")
if (any(donor_group_check$n_groups > 1L)) {
  stop("A donor appears in both HC and AD groups")
}

donor_ok <- donor %>% filter(eligible)
cat("Total unique donors:", n_distinct(donor$sample), "\n")
print(donor_ok %>% count(CellType, group) %>%
        pivot_wider(names_from = group, values_from = n, values_fill = 0))

head(donor)

# 2. Donor-level independent-sample t-test (two-sided, Welch), direct P ----
# ----------------------------------------------------------------
# 2. Donor-level independent-sample Wilcoxon (two-sided), direct P
# ----------------------------------------------------------------
stat_rows <- list()
row_idx <- 0L

for (signature in SIGNATURES) {
  for (ct in CELLTYPE_ORDER) {
    one <- donor_ok[donor_ok$CellType == ct, , drop = FALSE]
    x <- as.numeric(one[one$group == "AD", signature, drop = TRUE])
    y <- as.numeric(one[one$group == "HC", signature, drop = TRUE])
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    n_ad <- length(x)
    n_hc <- length(y)

    p <- NA_real_
    w <- NA_real_
    rank_biserial <- NA_real_
    ci_low <- NA_real_
    ci_high <- NA_real_

    if (n_ad >= MIN_DONORS_PER_GROUP && n_hc >= MIN_DONORS_PER_GROUP) {
      # Exact P with no ties (6 vs 6); otherwise use tie-aware approximation.
      have_ties <- anyDuplicated(c(x, y)) > 0
      test <- wilcox.test(
        x, y,
        alternative = "two.sided",
        exact = !have_ties,
        correct = TRUE
      )
      p <- unname(test$p.value)
      w <- unname(test$statistic)
      rank_biserial <- 2 * w / (n_ad * n_hc) - 1

      # Descriptive uncertainty for the difference in donor means.
      boot_diffs <- replicate(
        N_BOOTSTRAP,
        mean(sample(x, size = n_ad, replace = TRUE)) -
          mean(sample(y, size = n_hc, replace = TRUE))
      )
      ci <- quantile(boot_diffs, probs = c(0.025, 0.975), names = FALSE)
      ci_low <- ci[[1]]
      ci_high <- ci[[2]]
    }

    row_idx <- row_idx + 1L
    stat_rows[[row_idx]] <- data.frame(
      signature = signature, CellType = ct,
      n_AD = n_ad, n_HC = n_hc,
      mean_AD = if (n_ad > 0) mean(x) else NA_real_,
      mean_HC = if (n_hc > 0) mean(y) else NA_real_,
      median_AD = if (n_ad > 0) median(x) else NA_real_,
      median_HC = if (n_hc > 0) median(y) else NA_real_,
      delta_AD_minus_HC = if (n_ad > 0 && n_hc > 0) mean(x) - mean(y) else NA_real_,
      W = w, p_value = p, rank_biserial = rank_biserial,
      CI_low = ci_low, CI_high = ci_high
    )
  }
}

stats <- bind_rows(stat_rows)
stats$stars <- ifelse(
  is.na(stats$p_value), "NA",
  ifelse(stats$p_value < 0.0001, "****",
  ifelse(stats$p_value < 0.001, "***",
  ifelse(stats$p_value < 0.01, "**",
  ifelse(stats$p_value < 0.05, "*", "ns"))))
)
stats$p_text <- ifelse(
  is.na(stats$p_value), "NA",
  ifelse(stats$p_value < 0.001, "P < 0.001", sprintf("P = %.3f", stats$p_value))
)
stats$direction <- ifelse(
  is.na(stats$delta_AD_minus_HC), "NA",
  ifelse(stats$delta_AD_minus_HC > 0, "AD higher", "HC higher")
)

# 多重检验校正：按 signature 内 8 种细胞类型做 BH-FDR，得到 q 值
# （p.adjust method="BH"/"fdr"；小样本量下不用 Storey qvalue 包）
stats <- stats %>%
  group_by(signature) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  ungroup()
stats$q_text <- ifelse(
  is.na(stats$q_value), "NA",
  ifelse(stats$q_value < 0.001, "q < 0.001", sprintf("q = %.3f", stats$q_value))
)

cat("\n=== Efferocytosis_Top50 | p and BH q (8 cell types) ===\n")
print(stats %>%
        filter(signature == "Efferocytosis_Top50") %>%
        select(CellType, n_AD, n_HC, delta_AD_minus_HC, p_value, q_value, stars, direction))

# # 3. Prepare donor-level long table and plot annotations -------------------
# plot_donor <- donor_ok %>%
#   select(group, sample, CellType, all_of(SIGNATURES)) %>%
#   pivot_longer(cols = all_of(SIGNATURES), names_to = "signature", values_to = "AUCell") %>%
#   filter(is.finite(AUCell)) %>%
#   mutate(
#     group = factor(group, levels = GROUP_ORDER),
#     CellType = factor(CellType, levels = CELLTYPE_ORDER)
#   )

# plot_stats <- stats %>%
#   mutate(CellType = factor(CellType, levels = CELLTYPE_ORDER))

# # write_csv(plot_donor, file.path(TABLEDIR, "02_DonorLevel_PlotData.csv"))

# # 5. Same Figure 3G-style plot, but annotate exact P-value strings ---------
# for (signature in SIGNATURES) {
#   pd <- plot_donor %>% filter(.data$signature == .env$signature)
#   ss <- plot_stats %>% filter(.data$signature == .env$signature)
#   if (nrow(pd) == 0) next

#   span <- max(pd$AUCell, na.rm = TRUE) - min(pd$AUCell, na.rm = TRUE)
#   span <- max(span, max(abs(pd$AUCell), na.rm = TRUE) * 0.12, 0.0001)
#   maxima <- pd %>% group_by(CellType) %>%
#     summarise(ymax = max(AUCell), .groups = "drop")
#   label_df <- ss %>% left_join(maxima, by = "CellType") %>%
#     filter(is.finite(ymax)) %>%
#     mutate(label_y = ymax + 0.08 * span)

#   p_number <- ggplot(pd, aes(x = CellType, y = AUCell, fill = group)) +
#     geom_boxplot(width = 0.62, linewidth = 0.65, outlier.shape = NA,
#                  position = position_dodge(width = 0.76)) +
#     geom_point(aes(color = group), size = 2, alpha = 0.95,
#                position = position_jitterdodge(jitter.width = 0.10,
#                                                jitter.height = 0,
#                                                dodge.width = 0.76, seed = 42)) +
#     geom_text(data = label_df,
#               aes(x = CellType, y = label_y, label = p_text),
#               inherit.aes = FALSE, size = 3) +
#     scale_fill_manual(values = GROUP_COLORS, drop = FALSE) +
#     scale_color_manual(values = GROUP_COLORS, drop = FALSE) +
#     scale_x_discrete(labels = CELLTYPE_LABELS, drop = FALSE) +
#     scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
#     labs(title = paste0("AD vs HC | ", SIGNATURE_TITLES[[signature]]),
#          x = "Cell type", y = "Mean AUCell score per donor", fill = NULL,
#          caption = "Two-sided Wilcoxon rank-sum test; one dot represents one donor") +
#     guides(color = "none") +
#     theme(
#       legend.position = "top",
#       plot.title = element_text(face = "bold", size = 13),
#       axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1, size = 9),
#       plot.caption = element_text(size = 9, color = "grey40")
#     )

#   print(p_number)
#   # ggsave(file.path(FIGDIR, "Panel_C.pdf"),
#   #        plot = p_number, width = 14.8, height = 6.3, units = "in", device = "pdf")
#   # ggsave(file.path(RESULT_DIR, "Panel_C.png"),
#   #        plot = p_number, width = 14.8, height = 6.3, units = "in", dpi = 300)
# }
