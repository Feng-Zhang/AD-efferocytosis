rm(list=ls());options(stringsAsFactors=FALSE)
# 0. 设置工作路径 --------------------------------------------------------
# 本脚本只使用 scripts 生成的检查点绘图，不在绘图阶段重新训练/检验。
## 自动识别当前 .Rproj、传入的项目路径或 Rscript 的位置。
if (!requireNamespace("rprojroot", quietly = TRUE)) stop("Install rprojroot first.")
a <- commandArgs(TRUE)
f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
start <- if (length(a) && dir.exists(a[1])) a[1] else if (length(f)) dirname(sub("^--file=", "",
  f[1])) else getwd()
project_dir <- rprojroot::find_rstudio_root_file(path = start)
source(file.path(project_dir, "bin", "init.R"))
source(file.path(bin_dir, "Figure-Init.R"))

# 1. 读取对应 Figure 的预计算输入 -------------------------------------
# 读取已完成统计分析的面板输入，不在绘图阶段重新拟合模型 ------
input <- load_checkpoint("Figure6_ABC")
m <- input$meta
e <- input$e
zz <- input$z
zz_plot <- zz
zz_plot[] <- pmax(-3, pmin(3, zz))
stats <- input$tests
rowcl <- input$rowcl
geneorder <- rownames(zz)[rowcl$order]
subtype_colours <- palette_colours
ann <- data.frame(Gender = m$Sex, Age = m$AgeGroup, risk = m$Risk, riskScore = m$riskScore, row.names = m$Sample)
ac <- list(Gender = c(Female = subtype_colours[5], Male = subtype_colours[4], Unknown = subtype_colours[8]),
  Age = c(`<=80` = subtype_colours[3], `>80` = subtype_colours[6], Unknown = subtype_colours[8]),
  risk = c(Low = subtype_colours[1], High = subtype_colours[2]), riskScore = colorRampPalette(c(subtype_colours[1],
    "white", subtype_colours[2]))(100))
ar <- data.frame(change = stats$Change, row.names = stats$Gene)
ac$change <- c(Up = subtype_colours[2], ns = subtype_colours[8], Down = subtype_colours[1])
scratch <- tempfile(fileext = ".png")
ragg::agg_png(scratch, width = 1600, height = 900, res = 100)
h <- tryCatch(figure_pheatmap(zz_plot, color = colorRampPalette(c(subtype_colours[1], "white", subtype_colours[2]))(100),
  breaks = seq(-3, 3, length.out = 101), cluster_rows = rowcl, cluster_cols = input$colcl, annotation_col = ann,
  annotation_row = ar, annotation_colors = ac, show_colnames = FALSE, show_rownames = TRUE, border_color = NA,
  fontfamily = "Arial", fontsize = 9, main = "", silent = TRUE), finally = {
  grDevices::dev.off()
  unlink(scratch)
})
# Expression distributions on the original normalized expression scale, not row Z-scores. ------
long <- data.frame(Sample = rep(m$Sample, each = length(setting_genes)), Gene = rep(setting_genes,
  nrow(m)), Expression = as.vector(e), Risk = rep(m$Risk, each = length(setting_genes)))
long$Gene <- factor(long$Gene, levels = rev(geneorder))
stats$Gene <- factor(stats$Gene, levels = rev(geneorder))
span <- diff(range(long$Expression))
if (span == 0) span <- 1
stats$pos <- max(long$Expression) + span * 0.1

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot2::ggplot(long, ggplot2::aes(x = Gene, y = Expression, fill = Risk, color = Risk)) + ggplot2::geom_violin(position = ggplot2::position_dodge(0.8),
  width = 0.8, trim = FALSE, alpha = 0.18, linewidth = 0.5) + ggplot2::geom_boxplot(position = ggplot2::position_dodge(0.8),
  width = 0.16, outlier.size = 0.7, linewidth = 0.4) + ggplot2::geom_text(data = stats, ggplot2::aes(x = Gene,
  y = pos, label = Label), inherit.aes = FALSE, family = "Arial", size = 4, color = "black") +
  ggplot2::scale_fill_manual(values = c(Low = subtype_colours[1], High = subtype_colours[2])) +
  ggplot2::scale_color_manual(values = c(Low = subtype_colours[1], High = subtype_colours[2])) +
  ggplot2::coord_flip() + ggplot2::labs(x = NULL, y = "Normalized expression (original scale)",
  title = "High versus Low", caption = "Stars: BH-adjusted Wilcoxon P; descriptive comparisons of score-defining genes") +
  ggplot2::theme_bw(base_family = "Arial", base_size = 11) + ggplot2::theme(panel.grid = ggplot2::element_blank(),
  legend.position = "top", plot.caption = ggplot2::element_text(size = 8))
# Export the heatmap and original-scale expression as separate A/B panels. ------
export(h$gtable, "Figure6", "PanelA_heatmap", 9, 6.2)
p <- p + ggplot2::labs(title = NULL, caption = NULL)
export(p, "Figure6", "PanelB_expression", 7, 5.4)
