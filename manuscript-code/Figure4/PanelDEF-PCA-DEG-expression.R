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
input <- load_checkpoint("Figure4_DEF")
p <- pca_ellipse_plot(input$pca, input$variance, 0.68) + labs(caption = NULL)
export(p, "Figure4", "PanelD_PCA", 7, 6)
d <- input$deg
d$Y <- -log10(pmax(d$adj.P.Val, .Machine$double.xmin))

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(d, aes(Effect, Y, colour = Direction)) + geom_point(alpha = 0.6, size = 0.8) + geom_vline(xintercept = c(-0.5,
  0.5), linetype = 2) + geom_hline(yintercept = -log10(0.05), linetype = 2) + scale_colour_manual(values = c(Down = palette_colours[1],
  Not = "grey75", Up = palette_colours[2])) + labs(x = "Expression difference (C2-C1)", y = "-log10(adj. p)") +
  theme_bw(base_family = setting_font)
export(p, "Figure4", "PanelE_volcano", 6, 5)
d <- input$boxes$long
t <- input$boxes$tests
t$Y <- max(d$Value) + 0.09 * diff(range(d$Value))
p <- ggplot(d, aes(Feature, Value, fill = Subtype)) + geom_boxplot(position = position_dodge(0.75),
  width = 0.65, outlier.size = 0.7) + geom_text(data = t, aes(Feature, Y, label = Stars), inherit.aes = FALSE,
  family = setting_font) + scale_fill_manual(values = subtype_colours) + labs(x = NULL, y = "Gene expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
export(p, "Figure4", "PanelF_hub12_expression", 12, 5.5)
