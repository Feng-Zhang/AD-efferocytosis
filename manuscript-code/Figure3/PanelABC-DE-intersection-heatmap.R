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
input <- load_checkpoint("Figure3_ABC")
d <- input$deg
genes <- input$genes
full <- input$full
d$Change <- factor(ifelse(d$adj.P.Val < 0.05 & d$Effect > 0.25, "Up", ifelse(d$adj.P.Val < 0.05 &
  d$Effect < -0.25, "Down", "Not")), levels = c("Down", "Not", "Up"))

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(d, aes(Effect, -log10(pmax(adj.P.Val, .Machine$double.xmin)), colour = Change)) + geom_point(size = 0.45,
  alpha = 0.8) + geom_vline(xintercept = c(-0.25, 0.25), linetype = 2) + geom_hline(yintercept = -log10(0.05),
  linetype = 2) + scale_colour_manual(values = c(Down = palette_colours[1], Not = "grey80", Up = palette_colours[2])) +
  theme_bw(base_family = "Arial") + labs(x = "Log2(FC)", y = "-log10(adj.p.value)")
export(p, "Figure3", "PanelA_DE", 6, 5)
# B counts are computed, not copied from the reference PDF. ------
degs <- d$Gene[d$P.Value < 0.05 & abs(d$Effect) > 0.25]
n <- c(length(setdiff(degs, full)), length(intersect(degs, full)), length(setdiff(full, degs)))
t <- seq(0, 2 * pi, length.out = 400)
circles <- rbind(data.frame(x = 0.4 + 0.27 * cos(t), y = 0.5 + 0.27 * sin(t), Set = "DEGs"), data.frame(x = 0.68 +
  0.27 * cos(t), y = 0.5 + 0.27 * sin(t), Set = "Efferocytosis"))
p <- ggplot(circles, aes(x, y, group = Set, fill = Set)) + geom_polygon(alpha = 0.5) + scale_fill_manual(values = c(DEGs = palette_colours[2],
  Efferocytosis = palette_colours[1])) + annotate("text", x = c(0.25, 0.54, 0.82), y = 0.5, label = n,
  size = 5) + annotate("text", x = c(0.25, 0.83), y = 0.85, label = c("DEGs", "Efferocytosis"),
  colour = c(palette_colours[2], palette_colours[1]), size = 5) + coord_equal(xlim = c(0, 1.05),
  ylim = c(0.15, 0.95)) + theme_void() + theme(legend.position = "none")
export(p, "Figure3", "PanelB_intersection", 7, 5)

o <- list(e = input$native$expr_gene, m = input$native$pdata)
ord <- order(factor(o$m$Group, levels = c("Control", "AD")))
z <- t(scale(t(o$e[genes, ord, drop = FALSE])))
ann <- data.frame(Group = o$m$Group[ord], row.names = colnames(z))
h <- figure_pheatmap(z, color = colorRampPalette(c(palette_colours[1], "white", palette_colours[2]))(100),
  cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = FALSE, annotation_col = ann, annotation_colors = list(Group = c(Control = palette_colours[1],
    AD = palette_colours[2])), gaps_col = sum(ann$Group == "Control"), border_color = NA, fontsize_row = 8,
  silent = TRUE)
export(h$gtable, "Figure3", "PanelC_heatmap", 8.2, 9)
