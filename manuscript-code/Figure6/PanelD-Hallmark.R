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
subtype_colours <- palette_colours
blank <- function(a, b) ggplot() + annotate("text", x = 0, y = 0, label = paste(a, b)) + theme_void()

# 1. 读取对应 Figure 的预计算输入 -------------------------------------
# 读取已完成统计分析的面板输入，不在绘图阶段重新拟合模型 ------
o <- load_checkpoint("Figure6_D")
q <- o$displayed
# Selection is by BH-FDR across all tested Hallmark sets, not just plotted terms. ------
if (!nrow(q)) p <- blank("No significant Hallmark sets", "BH-FDR < 0.05") else {
  q <- q[order(q$t), ]
  q$Label <- factor(gsub("_", " ", sub("^HALLMARK_", "", q$GeneSet)), levels = gsub("_", " ", sub("^HALLMARK_",
    "", q$GeneSet)))
  p <- ggplot2::ggplot(q, ggplot2::aes(t, Label, fill = Direction)) + ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_vline(xintercept = 0, colour = "#555555", linewidth = 0.4) + ggplot2::scale_fill_manual(values = c(`Higher in High-risk` = subtype_colours[2],
    `Higher in Low-risk` = subtype_colours[1])) + ggplot2::labs(x = "Moderated t value of GSVA score (High-Low)",
    y = NULL, title = "Hallmark GSVA in AD patients") + ggplot2::theme_classic(base_family = "Arial",
    base_size = 11) + ggplot2::theme(legend.position = "top", legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = 9), axis.text.y = ggplot2::element_text(size = 10,
      colour = "black"), plot.title = ggplot2::element_text(hjust = 0.5))
}
export(p, "Figure6", "PanelD_Hallmark", 10.5, 5.8)
