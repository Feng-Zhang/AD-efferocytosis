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
input <- load_checkpoint("Figure6_EFG")
q <- input$estimate
t <- input$estimate_test
subtype_colours <- palette_colours
span <- max(diff(range(q$ImmuneScore)), 1)
ptext <- if (is.finite(t$P)) paste0("Wilcoxon P = ", format.pval(t$P, digits = 3, eps = 1e-04)) else "Wilcoxon P not estimable"
pd <- ggplot2::ggplot(q, ggplot2::aes(Risk, ImmuneScore, fill = Risk)) + ggplot2::geom_violin(trim = TRUE,
  alpha = 0.3, color = "grey20", linewidth = 0.6) + ggplot2::geom_boxplot(width = 0.38, notch = TRUE,
  outlier.shape = NA, alpha = 0.55, linewidth = 0.55) + ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.09,
  seed = setting_seed), shape = 21, size = 1.6, alpha = 0.6, color = "grey20") + ggplot2::annotate("text",
  x = 1.5, y = max(q$ImmuneScore) + span * 0.12, label = ptext, family = "Arial", size = 4) + ggplot2::scale_fill_manual(values = c(Low = subtype_colours[1],
  High = subtype_colours[2])) + ggplot2::labs(x = NULL, y = "ESTIMATE ImmuneScore", title = "AD: High versus Low riskScore",
  caption = "Exploratory transcriptomic score in brain tissue; not cell fractions or IC50.") +
  ggplot2::theme_classic(base_family = "Arial", base_size = 12) + ggplot2::theme(legend.position = "none",
  plot.caption = ggplot2::element_text(size = 8))
pd <- pd + ggplot2::labs(title = NULL, caption = NULL)
export(pd, "Figure6", "PanelF_ESTIMATE", 6, 6)
