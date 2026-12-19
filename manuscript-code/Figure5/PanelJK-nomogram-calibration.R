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
input <- load_checkpoint("Figure5_FK_SF1_FJ")
o <- input$model
p <- nomogram_plot(o) + labs(title = NULL, subtitle = NULL)
export(p, "Figure5", "PanelJ_nomogram", 10, 5.5)
d <- input$evaluation$Train80$calibration

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(d, aes(Predicted, Observed)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbar(aes(ymin = Low, ymax = High), width = 0.02, colour = "grey50") + geom_line(colour = palette_colours[2]) +
  geom_point(colour = palette_colours[2]) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + labs(x = "Frozen predicted probability",
  y = "Observed AD fraction")
export(p, "Figure5", "PanelK_calibration", 6, 5.5)
