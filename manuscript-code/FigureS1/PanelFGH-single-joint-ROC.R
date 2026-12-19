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
for (i in 1:3) {
  co <- c("Train80", "Holdout20", "GSE109887")[i]
  r <- input$evaluation[[co]]
  d <- r$single_roc
  mm <- r$single_metrics
  p <- ggplot(d, aes(FPR, TPR, colour = Model)) + geom_abline(slope = 1, intercept = 0, linetype = 2,
    colour = "grey65") + geom_path() + scale_colour_manual(values = palette_colours[1:4], labels = setNames(sprintf("%s AUC=%.3f",
    mm$Model, mm$AUC), mm$Model)) + coord_equal() + labs(x = "1 - Specificity", y = "Sensitivity",
    colour = NULL)
  export(p, "SupplementaryFigure1", paste0("Panel", LETTERS[5 + i], "_ROC"), 6, 5.5)
}
