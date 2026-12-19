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
  # i =1
  co <- c("Train80", "Holdout20", "GSE109887")[i]
  r <- input$evaluation[[co]]
  d <- r$roc  # 该队列上五模型的 ROC 曲线点（含 FPR、TPR、Model）
  mm <- r$metrics  # 该队列上各模型的 AUC 及可选 95% CI
  models <- c("GBM", "KNN", "Logistic", "RF", "SVM")  # 图例与配色的固定模型顺序
  lab <- setNames(vapply(models, function(k) {  # 为每个模型生成带 AUC(/CI) 的图例文字
    m <- mm[mm$Model == k, ]  # 取出模型 k 对应的一行指标
    if (is.finite(m$CI_low))  # 有有限 CI 下界则图例写完整 95% CI
      sprintf("%s (AUC=%.3f; 95%% CI %.3f–%.3f)", k, m$AUC, m$CI_low, m$CI_high) else sprintf("%s (AUC=%.3f; CI not estimated)", k, m$AUC)  # 否则只写 AUC
  }, character(1)), models)  # vapply 得到字符向量，再按 models 命名供 scale_colour_manual 使用
  # ROC：x=假阳性率，y=真阳性率；灰色虚线为随机猜测对角线
  p <- ggplot(d, aes(FPR, TPR, colour = Model)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey65") +
    geom_path(linewidth = 0.7) +
    scale_colour_manual(
      values = setNames(palette_colours[1:5], models),
      breaks = models,
      labels = lab,
      name = NULL
    ) +
    coord_equal() +
    labs(x = "False Positive Rate", y = "True Positive Rate") +
    theme_bw(base_family = setting_font) +
    theme(panel.grid = element_blank(), legend.position = "bottom") +
    guides(colour = guide_legend(ncol = 1))
  export(p, "Figure5", paste0("Panel", LETTERS[6 + i], "_ROC"), 6, 7)
}
