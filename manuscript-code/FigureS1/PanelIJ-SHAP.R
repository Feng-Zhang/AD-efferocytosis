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
require_packages("ggbeeswarm")

# 1. 读取对应 Figure 的预计算输入 -------------------------------------
# 读取已完成统计分析的面板输入，不在绘图阶段重新拟合模型 ------
x <- load_checkpoint("Figure5_FK_SF1_FJ")
d <- x$shap_long
i <- x$shap_importance

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(i, aes(Importance, Gene)) + geom_col(fill = "#F08B17") + labs(x = "mean(|SHAP value|)",
  y = NULL)
export(p, "SupplementaryFigure1", "PanelI_SHAP_importance", 7, 4)
p <- ggplot(d, aes(SHAP, Gene, colour = Feature_value)) + geom_vline(xintercept = 0, colour = "grey60") +
  ggbeeswarm::geom_quasirandom(orientation = "y", width = 0.3, size = 1.2) + scale_colour_gradientn(colours = c("#682A79",
  "#A52C60", "#E06447", "#F6A63A", "#F9D34A"), breaks = c(0, 1), labels = c("Low", "High")) + labs(x = "SHAP value (log-odds)",
  y = NULL, colour = "Feature value")
export(p, "SupplementaryFigure1", "PanelJ_SHAP_summary", 7, 4)
