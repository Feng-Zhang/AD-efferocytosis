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
input <- load_checkpoint("Figure4_I")
d <- input$long
t <- input$tests
lev <- unique(d$Feature)
d$Feature <- factor(d$Feature, levels = rev(lev))
t$Feature <- factor(t$Feature, levels = rev(lev))
t$Y <- max(d$Value) + 0.09 * diff(range(d$Value))
t$Stars[t$FDR >= 0.05] <- ""

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(d, aes(Feature, Value, fill = Subtype)) + geom_boxplot(position = position_dodge(0.75),
  width = 0.65, outlier.size = 0.6) + geom_text(data = t, aes(Feature, Y, label = Stars), inherit.aes = FALSE,
  family = setting_font, size = 3) + scale_fill_manual(values = subtype_colours, labels = c("Subtype1",
  "Subtype2")) + coord_flip() + labs(x = NULL, y = "ssGSEA score") + theme(legend.position = "top")
export(p, "Figure4", "PanelI_immune28", 8, 11)
