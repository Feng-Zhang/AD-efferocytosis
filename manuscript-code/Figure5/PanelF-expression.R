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
o <- input$native
g <- input$model$genes
# Compare all195 arrays on the native deposited expression scale; models use ranks instead. ------
d <- bind_rows_fill(lapply(g, function(j) data.frame(Gene = j, Sample = o$pdata$Sample, Group = factor(o$pdata$Group,
  levels = c("Control", "AD")), Expression = as.numeric(o$expr_gene[j, ]))))
t <- input$gene_tests
t$Y <- max(d$Expression) + 0.08 * diff(range(d$Expression))

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(d, aes(Gene, Expression, fill = Group)) + geom_boxplot(position = position_dodge(0.72),
  width = 0.6, linewidth = 0.4, outlier.size = 0.7) + geom_text(data = t, aes(Gene, Y, label = Label),
  inherit.aes = FALSE, family = setting_font, size = 3.5) + scale_fill_manual(values = group_colours) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) + labs(x = NULL, y = "Gene expression") +
  theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
export(p, "Figure5", "PanelF_expression", 5.6, 5.3)
