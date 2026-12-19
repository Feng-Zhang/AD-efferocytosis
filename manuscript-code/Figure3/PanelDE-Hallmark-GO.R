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
input <- load_checkpoint("Figure3_DE")
hd <- input$hd
top <- input$top

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(hd, aes(GeneRatio, Label, size = Count, colour = FDR)) + geom_point() + scale_colour_gradient(low = palette_colours[2],
  high = palette_colours[1], name = "p.adjust") + labs(x = "GeneRatio", y = NULL, title = "Hallmark pathways (MSigDB)") +
  theme_bw(base_family = "Arial") + theme(panel.grid.minor = element_blank())
export(p, "Figure3", "PanelD_Hallmark", 8, 5)
lab <- setNames(vapply(top$Description, function(x) paste(strwrap(x, 30), collapse = "\n"), character(1)),
  top$ID)
p <- ggplot(top, aes(Key, -log10(p.adjust), fill = Ontology)) + geom_col(width = 0.8) + facet_grid(~Ontology,
  scales = "free_x", space = "free_x") + scale_x_discrete(labels = lab) + scale_fill_manual(values = c(BP = palette_colours[1],
  CC = palette_colours[3], MF = palette_colours[5])) + labs(x = NULL, y = "-log10(BH-FDR)") + theme_classic(base_family = "Arial") +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 8), legend.position = "none",
    strip.background = element_blank())
export(p, "Figure3", "PanelE_GO", 12, 5.5)
