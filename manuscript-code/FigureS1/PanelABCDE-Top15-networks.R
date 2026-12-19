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
input <- load_checkpoint("Figure3_FG_SF1_AE")
g <- input$graph
require_packages("igraph")
algs <- c(A = "MNC", B = "Degree", C = "DMNC", D = "EPC", E = "MCC")
for (tag in names(algs)) {
  a <- algs[[tag]]
  r <- input$rankings[[a]]
  r <- r[r$Rank <= 15, ]
  r <- r[order(r$Rank), ]
  theta <- pi/2 - seq(0, 2 * pi, length.out = nrow(r) + 1)[-(nrow(r) + 1)]
  r$X <- cos(theta)
  r$Y <- sin(theta)
  e <- igraph::as_data_frame(igraph::induced_subgraph(g, r$Gene), what = "edges")
  e$X <- r$X[match(e$from, r$Gene)]
  e$Y <- r$Y[match(e$from, r$Gene)]
  e$XE <- r$X[match(e$to, r$Gene)]
  e$YE <- r$Y[match(e$to, r$Gene)]
  p <- ggplot() + geom_segment(data = e, aes(X, Y, xend = XE, yend = YE), colour = "grey60", linewidth = 0.25) +
    geom_point(data = r, aes(X, Y, fill = Score), size = 12, shape = 21, colour = "grey70", stroke = 0.2) +
    geom_text(data = r, aes(X, Y, label = Gene), family = "Arial", size = 3.5) + scale_fill_gradientn(colours = c("#F2D32D",
    "#FF7920", "#AF1E2D")) + coord_equal(xlim = c(-1.25, 1.25), ylim = c(-1.25, 1.25)) + labs(title = a) +
    theme_void(base_family = "Arial") + theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
  export(p, "SupplementaryFigure1", paste0("Panel", tag, "_", a), 5, 5)
}
