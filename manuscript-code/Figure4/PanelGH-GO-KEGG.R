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
input <- load_checkpoint("Figure4_GH")
top <- input$top
circ <- input$circle
require_packages(c("GOplot", "gridExtra"))
if (nrow(top)) {
  fn <- GOplot::GOCircle
  env <- new.env(parent = environment(fn))
  env$theme_blank <- ggplot2::theme_void(base_family = "Arial")
  environment(fn) <- env
  set.seed(20261026)
  pc <- fn(circ, nsub = nrow(top), rad1 = 2, rad2 = 3, table.legend = FALSE, title = "", label.size = 4,
    label.fontface = "bold", lfc.col = c("#ED0000", "#00468B"), zsc.col = c("#ED0000", "#FFFFFF",
      "#00468B")) + ggplot2::theme(text = ggplot2::element_text(family = "Arial"), plot.background = ggplot2::element_rect(fill = "white",
    colour = NA), panel.background = ggplot2::element_rect(fill = "white", colour = NA), legend.text = ggplot2::element_text(size = 10),
    legend.title = ggplot2::element_text(size = 11), plot.margin = ggplot2::margin(5, 5, 5, 5))
  cells <- data.frame(ID = top$ID, Description = vapply(top$Description, function(s) paste(strwrap(s,
    45), collapse = "\n"), character(1)))
  tg <- gridExtra::tableGrob(cells, rows = NULL, theme = gridExtra::ttheme_minimal(base_size = 11,
    base_family = "Arial", core = list(bg_params = list(fill = rep(c("#F2F2F2", "#E4E4E4"), length.out = nrow(top)),
      col = "white"), fg_params = list(hjust = 0.5, x = 0.5)), colhead = list(bg_params = list(fill = "#CCCCCC",
      col = "white"), fg_params = list(fontface = "bold"))))
  tg$widths <- grid::unit(c(0.26, 0.74), "npc")
  export(pc, "Figure4", "PanelG_GO_circle", 8, 8)
  export(tg, "Figure4", "PanelG_GO_terms", 8, 4)
}
x <- input$kt
if (nrow(x)) {
  x$Key <- factor(x$ID, levels = rev(x$ID))
  x$Significance <- -log10(pmax(x$pvalue, .Machine$double.xmin))
  yl <- setNames(vapply(x$Description, function(s) paste(strwrap(s, 43), collapse = "\n"), character(1)),
    x$ID)
  p <- ggplot(x, aes(Count, Key, fill = Significance)) + geom_col() + scale_y_discrete(labels = yl) +
    scale_fill_gradient(low = palette_colours[1], high = palette_colours[2], name = "-log10(P)") +
    labs(y = NULL) + theme_bw(base_family = setting_font)
  export(p, "Figure4", "PanelH_KEGG", 10, 5)
}
