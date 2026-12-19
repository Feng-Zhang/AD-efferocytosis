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
export_panel <- function(p, n, w, h) export(p, "Figure5", paste0("Panel", n), w, h)

# 1. 读取对应 Figure 的预计算输入 -------------------------------------
# 读取已完成统计分析的面板输入，不在绘图阶段重新拟合模型 ------
input <- load_checkpoint("Figure5_ABCDE")
o <- input$selection
# A/B: stored LASSO fit and the original repeated-CV one-SE choice. ------
co <- as.matrix(o$lasso$beta)
d <- data.frame(Gene = rep(rownames(co), ncol(co)), LogLambda = rep(log(o$lasso$lambda), each = nrow(co)),
  Coefficient = as.vector(co))

# 按文章面板设置布局、Arial 字体与 Lancet 配色 ------
p <- ggplot(d, aes(LogLambda, Coefficient, colour = Gene)) + geom_line(linewidth = 0.6) + geom_vline(xintercept = log(o$lambda_1se),
  linetype = 2) + scale_colour_manual(values = setNames((grDevices::colorRampPalette(palette_colours))(length(o$hubs)),
  o$hubs)) + labs(x = "log(lambda)", y = "Coefficient") + theme(legend.position = "none")
export_panel(p, "A_LASSO_paths", 6, 4.6)
d <- input$lasso
p <- ggplot(d, aes(LogLambda, Deviance)) + geom_errorbar(aes(ymin = Deviance - SE, ymax = Deviance +
  SE), width = 0.02, colour = "grey60", linewidth = 0.3) + geom_line(colour = "#00468B", linewidth = 0.5) +
  geom_point(size = 0.65) + geom_vline(xintercept = d$LogLambda[d$Lambda_min], linetype = 2, colour = "grey50") +
  geom_vline(xintercept = d$LogLambda[d$Lambda_1se], linetype = 2, colour = "#ED0000") + labs(x = "log(lambda)",
  y = "CV binomial deviance")
export_panel(p, "B_LASSO_CV", 6, 4.6)
# C: real CV error, not rescaled to resemble a different statistic. ------
d <- input$cv
d <- data.frame(N = d$N_features, Value = d$SVM_Error)
best <- d[d$N == length(o$sets$SVM_RFE), , drop = FALSE]
best$Label <- sprintf("n = %d\n(%.4f)", best$N, best$Value)
p <- ggplot(d, aes(.data[["N"]], Value)) + geom_line(colour = palette_colours[1], linewidth = 0.65) +
  geom_point(colour = palette_colours[1], size = 1.6) + geom_point(data = best, colour = palette_colours[2],
  size = 2.4) + geom_text(data = best, aes(label = Label), colour = palette_colours[2], vjust = -0.8,
  family = setting_font, size = 3.2) + scale_x_continuous(breaks = d$N) + scale_y_continuous(expand = expansion(mult = c(0.12,
  0.28))) + labs(x = "Number of Features", y = "CV Error") + theme_bw(base_family = setting_font) +
  theme(panel.grid.minor = element_blank())
export_panel(p, "C_SVM_RFE_CV", 6, 4.6)
# D: average Gini importance over training resamples; RF feature count is selected by CV accuracy. ------
d <- input$importance
d$Gene <- factor(d$Gene, levels = rev(d$Gene))
p <- ggplot(d, aes(MeanDecreaseGini, Gene)) + geom_col(fill = palette_colours[1], width = 0.82) +
  labs(x = "CV mean decrease in Gini", y = NULL)
export_panel(p, "D_RF_importance", 6, 5)
# E: seven mutually exclusive Venn regions, including zero-count regions. ------
sets <- list(`Random forest` = o$sets$RF, `SVM-RFE` = o$sets$SVM_RFE, LASSO = o$sets$LASSO)
matrix_a <- sets[[1]]
shap_values <- sets[[2]]
matrix_l <- sets[[3]]
ct <- c(length(setdiff(matrix_a, union(shap_values, matrix_l))), length(setdiff(shap_values, union(matrix_a,
  matrix_l))), length(setdiff(matrix_l, union(matrix_a, shap_values))), length(setdiff(intersect(matrix_a,
  shap_values), matrix_l)), length(setdiff(intersect(matrix_a, matrix_l), shap_values)), length(setdiff(intersect(shap_values,
  matrix_l), matrix_a)), length(Reduce(intersect, sets)))
v <- data.frame(x = c(-0.86, 0.86, 0, 0, -0.55, 0.55, 0), y = c(0.52, 0.52, -0.92, 0.78, -0.28, -0.28,
  0.06), N = ct)
circle <- function(x, y, r, col) {
  t <- seq(0, 2 * pi, length.out = 240)
  geom_polygon(data = data.frame(x = x + r * cos(t), y = y + r * sin(t)), aes(x, y), inherit.aes = FALSE,
    fill = col, alpha = 0.52, colour = NA)
}
p <- ggplot() + circle(-0.52, 0.42, 0.95, "#668B69") + circle(0.52, 0.42, 0.95, "#82AFD9") + circle(0,
  -0.46, 0.95, "#F3778F") + geom_text(data = v, aes(x, y, label = .data[["N"]]), family = setting_font,
  size = 4) + annotate("text", x = -0.8, y = 1.53, label = "Random forest", colour = "#286333",
  family = setting_font, size = 4) + annotate("text", x = 0.8, y = 1.53, label = "SVM-RFE", colour = "#6193C8",
  family = setting_font, size = 4) + annotate("text", x = 0, y = -1.52, label = "LASSO", colour = "#EC5570",
  family = setting_font, size = 4) + coord_equal(xlim = c(-1.65, 1.65), ylim = c(-1.7, 1.7)) +
  theme_void(base_family = setting_font)
export_panel(p, "E_Three_methods_Venn", 6, 5.5)
