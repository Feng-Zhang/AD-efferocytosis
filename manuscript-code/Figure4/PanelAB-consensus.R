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
require_packages(c("ConsensusClusterPlus", "qpdf"))

# 1. 读取对应 Figure 的预计算输入 -------------------------------------
# 读取已完成统计分析的面板输入，不在绘图阶段重新拟合模型 ------
input <- load_checkpoint("Figure4_ABC")
cc <- input$cc$pearson
ml <- vector("list", 6)
for (k in 2:6) ml[[k]] <- cc[[k]]$consensusMatrix
scratch <- file.path(output_dir, "rendered/native_consensus")
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
# Official default visualization from cached consensus matrices, with no new resampling. ------
r <- figure_consensus_cluster(d = input$z, maxK = 6, ml = ml, title = scratch, plot = "pdf", clusterAlg = "pam",
  distance = "pearson", seed = 20261025, reps = 1000, pItem = 0.8, pFeature = 1)
for (k in 2:6) {
  a <- unname(cc[[k]]$consensusClass)
  b <- unname(r[[k]]$consensusClass)
  if (!identical(outer(a, a, "=="), outer(b, b, "==")))
    stop("Rendering changed partition.")
}
f <- file.path(scratch, "consensus.pdf")
if (qpdf::pdf_length(f) != 9) stop("Unexpected default page order; review package version.")
qpdf::pdf_subset(f, pages = 2, output = file.path(project_root, "manuscript-code/Figure4/PanelA_consensus.pdf"))
qpdf::pdf_subset(f, pages = 7, output = file.path(project_root, "manuscript-code/Figure4/PanelB_CDF.pdf"))
