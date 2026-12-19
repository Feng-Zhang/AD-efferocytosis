# 0. 流水线公共入口 ----------------------------------------------------------
# 用法：入口脚本先设定 project_dir，再 source(本文件)。
# 作用：建立路径变量、加载 config / Workflow-Utils / ML、准备输出目录与检查点读写。
# 不清空当前 R 会话，也不强制 setwd，避免打断交互式工作。

source(file.path(project_dir, "bin", "Workflow-Utils.R"))
options(stringsAsFactors = FALSE, warn = 1)

# --- 项目根与标准目录 ---
project_root <- normalizePath(project_dir, mustWork = TRUE)
input_dir <- file.path(project_root, "temp-data")       # 外部/只读输入（符号链接目标）
small_dir <- file.path(project_root, "small-data")      # 小型参考数据
output_dir <- file.path(project_root, "output-results") # 原流水线与检查点输出
bin_dir <- file.path(project_root, "bin")
script_dir <- file.path(project_root, "scripts")
source(file.path(project_root, "bin", "config.R"))

# 检查所需 R 包是否已安装；缺包时一次性报错列出名称。
require_packages <- function(p) {
  m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(m))
    stop("Missing packages: ", paste(m, collapse = ", "))
}

# 1. 统一分析目录及检查点路径 ----------------------------------------------
analysis_dir <- file.path(output_dir, "02_discovery")                 # 发现阶段（DEG 等）
analysis_root <- analysis_dir
branch_dir <- file.path(output_dir, "04_PPI", "Efferocytosis")         # PPI / hub 分支
branch_root <- branch_dir
model_dir <- file.path(output_dir, "05_models", "Efferocytosis")       # 机器学习模型
for (d in c("inputs", "prepared")) dir.create(file.path(analysis_dir, d), recursive = TRUE, showWarnings = FALSE)
for (d in c("tables", "objects", "networks", "cytoHubba")) dir.create(file.path(branch_dir, d), recursive = TRUE,
  showWarnings = FALSE)

# 在 temp-data 下按文件名唯一查找输入；重复则停，缺失且 required=TRUE 则停。
find_one <- function(n, required = TRUE) {
  f <- list.files(input_dir, recursive = TRUE, full.names = TRUE)
  h <- f[basename(f) == n & !dir.exists(f)]
  if (length(h) > 1)
    stop("Duplicate external input: ", n)
  if (length(h))
    return(h)
  if (required)
    stop("Missing external input: ", n)
  file.path(input_dir, n)
}

# --- 常用数据/基因集路径（供后续 scripts 直接引用）---
rank_file <- file.path(analysis_dir, "inputs/GSE132903-rank.RData")
training_file <- file.path(output_dir, "01_expression/GSE132903-preprocessed.RData")
external_file <- training_file
external_matrix_file <- find_one("GSE109887_series_matrix.txt.gz", FALSE)
setting_geneset_exports <- c(Efferocytosis = find_one("Efferocytosis_full_gene_set.csv", FALSE))
setting_geneset_files <- c(Efferocytosis = find_one("Efferocytosis.xlsx", FALSE))
setting_geneset_columns <- c(Efferocytosis = "Symbol")
hallmark_file <- file.path(input_dir, "h.all.symbols.gmt")
reviewed_file <- file.path(output_dir, "01_expression/GSE132903-annotation-reviewed.RData")
kegg_file <- file.path(input_dir, "KEGG-hsa.RData")

# 把绝对路径压成相对项目根的路径，便于写入表与报告。
project_relative <- function(x) ifelse(startsWith(x, paste0(project_root, "/")), substring(x, nchar(project_root) +
  2), x)

# 2. 加载机器学习复用函数 -----------------------------------------------
source(file.path(bin_dir, "ML.R"))

# 为指定阶段名创建 objects/ 与 tables/ 子目录，返回该阶段根路径。
analysis_stage <- function(n) {
  p <- file.path(output_dir, n)
  for (d in c("objects", "tables")) dir.create(file.path(p, d), recursive = TRUE, showWarnings = FALSE)
  p
}

# 3. 保存论文绘图所需的预计算输入 -----------------------------------------
# 将绘图用对象、sessionInfo、当时 config 快照写入 output-results/plot-inputs/<name>/。
save_checkpoint <- function(name, x) {
  p <- file.path(output_dir, "plot-inputs", name)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  save_rdata(x, file.path(p, "inputs.RData"))
  writeLines(capture.output(sessionInfo()), file.path(p, "sessionInfo.txt"))
  file.copy(file.path(project_root, "bin", "config.R"), file.path(p, "config-used.R"), overwrite = TRUE)
}

# 读取 manuscript-code 所需的 plot-inputs；缺失则提示先跑对应分析脚本。
load_checkpoint <- function(name) {
  f <- file.path(output_dir, "plot-inputs", name, "inputs.RData")
  if (!file.exists(f))
    stop("Missing plot inputs: ", f, "; run the corresponding analysis script.")
  read_rdata(f)
}
