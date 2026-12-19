# Workflow-Utils：流水线共用工具（读写、校验、标准化、DEG/PPI 准备）。
# 谁调用：scripts/* 经 bin/init.R source；也可被返修脚本直接 source。
# 输入：芯片/队列对象与固定基因集；输出：标准化对象、差异表、PPI hub 候选等。
# 本文件只定义函数，不主动跑完整分析。

# 1. 数据对象的安全读写 ----------------------------------------------
# 原模块：bin/data-io.R；本次仅合并函数，保持运算逻辑不变。

# Save and restore one analysis object without changing the caller's workspace ------
# 统一检查点文件名：把 basename 中的下划线换成连字符，避免路径风格分裂。
normalize_data_path <- function(path) {
  file.path(dirname(path), gsub("_", "-", basename(path), fixed = TRUE))
}

# 把单个对象以固定名 data 存为 gzip RData（version=3）；自动建目录。
save_rdata <- function(object, path) {
  path <- normalize_data_path(path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data <- object
  save(data, file = path, compress = "gzip", version = 3)
  invisible(path)
}

# 读取由 save_rdata 写出的对象；文件中必须恰好有一个名为 data 的对象。
read_rdata <- function(path) {
  path <- normalize_data_path(path)
  if (!file.exists(path))
    stop("Missing RData input: ", path)
  environment <- new.env(parent = emptyenv())
  objects <- load(path, envir = environment)
  if (!identical(objects, "data")) {
    stop("Expected one object named 'data' in: ", path)
  }
  environment$data
}

# 2. 共用表格、表达矩阵校验与统计指标 ----------------------------------------------
# 原模块：bin/analysis/core.R；本次仅合并函数，保持运算逻辑不变。

# 带时间戳的 message，用于流水线进度日志。
log_message <- function(...) message(format(Sys.time(), "[%F %T] "), ...)
# 写 CSV（无行名、NA 为空串）；自动创建父目录。
write_table <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, na = "")
}
# 读 CSV 为 data.frame（check.names=FALSE，保留原始列名）。
read_table <- function(f) {
  if (!file.exists(f))
    stop("Missing input: ", f)
  read.csv(f, check.names = FALSE)
}
# 按列名对齐纵向合并若干表（缺失列填 NA），基于 data.table::rbindlist。
bind_rows_fill <- function(x) as.data.frame(data.table::rbindlist(x, fill = TRUE))
write_table_csv <- write_table
# 把字符串压成安全文件名片段（非字母数字._- 换成 _）。
sanitize_name <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x)
# 清洗基因符号：去空白、转大写、去空串与重复。
clean_genes <- function(x) {
  x <- trimws(as.character(x))
  sort(unique(x[!is.na(x) & nzchar(x) & !x %in% c("NA", "---", "-")]))
}
# 校验表达对象结构（基因/样本唯一、数值有限、分组合法等）；external=TRUE 时放宽部分内部约定。
check_matrix <- function(o, external = FALSE) {
  e <- o$expr_gene
  if (is.null(e))
    e <- o$expr
  m <- as.data.frame(o$pdata)
  e <- as.matrix(e)
  if (!is.numeric(e) || is.null(rownames(e)) || is.null(colnames(e)))
    stop("Expression must be numeric genes x samples with identifiers.")
  rownames(e) <- trimws(rownames(e))
  if (anyDuplicated(rownames(e)) || anyDuplicated(colnames(e)))
    stop("Duplicate expression identifiers.")
  if (!"Sample" %in% names(m))
    m$Sample <- if ("SampleID" %in% names(m))
      m$SampleID else rownames(m)
  if (anyNA(m$Sample) || anyDuplicated(m$Sample) || !setequal(m$Sample, colnames(e)))
    stop("Metadata/expression sample mismatch.")
  m <- m[match(colnames(e), m$Sample), , drop = FALSE]
  if (!"Group" %in% names(m) || anyNA(m$Group) || any(!m$Group %in% c("AD", "Control")))
    stop("Group must be AD or Control after region selection.")
  if (external && (!"Donor" %in% names(m) || anyNA(m$Donor) || anyDuplicated(m$Donor)))
    stop("External donors unresolved or repeated.")
  list(expr_gene = e, pdata = m)
}
# 从队列对象抽出指定基因的样本×基因矩阵，并写入 folder 审计信息。
extract_x <- function(o, genes, folder) {
  cnt <- vapply(genes, function(g) sum(rownames(o$expr_gene) == g), integer(1))
  write_table(data.frame(Gene = genes, Rows = cnt), file.path(folder, "target_coverage.csv"))
  if (any(cnt != 1))
    stop("Target genes missing/ambiguous. See target_coverage.csv; no external gene deletion.")
  x <- t(o$expr_gene[genes, , drop = FALSE])
  ok <- rowSums(!is.finite(x)) == 0
  write_table(data.frame(Sample = o$pdata$Sample, Retained = ok), file.path(folder, "sample_QC.csv"))
  if (mean(!ok) > 0.05)
    stop("Target missingness excludes >5% samples; no target imputation.")
  list(x = x[ok, , drop = FALSE], m = o$pdata[ok, , drop = FALSE], y = as.integer(o$pdata$Group[ok] ==
    "AD"))
}
# 分层重复 K 折：按标签 y 生成 folds 列表，供交叉验证复用同一划分。
make_folds <- function(y, k = setting_cv_k, repeats = setting_cv_repeats, seed = setting_seed) {
  if (min(table(y)) < k)
    stop("Not enough samples per class for declared CV_K.")
  set.seed(seed)
  z <- list()
  for (r in seq_len(repeats)) {
    f <- integer(length(y))
    for (cl in 0:1) {
      ii <- which(y == cl)
      f[ii] <- sample(rep(seq_len(k), length.out = length(ii)))
    }
    for (j in seq_len(k)) z[[paste0("R", r, "F", j)]] <- list(train = which(f != j), test = which(f ==
      j), repeat_id = r, fold = j)
  }
  z
}
# 在训练集上估计列 mean/sd，供后续 scale_apply。
scale_fit <- function(x) {
  s <- apply(x, 2, sd)
  if (any(!is.finite(s) | s == 0))
    stop("Zero/nonfinite training feature variance.")
  list(mean = colMeans(x), sd = s)
}
# 用 scale_fit 得到的 mean/sd 标准化矩阵（列中心化再除以 sd）。
scale_apply <- function(x, s) sweep(sweep(x, 2, s$mean, "-"), 2, s$sd, "/")
# 构造 pROC::roc 对象（静默），供 AUC/曲线复用。
roc_obj <- function(y, p) {
  if (any(!is.finite(p)) || length(unique(y)) != 2)
    stop("Invalid ROC input.")
  pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
}
# 计算预测概率相对标签的 AUC。
calculate_auc <- function(y, p) as.numeric(pROC::auc(roc_obj(y, p)))
# 在给定 cutoff 下算准确率等分类指标，可选 AUC 置信区间。
calculate_metrics <- function(y, p, label, cutoff = 0.5, ci = TRUE) {
  r <- roc_obj(y, p)
  a <- as.numeric(pROC::auc(r))
  cc <- if (ci && a < 1)
    as.numeric(pROC::ci.auc(r, method = "delong")) else rep(NA_real_, 3)
  data.frame(Dataset = label, N = length(y), N_AD = sum(y), AUC = a, CI_low = cc[1], CI_high = cc[3],
    Brier = mean((y - p)^2), Threshold = cutoff, Sensitivity = mean(p[y == 1] >= cutoff), Specificity = mean(p[y ==
      0] < cutoff), Accuracy = mean((p >= cutoff) == y))
}

# 3. 队列准备、基因集及差异分析 ----------------------------------------------
# 原模块：bin/analysis/prepare.R；本次仅合并函数，保持运算逻辑不变。

# Statistical computation only; figure rendering lives in manuscript-code. ------
# 读取并规范化训练集表达/临床对象，供发现与建模阶段共用。
read_native_train <- function() {
  f <- file.path(analysis_dir, "prepared", "native_expression.tsv")
  d <- as.data.frame(data.table::fread(f, check.names = FALSE))
  e <- as.matrix(d[, -1, drop = FALSE])
  storage.mode(e) <- "double"
  rownames(e) <- d[[1]]
  m <- read_table(file.path(analysis_dir, "prepared", "metadata.csv"))
  if (!identical(colnames(e), m$Sample) || any(!is.finite(e)))
    stop("Invalid prepared training matrix.")
  m$Age <- as.numeric(m$Age)
  m$Sex <- factor(m$Sex)
  resolved <- tolower(as.character(m$Donor_resolved)) == "true" & !is.na(m$Donor) & nzchar(m$Donor)
  key <- ifelse(resolved, paste0("DONOR::", m$Donor), m$Sample)
  ix <- split(seq_len(nrow(m)), key)
  ee <- mm <- list()
  for (k in names(ix)) {
    j <- ix[[k]]
    if (length(unique(m$Group[j])) != 1)
      stop("Conflicting within-donor labels.")
    ee[[k]] <- rowMeans(e[, j, drop = FALSE])
    z <- m[j[1], , drop = FALSE]
    z$Sample <- k
    z$Array_members <- paste(m$Sample[j], collapse = ";")
    z$N_arrays <- length(j)
    mm[[k]] <- z
  }
  m <- bind_rows_fill(mm)
  e <- do.call(cbind, ee)
  colnames(e) <- m$Sample
  check_matrix(list(expr_gene = e, pdata = m))
}
# 统一对象内基因符号大小写与空白，label 仅用于报错上下文。
normalize_symbols <- function(o, label) {
  e <- o$expr_gene
  rn <- toupper(trimws(rownames(e)))
  ok <- !is.na(rn) & nzchar(rn) & !rn %in% c("NA", "---", "-") & !grepl("///|[;|]", rn)
  write_table(data.frame(Original = rownames(e), Gene = rn, Retained = ok), file.path(analysis_dir,
    "inputs", paste0(label, "_symbol_audit.csv")))
  e <- e[ok, , drop = FALSE]
  rn <- rn[ok]
  if (anyDuplicated(rn))
    e <- rowsum(e, rn, reorder = TRUE)/as.numeric(table(factor(rn, levels = sort(unique(rn))))) else rownames(e) <- rn
  list(expr_gene = e, pdata = o$pdata)
}
# 按设定协议做背景百分位秩变换，得到跨样本可比的秩表达。
rank_expr <- function(e, matrix_u) {
  if (!all(matrix_u %in% rownames(e)))
    stop("Frozen background is not fully covered; no shrinking.")
  e <- e[matrix_u, , drop = FALSE]
  if (any(!is.finite(e)))
    stop("Nonfinite fixed-background expression; no imputation.")
  r <- vapply(seq_len(ncol(e)), function(j) (rank(e[, j], ties.method = "average") - 1)/(length(matrix_u) -
    1), numeric(length(matrix_u)))
  dimnames(r) <- dimnames(e)
  r
}
# 读取指定分支（如 Efferocytosis）的完整基因列表。
full_gene_set <- function(branch) {
  explicit <- Sys.getenv(if (branch == "Efferocytosis")
    "ADREV_EFFER_SET" else "ADREV_FERRO_SET", "")
  f <- if (nzchar(explicit))
    explicit else if (file.exists(setting_geneset_exports[[branch]]))
    setting_geneset_exports[[branch]] else setting_geneset_files[[branch]]
  if (!file.exists(f))
    stop("Missing full original gene set: ", f, "; set ADREV_EFFER_SET / ADREV_FERRO_SET.")
  if (grepl("[.]xlsx?$", f, ignore.case = TRUE))
    d <- as.data.frame(readxl::read_excel(f, col_types = "text")) else d <- read_table(f)
  opts <- unique(c(setting_geneset_columns[[branch]], "Gene", "Symbol", "SYMBOL", "gene_symbol"))
  cols <- intersect(opts, names(d))
  if (!length(cols))
    stop("Gene-set file must contain an explicit Gene/Symbol/SYMBOL column: ", f)
  g <- clean_genes(toupper(d[[cols[1]]]))
  if (length(g) < 30)
    stop("Full original gene set appears truncated (<30 genes): ", f, ". Do not supply a previously selected candidate list.")
  write_table(data.frame(Gene = g), file.path(analysis_dir, "inputs", paste0(branch, "_full_gene_set.csv")))
  write_table(data.frame(Path = project_relative(f), MD5 = unname(tools::md5sum(f)), Column = cols[1],
    N = length(g)), file.path(analysis_dir, "inputs", paste0(branch, "_gene_set_source.csv")))
  g
}
# 发现阶段准备：整理训练表达、基因集与下游所需输入对象。
run_prepare <- function() {
  require_packages(c("limma", "readxl"))
  dir.create(file.path(analysis_dir, "inputs"), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(external_file))
    stop("Missing GSE132903 full-transcriptome preprocessed RDS: ", external_file)
  tr <- normalize_symbols(check_matrix(read_rdata(training_file)), "GSE132903")
  ex <- normalize_symbols(read_native_train(), "GSE109887")
  if (sum(tr$pdata$Group == "AD") != 97 || sum(tr$pdata$Group == "Control") != 98)
    stop("GSE132903 expected 97 AD / 98 Control.")
  it <- seq_len(nrow(tr$pdata))
  e <- tr$expr_gene
  keep <- apply(e[, it, drop = FALSE], 1, function(z) all(is.finite(z)) && sd(z) > 0)
  e <- e[keep, , drop = FALSE]
  tr$expr_gene <- e
  matrix_u <- sort(intersect(rownames(e), rownames(ex$expr_gene)))
  if (length(matrix_u) < 5000L)
    stop("Fewer than 5000 shared assay genes; check identifiers/annotation.")
  write_table(data.frame(Gene = matrix_u), file.path(analysis_dir, "inputs", "frozen_rank_background.csv"))
  write_table(data.frame(Item = c("Training_variable_measured", "External_measured", "Shared_rank_background"),
    N = c(nrow(e), nrow(ex$expr_gene), length(matrix_u))), file.path(analysis_dir, "inputs",
    "00_background_counts.csv"))
  ranktr <- list(expr_gene = rank_expr(e, matrix_u), pdata = tr$pdata)
  rankex <- list(expr_gene = rank_expr(ex$expr_gene, matrix_u), pdata = ex$pdata)
  save_rdata(ranktr, rank_file)
  save_rdata(list(cohorts = list(GSE109887 = rankex)), file.path(analysis_dir, "inputs", "external-rank-bundle.RData"))
  save_rdata(tr, file.path(analysis_dir, "inputs", "GSE132903-native.RData"))
  save_rdata(ex, file.path(analysis_dir, "inputs", "GSE109887-native.RData"))
  m <- tr$pdata[it, , drop = FALSE]
  m$Group <- factor(m$Group, levels = c("Control", "AD"))
  if (length(setting_deg_covariates) && (!all(setting_deg_covariates %in% names(m)) || anyNA(m[,
    setting_deg_covariates, drop = FALSE])))
    stop("Missing predeclared DEG covariates.")
  design <- model.matrix(reformulate(c("Group", setting_deg_covariates), intercept = FALSE), m)
  if (qr(design)$rank < ncol(design))
    stop("DEG design is rank deficient.")
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(e[, it, drop = FALSE], design), limma::makeContrasts(GroupAD -
    GroupControl, levels = design)))
  d <- limma::topTable(fit, number = Inf, sort.by = "P")
  d$Gene <- rownames(d)
  d$Effect <- d$logFC
  d$Selected <- is.finite(d$P.Value) & d$P.Value < setting_p_cutoff & abs(d$Effect) > setting_effect_cutoff
  d$Status <- ifelse(d$Selected, ifelse(d$Effect > 0, "Up", "Down"), "NS")
  write_table(d, file.path(analysis_dir, "inputs", "01_Full195_limma_all_genes.csv"))
  write_table(d[d$Selected, , drop = FALSE], file.path(analysis_dir, "inputs", "02_Full195_DEGs_rawP005_absEffectGT025.csv"))
  write_table(d[d$adj.P.Val < 0.05 & abs(d$Effect) > 0.25, , drop = FALSE], file.path(analysis_dir,
    "inputs", "02_Full195_DEGs_FDR005_sensitivity.csv"))
  d$minusLogP <- -log10(pmax(d$P.Value, .Machine$double.xmin))
  hgenes <- head(d$Gene[d$Selected], 40)
  if (length(hgenes) >= 2) {
    hh <- t(scale(t(e[hgenes, it, drop = FALSE])))
    ord <- order(m$Group)
    hh <- hh[, ord, drop = FALSE]
    hd <- bind_rows_fill(lapply(seq_len(nrow(hh)), function(j) data.frame(Gene = factor(rownames(hh)[j],
      levels = rev(rownames(hh))), Sample = factor(colnames(hh), levels = colnames(hh)), Group = m$Group[ord],
      Z = pmax(-2.5, pmin(2.5, hh[j, ])))))
  }
  counts <- list()
  for (branch in setting_branches) {
    folder <- file.path(analysis_dir, "discovery", branch)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    gs <- full_gene_set(branch)
    selected <- sort(intersect(gs, d$Gene[d$Selected]))
    available <- intersect(selected, matrix_u)
    write_table(data.frame(Gene = selected, In_fixed_assay_background = selected %in% matrix_u),
      file.path(folder, "00_intersection_assay_audit.csv"))
    write_table(data.frame(Gene = selected), file.path(folder, "01_candidates.csv"))
    write_table(d[match(selected, d$Gene), , drop = FALSE], file.path(folder, "02_candidate_DEG_evidence.csv"))
    counts[[branch]] <- data.frame(Branch = branch, Full_set = length(gs), Full_cohort_DEGs = sum(d$Selected),
      DEG_set_intersection = length(selected), Assay_covered_candidates = length(available))
    if (length(selected)) {
      invisible(NULL)
    }
  }
  write_table(bind_rows_fill(counts), file.path(analysis_dir, "candidate_counts.csv"))
  write_table(data.frame(Input = c(external_matrix_file, external_file), MD5 = unname(tools::md5sum(c(external_matrix_file,
    external_file)))), file.path(analysis_dir, "inputs", "source_hashes.csv"))
  write_table(tr$pdata, file.path(analysis_dir, "inputs", "GSE132903_sample_audit.csv"))
  write_table(ex$pdata, file.path(analysis_dir, "inputs", "GSE109887_sample_audit.csv"))
  writeLines(c("Training GSE132903: 97 AD / 98 Control arrays before any resolved-donor replicate aggregation.",
    "All 195 discovery samples contribute to DEG and PPI prescreening. Stratified 80/20 split occurs at the ML stage. Holdout20 is conditional, not independent of global discovery.",
    "Native deposited-scale DEG; raw P < .05 and abs(effect) > .25. Effect is not asserted to be log2FC.",
    "Predictors use per-sample percentile ranks on a frozen common assay background; train mean/SD applied unchanged.",
    "Background is based on measured gene identities/assay compatibility, not diagnosis-associated external expression.",
    "Both cohorts have already been inspected in this project: this is historically inspected cross-cohort replication, not a pristine independent test.",
    "Donor overlap between accessions NOT_CERTIFIED. Unresolved training units remain arrays; independence cannot be claimed.",
    "ML feature selection/tuning use Train80 only. Training CV is conditional on upstream discovery and selection, not end-to-end nested CV.",
    "No WGCNA; no automatic threshold relaxation/union if an intersection is empty."), file.path(analysis_dir,
    "INTERPRETATION.txt"))
  log_message("PREPARE complete; full discovery=", length(it), "; ranking background=", length(matrix_u),
    "; 80/20 split will occur at ML stage.")
}
# 准备外部验证队列表达（如 GSE109887），对齐基因与标签。
prepare_external <- function() {
  d <- read_rdata(file.path(analysis_dir, "inputs", "external-rank-bundle.RData"))$cohorts
  lapply(d, check_matrix)
}

# 4. PPI 网络关键基因筛选 ----------------------------------------------
# 原模块：bin/analysis/hubs.R；本次仅合并函数，保持运算逻辑不变。

# Statistical computation only; figure rendering lives in manuscript-code. ------
# 在 PPI 网络上跑 cytoHubba 五算法，取 TopN 交集得到 hub 候选。
run_hubs <- function(branch, branch_dir) {
  invisible(NULL)
  man <- read_rdata(file.path(branch_dir, "objects", "ppi-manifest.RData"))
  graph_file <- file.path(branch_dir, "networks", "STRING_GT040_connected.graphml")
  if (!file.exists(graph_file))
    stop("PPI graph missing from current analysis: ", graph_file)
  graph_md5 <- unname(tools::md5sum(graph_file))
  if (anyNA(graph_md5) || !identical(graph_md5, unname(man$MD5)))
    stop("Graph changed after export; rerun ppi and cytoHubba.")
  lists <- list()
  ranks <- list()
  for (a in setting_algorithms) {
    f <- file.path(branch_dir, "cytoHubba", paste0(a, ".csv"))
    if (!file.exists(f))
      f <- file.path(branch_dir, "cytoHubba", "node_scores.csv")
    d <- read_table(f)
    nn <- tolower(gsub("[^a-z0-9]", "", tolower(names(d))))
    j <- which(nn %in% c("gene", "name", "sharedname", "node", "nodename"))
    k <- which(nn == tolower(a))
    if (!length(k))
      k <- which(nn %in% c("score", "value"))
    if (!length(j) || !length(k))
      stop(a, " export requires Gene and Score (or named algorithm score) columns.")
    z <- data.frame(Gene = trimws(as.character(d[[j[1]]])), Score = suppressWarnings(as.numeric(d[[k[1]]])))
    if (anyDuplicated(z$Gene) || anyNA(z) || any(!is.finite(z$Score)) || !setequal(z$Gene, man$connected))
      stop(a, " export must contain every connected node exactly once with finite scores; not Top15-only export.")
    z <- z[order(-z$Score, z$Gene), , drop = FALSE]
    z$Rank <- seq_len(nrow(z))
    z$Algorithm <- a
    n <- min(setting_top_n, nrow(z))
    z$Selected <- z$Rank <= n
    z$Boundary_tie <- z$Score == z$Score[n]
    ranks[[a]] <- z
    lists[[a]] <- z$Gene[z$Selected]
    write_table(z, file.path(branch_dir, "tables", paste0("05_", a, "_ranking.csv")))
    ed <- read_table(file.path(branch_dir, "tables", "03_STRING_edges_GT040.csv"))
    ee <- ed[ed$Source %in% lists[[a]] & ed$Target %in% lists[[a]], , drop = FALSE]
  }
  selected <- sort(Reduce(intersect, lists))
  write_table(data.frame(Gene = selected), file.path(branch_dir, "tables", "06_PPI_five_algorithm_intersection.csv"))
  vote <- data.frame(Gene = sort(man$connected))
  for (a in setting_algorithms) vote[[a]] <- vote$Gene %in% lists[[a]]
  vote$Votes <- rowSums(vote[, setting_algorithms, drop = FALSE])
  write_table(vote, file.path(branch_dir, "tables", "06_PPI_votes.csv"))
  dd <- bind_rows_fill(ranks)
  dd$Gene <- factor(dd$Gene, levels = rev(sort(man$connected)))
  save_rdata(list(genes = selected, rankings = ranks, sets = lists, graph_MD5 = man$MD5, export_MD5 = tools::md5sum(list.files(file.path(branch_dir,
    "cytoHubba"), pattern = "[.]csv$", full.names = TRUE))), file.path(branch_dir, "objects",
    "hubs.RData"))
  if (!length(selected))
    stop("Five-way PPI intersection is empty. Valid negative result; no relaxed fallback.")
  log_message(branch, " five-algorithm hubs: ", paste(selected, collapse = ", "))
}

