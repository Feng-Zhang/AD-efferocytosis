# Risk-Immune：AD 风险分组、Hallmark、免疫 ssGSEA 与 ESTIMATE。
# 谁调用：scripts/09–11 等风险/免疫入口。
# 输入：冻结三基因模型、风险组、Hallmark/免疫基因集；输出：风险与免疫分析对象/表。
# 本文件只定义函数；出图在 manuscript-code。

# 1. 冻结模型的 AD 风险分组 ----------------------------------------------
# 原模块：bin/analysis/risk-inputs.R；本次仅合并函数，保持运算逻辑不变。

# 校验冻结三基因逻辑模型与 156/39 划分，写出风险组输入与校验表。
run_inputs <- function() {
  files <- c(frozen_model_file, clinical_file)
  ep <- if (nzchar(expression_file))
    expression_file else list.files(file.path(project_root, "temp-data"), pattern = "^GSE132903-annotation-reviewed[.]RData$",
    recursive = TRUE, full.names = TRUE)
  if (length(ep) != 1L)
    stop("Set EXPRESSION_RDS in config.R: need exactly one reviewed expression RDS.")
  files <- c(files, ep)
  if (any(!file.exists(files)))
    stop("Missing inputs: ", paste(files[!file.exists(files)], collapse = "; "))
  write_table(data.frame(File = files, MD5 = unname(tools::md5sum(files))), "00_input_checksums.csv")
  o <- read_rdata(files[1])
  f <- o$models$Logistic
  d <- o$split
  if (is.null(f$fit) || is.null(f$scale) || length(o$genes) != 3L || !setequal(o$genes, setting_genes))
    stop("Require original frozen three-gene logistic model, exactly BIRC3/CD44/NFKBIA.")
  if (length(o$train_samples) != 156L || length(d$test) != 39L)
    stop("Require the original156/39 split model for Fig6.")
  b <- coef(f$fit)
  if (!setequal(names(b), c("(Intercept)", setting_genes)) || any(!is.finite(b)))
    stop("Invalid frozen coefficients.")
  x <- as.matrix(d$x)
  meta <- d$meta
  if (is.null(rownames(x)) || anyDuplicated(rownames(x)) || anyDuplicated(meta$Sample) || !setequal(rownames(x),
    meta$Sample))
    stop("Invalid model sample identifiers.")
  meta <- meta[match(rownames(x), meta$Sample), , drop = FALSE]
  if (anyNA(meta$Group) || !all(meta$Group %in% c("AD", "Control")))
    stop("Invalid original group labels.")
  if (!is.null(d$y) && !identical(as.integer(d$y), as.integer(meta$Group == "AD")))
    stop("Frozen label alignment mismatch.")
  if (!setequal(names(f$scale$mean), setting_genes) || any(!is.finite(f$scale$sd)) || any(f$scale$sd <=
    0))
    stop("Invalid training standardization.")
  x <- x[, setting_genes, drop = FALSE]
  if (any(!is.finite(x)))
    stop("Nonfinite frozen features.")
  z <- sweep(sweep(x, 2, f$scale$mean[setting_genes], "-"), 2, f$scale$sd[setting_genes], "/")
  risk <- as.numeric(z %*% b[setting_genes])
  eta <- unname(b["(Intercept)"]) + risk
  if (max(abs(eta - as.numeric(predict(f$fit, newdata = as.data.frame(z), type = "link")))) > 1e-08)
    stop("Frozen riskScore mismatch.")
  meta$riskScore <- risk
  meta$Probability <- plogis(eta)
  m <- meta[meta$Group == "AD", , drop = FALSE]
  if (nrow(m) != 97L)
    stop("Expected97 AD samples.")
  cut <- median(m$riskScore)
  m$Risk <- factor(ifelse(m$riskScore > cut, "High", "Low"), levels = c("Low", "High"))
  if (min(table(m$Risk)) < 3)
    stop("Median ties leave fewer than three AD samples in a group; no forced equal-size split.")
  cl <- read.csv(files[2], check.names = FALSE)
  if (!"Sample" %in% names(cl) && "SampleID" %in% names(cl))
    names(cl)[names(cl) == "SampleID"] <- "Sample"
  if (!all(c("Sample", "Age", "Sex") %in% names(cl)) || anyNA(cl$Sample) || anyDuplicated(cl$Sample))
    stop("Clinical needs unique Sample (or SampleID), Age, Sex.")
  ix <- match(m$Sample, cl$Sample)
  raw <- trimws(as.character(cl$Age[ix]))
  if ("Age_original" %in% names(cl)) {
    original <- trimws(as.character(cl$Age_original[ix]))
    take <- (is.na(raw) | raw %in% c("", "NA", "NaN")) & !is.na(original)
    raw[take] <- original[take]
  }
  age <- suppressWarnings(as.numeric(raw))
  upper <- !is.na(raw) & grepl("^90\\s*\\+$", raw)
  missing <- is.na(raw) | raw %in% c("", "NA", "NaN")
  if (any(!missing & !upper & (!is.finite(age) | age < 0 | age > 120)))
    stop("Unrecognized Age values: ", paste(unique(raw[!missing & !upper & (!is.finite(age) |
      age < 0 | age > 120)]), collapse = ","))
  agegroup <- ifelse(upper, ">80", ifelse(is.na(age), "Unknown", ifelse(age > 80, ">80", "<=80")))
  sexraw <- tolower(trimws(as.character(cl$Sex[ix])))
  map <- c(male = "Male", m = "Male", female = "Female", f = "Female")
  sex <- unname(map[sexraw])
  if (any(!is.na(sexraw) & !sexraw %in% c("", "na", "unknown") & is.na(sex)))
    stop("Unrecognized Sex values.")
  m$Age_original <- raw
  m$Age_numeric <- age
  m$AgeGroup <- factor(agegroup, levels = c("<=80", ">80", "Unknown"))
  m$Sex <- factor(ifelse(is.na(sex), "Unknown", sex), levels = c("Female", "Male", "Unknown"))
  write_table(data.frame(Sample = m$Sample, Clinical_matched = !is.na(ix)), "00_clinical_match.csv")
  a <- read_rdata(ep)
  e <- a$expr_gene
  if (is.null(e))
    e <- a$expr
  e <- as.matrix(e)
  if (is.null(rownames(e)) || is.null(colnames(e)) || anyDuplicated(rownames(e)) || anyDuplicated(colnames(e)))
    stop("Reviewed expression requires unique gene symbols and sample IDs.")
  if (!all(m$Sample %in% colnames(e)) || !all(setting_genes %in% rownames(e)))
    stop("Expression lacks AD samples or signature genes.")
  e <- e[, m$Sample, drop = FALSE]
  if (nrow(e) < 100L)
    stop("GSVA requires full normalized expression, not only three genes.")
  if (!is.null(a$pdata) && all(c("Sample", "Group") %in% names(a$pdata))) {
    px <- match(m$Sample, a$pdata$Sample)
    if (anyNA(px) || any(a$pdata$Group[px] != "AD"))
      stop("Reviewed expression pdata contradicts AD sample labels.")
  }
  keep <- apply(e, 1, function(v) all(is.finite(v)) && stats::sd(v) > 0)
  write_table(data.frame(Gene = rownames(e), Retained_for_GSVA = keep), "01_expression_QC.csv")
  if (!all(setting_genes %in% rownames(e)[keep]))
    stop("Signature expression is constant or nonfinite.")
  e <- e[keep, , drop = FALSE]
  write_table(m, "01_AD_risk_clinical.csv")
  write_table(data.frame(Cutoff = cut, Rule = "High > AD median; Low <= AD median", N_AD = nrow(m),
    Low = sum(m$Risk == "Low"), High = sum(m$Risk == "High")), "01_risk_cutoff.csv")
  write_table(data.frame(Gene = setting_genes, Coefficient = b[setting_genes], Training_mean = f$scale$mean[setting_genes],
    Training_SD = f$scale$sd[setting_genes]), "01_frozen_coefficients.csv")
  save_rdata(list(meta = m, expression = e, cutoff = cut, intercept = b["(Intercept)"], source_files = files,
    checksums = tools::md5sum(files)), obj("inputs"))
}

# 2. Hallmark GSVA 分析 ----------------------------------------------
# 原模块：bin/analysis/hallmark-GSVA.R；本次仅合并函数，保持运算逻辑不变。

# 按风险组做 Hallmark GSVA/比较，输出通路差异表与作图对象。
calculate_hallmark <- function() {
  f <- input_file
  gmt <- hallmark_file
  if (!file.exists(f))
    stop("Missing frozen risk molecular inputs.RData: ", f, "; set INPUT_RDS in config.R to the prior risk-group analysis input object.")
  if (!file.exists(gmt))
    stop("Missing Hallmark GMT. Run 00_prepare_hallmark.R once online, or copy existing GMT.")
  sources <- c(f, gmt)
  hashes <- tools::md5sum(sources)
  o <- read_rdata(f)
  m <- o$meta
  e <- as.matrix(o$expression)
  if (!is.data.frame(m) || !all(c("Sample", "Risk", "riskScore") %in% names(m)))
    stop("Input metadata needs Sample, Risk, riskScore.")
  if (anyNA(m$Sample) || anyDuplicated(m$Sample) || anyNA(m$Risk) || any(!m$Risk %in% c("Low",
    "High")) || any(!is.finite(m$riskScore)))
    stop("Invalid saved groups or scores.")
  if (anyNA(rownames(e)) || is.null(rownames(e)) || anyDuplicated(rownames(e)) || anyDuplicated(colnames(e)) ||
    !all(m$Sample %in% colnames(e)) || !is.numeric(e) || nrow(e) < 1000)
    stop("Require full normalized gene-symbol expression, not selected genes.")
  # Prior inputs object is AD-only; any explicit diagnosis column must agree. ------
  for (k in intersect(c("Group", "Diagnosis"), names(m))) if (any(!tolower(as.character(m[[k]])) %in%
    c("ad", "alzheimer", "alzheimer disease", "alzheimer's disease")))
    stop("Unexpected non-AD/unknown diagnosis in saved AD inputs: ", k)
  m$Risk <- factor(m$Risk, levels = c("Low", "High"))
  if (any(table(m$Risk) < 3))
    stop("Need at least 3 samples in each saved risk group.")
  if (!is.null(o$cutoff) && length(o$cutoff) == 1 && is.finite(o$cutoff)) {
    expected <- ifelse(m$riskScore > o$cutoff, "High", "Low")
    if (!identical(as.character(m$Risk), expected))
      stop("Saved groups differ from saved score cutoff.")
  }
  e <- e[, m$Sample, drop = FALSE]
  keep <- apply(e, 1, function(v) all(is.finite(v)) && stats::sd(v) > 0)
  write_table(data.frame(Gene = rownames(e), Retained = keep), "01_expression_QC.csv")
  e <- e[keep, , drop = FALSE]
  if (nrow(e) < 1000)
    stop("Too few genes after expression QC.")
  z <- strsplit(readLines(gmt, warn = FALSE), "\t", fixed = TRUE)
  if (length(z) != 50 || any(lengths(z) < 3))
    stop("Require complete 50-set Hallmark GMT.")
  namesgs <- vapply(z, `[`, character(1), 1)
  if (anyDuplicated(namesgs) || any(!startsWith(namesgs, "HALLMARK_")))
    stop("Invalid Hallmark GMT identifiers.")
  gs <- setNames(lapply(z, function(v) unique(trimws(v[-c(1, 2)]))), namesgs)
  mapped <- lapply(gs, intersect, rownames(e))
  sz <- lengths(mapped)
  eligible <- sz >= setting_min_size & sz <= setting_max_size
  write_table(data.frame(GeneSet = namesgs, Original_size = lengths(gs), Mapped_size = sz, Retained = eligible),
    "02_Hallmark_coverage.csv")
  gs <- mapped[eligible]
  if (length(gs) < 2)
    stop("Fewer than 2 Hallmark sets meet coverage limits.")
  cat("AD samples:", nrow(m), "; Low:", sum(m$Risk == "Low"), "; High:", sum(m$Risk == "High"),
    "; genes:", nrow(e), "; Hallmark sets:", length(gs), "\n")
  if ("gsvaParam" %in% getNamespaceExports("GSVA")) {
    param <- GSVA::gsvaParam(e, gs, kcdf = "Gaussian", minSize = setting_min_size, maxSize = setting_max_size,
      tau = 1, maxDiff = TRUE, absRanking = FALSE)
    scores <- GSVA::gsva(param, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  } else scores <- GSVA::gsva(e, gs, method = "gsva", kcdf = "Gaussian", min.sz = setting_min_size,
    max.sz = setting_max_size, mx.diff = TRUE, abs.ranking = FALSE, parallel.sz = 1, verbose = FALSE)
  scores <- as.matrix(scores)
  if (!identical(colnames(scores), m$Sample) || any(!is.finite(scores)))
    stop("Invalid GSVA scores/order.")
  design <- stats::model.matrix(~Risk, m)
  if (setting_adjust_age_sex) {
    if (!"Age" %in% names(m) && "Age_numeric" %in% names(m))
      m$Age <- m$Age_numeric
    if (!all(c("Age", "Sex") %in% names(m)) || any(!is.finite(m$Age)) || anyNA(m$Sex) || any(m$Sex ==
      "Unknown"))
      stop("Adjustment requires complete numeric Age and Sex, no Unknown.")
    m$Sex <- droplevels(factor(m$Sex))
    if (nlevels(m$Sex) < 2)
      stop("Need two sex categories for adjustment.")
    design <- stats::model.matrix(~Risk + Age + Sex, m)
  }
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design))
    stop("Confounded design or no residual degrees of freedom.")
  fit <- limma::eBayes(limma::lmFit(scores, design))
  res <- limma::topTable(fit, coef = "RiskHigh", number = Inf, sort.by = "none", adjust.method = "BH")
  res$GeneSet <- rownames(res)
  res$Mapped_size <- sz[res$GeneSet]
  res$Mean_Low <- rowMeans(scores[res$GeneSet, m$Risk == "Low", drop = FALSE])
  res$Mean_High <- rowMeans(scores[res$GeneSet, m$Risk == "High", drop = FALSE])
  res$Direction <- ifelse(res$t > 0, "Higher in High-risk", "Higher in Low-risk")
  res$FDR <- res$adj.P.Val
  res$Pass_FDR <- res$FDR < setting_fdr_cutoff
  # Correct all tested Hallmark sets; no FDR recalculation on the displayed subset. ------
  res <- res[order(res$FDR, res$P.Value, -abs(res$t)), ]
  pos <- head(res[res$Pass_FDR & res$t > 0, ], setting_top_per_direction)
  neg <- head(res[res$Pass_FDR & res$t < 0, ], setting_top_per_direction)
  q <- rbind(pos, neg)
  write_table(m, "01_saved_AD_risk_groups.csv")
  write_table(data.frame(Sample = m$Sample, design, check.names = FALSE), "03_limma_design.csv")
  write_table(data.frame(GeneSet = rownames(scores), scores, check.names = FALSE), "03_Hallmark_GSVA_scores.csv")
  write_table(res, "04_Hallmark_GSVA_limma_all.csv")
  write_table(q, "05_Hallmark_GSVA_displayed.csv")
  save_rdata(list(scores = scores, meta = m, design = design, results = res, displayed = q, cutoff = o$cutoff,
    source = sources, source_md5 = hashes), obj("Hallmark_GSVA"))
}

# 3. 脑组织免疫特征统计 ----------------------------------------------
# 原模块：bin/analysis/immune-tests.R；本次仅合并函数，保持运算逻辑不变。

# 把 P 值映射为显著性星号字符串（含 ****）。
stars <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-04, "****", ifelse(p < 0.001, "***", ifelse(p <
  0.01, "**", ifelse(p < 0.05, "*", "ns")))))
# 对矩阵各行做两组 Wilcoxon，汇总 P/FDR/星号。
wilcox_rows <- function(a, m, label = "Feature") {
  z <- do.call(rbind, lapply(rownames(a), function(k) {
    lo <- a[k, m$Risk == "Low"]
    hi <- a[k, m$Risk == "High"]
    p <- if (length(unique(c(lo, hi))) > 1L)
      suppressWarnings(wilcox.test(hi, lo, exact = FALSE)$p.value) else NA_real_
    data.frame(Feature = k, N_Low = length(lo), N_High = length(hi), Median_Low = median(lo),
      Median_High = median(hi), Median_difference = median(hi) - median(lo), P = p)
  }))
  z$FDR <- p.adjust(z$P, "BH", n = nrow(a))
  z$Label <- stars(z$FDR)
  names(z)[1] <- label
  z
}
# 各行特征与连续变量（如风险分）做相关（默认 Spearman）。
cor_rows <- function(a, m, method = setting_correlation_method) {
  z <- do.call(rbind, lapply(rownames(a), function(k) {
    x <- m$riskScore
    y <- a[k, ]
    ok <- is.finite(x) & is.finite(y)
    n <- sum(ok)
    r <- p <- NA_real_
    if (n >= 10 && length(unique(x[ok])) >= 3 && length(unique(y[ok])) >= 3) {
      t <- if (method == "spearman")
        suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)) else cor.test(x[ok], y[ok], method = "pearson")
      r <- unname(t$estimate)
      p <- t$p.value
    }
    data.frame(Cell = k, N = n, Correlation = r, P = p, Method = method)
  }))
  z$FDR <- p.adjust(z$P, "BH", n = nrow(a))
  z
}
# 读 GMT/基因集文件为命名列表（通路→基因向量）。
load_sets <- function(path) {
  z <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  z <- z[lengths(z) > 1]
  if (length(z) != 28 || any(lengths(z) < 3))
    stop("Require 28 Charoentong gene sets.")
  n <- vapply(z, `[`, character(1), 1)
  if (anyDuplicated(n))
    stop("Duplicate cell names.")
  setNames(lapply(z, function(v) unique(toupper(trimws(v[-c(1, 2)])))), n)
}
# 对表达矩阵计算 ssGSEA 分；过滤过小基因集。
ssgsea_score <- function(e, sets) {
  if (any(lengths(sets) < setting_immune_min_genes))
    stop("Insufficient measured genes; signatures are not silently dropped.")
  if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
    p <- GSVA::ssgseaParam(e, sets, minSize = setting_immune_min_genes, alpha = 0.25, normalize = TRUE)
    a <- GSVA::gsva(p, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  } else a <- GSVA::gsva(e, sets, method = "ssgsea", min.sz = setting_immune_min_genes, tau = 0.25,
    ssgsea.norm = TRUE, parallel.sz = 1, verbose = FALSE)
  a <- as.matrix(a)
  if (!setequal(rownames(a), names(sets)) || !setequal(colnames(a), colnames(e)) || any(!is.finite(a)))
    stop("Invalid ssGSEA output.")
  a[names(sets), colnames(e), drop = FALSE]
}

# 4. ESTIMATE 分数读取和计算 ----------------------------------------------
# 原模块：bin/analysis/estimate.R；本次仅合并函数，保持运算逻辑不变。

# Older ESTIMATE builds resolve data through the attached package search path. ------
# Explicitly load the installed package's datasets into a private lookup environment, ------
# then bind unchanged copies of the official functions to that environment. ------
# 定位或包装本地 ESTIMATE 计算接口，避免依赖不稳定远程调用。
local_estimate_api <- function() {
  require_packages("estimate")
  ns <- asNamespace("estimate")
  env <- new.env(parent = ns)
  for (n in c("common_genes", "SI_geneset")) {
    if (exists(n, envir = ns, inherits = FALSE))
      assign(n, get(n, envir = ns, inherits = FALSE), envir = env) else suppressWarnings(utils::data(list = n, package = "estimate", envir = env))
    if (!exists(n, envir = env, inherits = FALSE))
      stop("ESTIMATE internal dataset missing: ", n, ". Reinstall the official estimate package; do not substitute unrelated gene lists.")
  }
  cg <- get("common_genes", envir = env, inherits = FALSE)
  sg <- get("SI_geneset", envir = env, inherits = FALSE)
  if (!is.data.frame(cg) || !all(c("GeneSymbol", "EntrezID") %in% names(cg)) || !nrow(cg))
    stop("Invalid installed ESTIMATE common_genes dataset.")
  if (is.null(dim(sg)) || nrow(sg) != 2L || ncol(sg) < 2L)
    stop("Invalid installed ESTIMATE SI_geneset dataset.")
  bind_rows_fill <- function(n) {
    original <- getExportedValue("estimate", n)
    fn <- original
    environment(fn) <- env
    if (!identical(body(fn), body(original)) || !identical(formals(fn), formals(original)))
      stop("Official ESTIMATE function changed unexpectedly.")
    fn
  }
  list(filter = bind_rows_fill("filterCommonGenes"), score = bind_rows_fill("estimateScore"), data_env = env)
}
# 读外部 Sample,ImmuneScore CSV，并按 samples 对齐。
read_estimate_csv <- function(path, samples) {
  q <- read.csv(path, check.names = FALSE)
  if (!all(c("Sample", "ImmuneScore") %in% names(q)) || anyDuplicated(q$Sample))
    stop("ESTIMATE CSV requires unique Sample,ImmuneScore.")
  ix <- match(samples, q$Sample)
  if (anyNA(ix) || any(!is.finite(q$ImmuneScore[ix])))
    stop("ESTIMATE CSV lacks finite scores for AD samples.")
  q[ix, , drop = FALSE]
}
# 现场计算 ESTIMATE 免疫/基质等分数；不满足共有基因数则报错。
compute_estimate <- function(e) {
  api <- local_estimate_api()
  ed <- file.path(analysis_dir, "objects/ESTIMATE")
  dir.create(ed, recursive = TRUE, showWarnings = FALSE)
  inp <- file.path(ed, "native_expression.tsv")
  common <- file.path(ed, "common_genes.gct")
  score <- file.path(ed, "estimate_scores.gct")
  write.table(data.frame(GeneSymbol = rownames(e), e, check.names = FALSE), inp, sep = "\t", quote = FALSE,
    row.names = FALSE)
  save_rdata(mget(c("common_genes", "SI_geneset"), envir = api$data_env, inherits = FALSE), file.path(ed,
    "installed-package-datasets.RData"))
  write_table(data.frame(Dataset = c("common_genes", "SI_geneset"), Rows = c(nrow(api$data_env$common_genes),
    nrow(api$data_env$SI_geneset)), Columns = c(ncol(api$data_env$common_genes), ncol(api$data_env$SI_geneset)),
    Source = "Installed estimate package; explicit private load"), "05_ESTIMATE_dataset_audit.csv")
  api$filter(input.f = inp, output.f = common, id = "GeneSymbol")
  co <- read.delim(common, skip = 2, row.names = 1, check.names = FALSE)
  if (nrow(co) < setting_estimate_min_common)
    stop("ESTIMATE mapped common genes=", nrow(co), " < ", setting_estimate_min_common, "; review full expression input.")
  write_table(data.frame(Common_genes = nrow(co), All_input_genes = nrow(e), Platform = setting_estimate_platform,
    Package = as.character(packageVersion("estimate"))), "05_ESTIMATE_coverage.csv")
  api$score(input.ds = common, output.ds = score, platform = setting_estimate_platform)
  q <- read.delim(score, skip = 2, row.names = 1, check.names = FALSE)
  if (!"ImmuneScore" %in% rownames(q))
    stop("ESTIMATE output lacks ImmuneScore.")
  vals <- as.numeric(q["ImmuneScore", -1])
  nms <- colnames(q)[-1]
  data.frame(Sample = nms, ImmuneScore = vals)
}

