# Preprocessing：GSE132903 两阶段预处理（probe→gene，再注释冲突审定）。
# 谁调用：scripts/01-GSE132903-preprocessing.R、返修 T02 等。
# 输入：series-matrix、GPL10558、可选 sample_metadata.csv。
# 输出：GSE132903-preprocessed.RData 与 GSE132903-annotation-reviewed.RData。
# 两函数各自隔离本地变量；阶段2 严格依赖阶段1 产物。

# 1. GSE132903 probe→gene preprocessing -----------------------------------
# 阶段1：把 GSE132903 series-matrix + GPL10558 收成 gene×sample 表达与分组。
# 输入：temp-data 下 matrix/GPL/可选 sample_metadata.csv。
# 输出：output-results/01_expression/GSE132903-preprocessed.RData，以及 00_GSE132903_Preprocessing/tables 审计表。
# 不做二次 log2/分位数标准化；多样针同基因用 limma::avereps。
run_preprocessing <- function(project_dir) {
  temp_dir <- file.path(project_dir, "temp-data")
  generated_dir <- file.path(project_dir, "output-results", "01_expression")
  dir.create(generated_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- file.path(project_dir, "output-results")
  find_input <- function(name, required = TRUE) {
    paths <- list.files(temp_dir, recursive = TRUE, full.names = TRUE)
    hits <- paths[basename(paths) == name & !dir.exists(paths)]
    if (length(hits) > 1L)
      stop("Duplicate input: ", name, ": ", paste(hits, collapse = "; "))
    if (!length(hits)) {
      if (required)
        stop("Missing input under temp-data: ", name)
      return(file.path(temp_dir, name))
    }
    hits[1]
  }

  if (!requireNamespace("limma", quietly = TRUE)) stop("Please install limma.")
  matrix_file <- find_input("GSE132903_series_matrix.txt.gz")
  platform_file <- find_input("GPL10558.txt")
  metadata_file <- find_input("sample_metadata.csv", required = FALSE)
  setting_strict_cohort_check <- TRUE
  preprocess_dir <- file.path(output_dir, "00_GSE132903_Preprocessing")
  dir.create(file.path(preprocess_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  tab <- function(x, name) write.csv(x, file.path(preprocess_dir, "tables", paste0(name, ".csv")),
    row.names = FALSE, na = "")
  obj <- function(x, name) {
    save_rdata(x, file.path(generated_dir, paste0(name, ".RData")))
  }
  read_lines <- function(path) {
    if (!file.exists(path))
      stop("Missing local file: ", path)
    con <- if (grepl("\\.gz$", path))
      gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con))
    readLines(con, warn = FALSE)
  }
  read_geo_table <- function(lines, begin, end) {
    a <- which(trimws(lines) == begin)
    b <- which(trimws(lines) == end)
    if (length(a) != 1L || length(b) != 1L || b <= a + 1L)
      stop("Invalid GEO table markers: ", begin)
    read.delim(text = paste(lines[seq.int(a + 1L, b - 1L)], collapse = "\n"), check.names = FALSE,
      quote = "\"", comment.char = "", colClasses = "character", na.strings = c("NA", "null", ""))
  }

  # 1. Local series-matrix parsing, preserving all original sample metadata. ------
  lines <- read_lines(matrix_file)
  raw <- read_geo_table(lines, "!series_matrix_table_begin", "!series_matrix_table_end")
  probe_ids <- raw[[1]]
  expr_probe <- as.matrix(raw[-1])
  storage.mode(expr_probe) <- "double"
  rownames(expr_probe) <- probe_ids
  if (anyDuplicated(probe_ids) || anyDuplicated(colnames(expr_probe))) stop("Duplicate probe or sample IDs in input.")
  headers <- lines[grepl("^!Sample_", lines)]
  parts <- lapply(headers, function(z) strsplit(gsub("\"", "", z, fixed = TRUE), "\t")[[1]])
  if (any(lengths(parts) != ncol(expr_probe) + 1L)) stop("Malformed sample metadata.")
  meta_raw <- as.data.frame(vapply(parts, function(z) z[-1], character(ncol(expr_probe))), check.names = FALSE)
  colnames(meta_raw) <- make.unique(vapply(parts, function(z) sub("^!Sample_", "", z[1]), ""))
  rownames(meta_raw) <- colnames(expr_probe)
  tab(data.frame(Sample = rownames(meta_raw), meta_raw, check.names = FALSE), "01_original_GEO_metadata")
  if ("geo_accession" %in% names(meta_raw) && !identical(as.character(meta_raw$geo_accession), colnames(expr_probe))) stop("GEO sample accession order mismatch.")

  # Recognize only explicit diagnoses or AD_/ND_ identifiers; never infer from ------
  # a study description mentioning Alzheimer disease in all samples. ------
  decode_group <- function(v) {
    v <- tolower(trimws(sub("^[^:]+:\\s*", "", as.character(v))))
    out <- rep(NA_character_, length(v))
    out[v %in% c("ad", "alzheimer's disease", "alzheimer disease", "alzheimers disease") | grepl("^ad[_ -][0-9]",
      v)] <- "AD"
    out[v %in% c("nd", "control", "non-demented", "non demented", "nondemented", "non-demented control",
      "non-demented controls") | grepl("^nd[_ -][0-9]", v)] <- "Control"
    out
  }
  group_candidates <- lapply(meta_raw, decode_group)
  group <- vapply(seq_len(nrow(meta_raw)), function(i) {
    x <- unique(na.omit(vapply(group_candidates, `[`, "", i)))
    if (length(x) == 1L)
      x else NA_character_
  }, "")
  pdata <- data.frame(Sample = colnames(expr_probe), Group = group)
  if (file.exists(metadata_file)) {
    supplied <- read.csv(metadata_file, check.names = FALSE)
    if (!all(c("Sample", "Group") %in% names(supplied)) || anyDuplicated(supplied$Sample))
      stop("sample_metadata.csv requires unique Sample and Group columns.")
    if (!setequal(supplied$Sample, colnames(expr_probe)))
      stop("Metadata sample IDs must exactly match the matrix.")
    pdata <- supplied[match(colnames(expr_probe), supplied$Sample), , drop = FALSE]
  }
  tab(pdata, "02_sample_metadata_review")
  if (anyNA(pdata$Group) || !all(pdata$Group %in% c("AD", "Control"))) stop("Unresolved group labels. Review 01/02 CSV; save corrected Sample,Group as temp-data/sample_metadata.csv.")
  pdata$Group <- factor(pdata$Group, levels = c("Control", "AD"))
  rownames(pdata) <- pdata$Sample
  if (setting_strict_cohort_check && (nrow(pdata) != 195L || sum(pdata$Group == "AD") != 97L || sum(pdata$Group ==
    "Control") != 98L)) stop("Unexpected cohort counts: expected 97 AD + 98 Control. Review metadata before changing check.")
  if (!any(is.finite(expr_probe)) || max(expr_probe, na.rm = TRUE) > 100) stop("Expression does not look like the deposited normalized log2-scale matrix.")
  # The deposited data underwent lumi VST + quantile normalization. No second ------
  # log2 transform, no second quantile normalization, and no invented batch. ------

  # 2. GPL10558 probe annotation: remove missing/ambiguous symbols, average ------
  # multiple probes for the same gene on the deposited transformed scale. ------
  gpl_lines <- read_lines(platform_file)
  if (any(trimws(gpl_lines) == "!platform_table_begin")) {
    ann <- read_geo_table(gpl_lines, "!platform_table_begin", "!platform_table_end")
  } else {
    start <- which(grepl("^\"?ID\"?\t", gpl_lines))[1]
    if (is.na(start))
      stop("GPL10558 annotation needs an ID header and Symbol column.")
    ann <- read.delim(text = paste(gpl_lines[start:length(gpl_lines)], collapse = "\n"), quote = "\"",
      comment.char = "", check.names = FALSE, colClasses = "character")
  }
  if (!all(c("ID", "Symbol") %in% names(ann))) stop("GPL10558 requires ID and Symbol columns.")
  if (anyDuplicated(ann$ID)) stop("Duplicate annotation probe IDs; review GPL file.")
  symbols <- trimws(ann$Symbol[match(rownames(expr_probe), ann$ID)])
  mapped <- !is.na(symbols) & nzchar(symbols) & !symbols %in% c("---", "NA", "null") & !grepl("///|;|,|\\|",
    symbols)
  finite <- rowSums(!is.finite(expr_probe)) == 0L
  tab(data.frame(Probe = rownames(expr_probe), Gene = symbols, Valid_mapping = mapped, Complete_expression = finite,
    Retained = mapped & finite), "03_probe_annotation_audit")
  keep <- mapped & finite
  if (sum(keep) < 1000L) stop("Too few usable probes. Check ID mapping and expression scale.")
  expr_gene <- limma::avereps(expr_probe[keep, , drop = FALSE], ID = symbols[keep])
  expr_gene <- expr_gene[apply(expr_gene, 1, sd) > 0, , drop = FALSE]
  stopifnot(identical(colnames(expr_gene), pdata$Sample), !anyDuplicated(rownames(expr_gene)))
  obj(list(expr_gene = expr_gene, pdata = pdata), "GSE132903_preprocessed")
  tab(data.frame(Item = c("Input probes", "Annotated complete probes", "Unique variable genes", "AD samples",
    "Control samples"), N = c(nrow(expr_probe), sum(keep), nrow(expr_gene), sum(pdata$Group == "AD"),
    sum(pdata$Group == "Control"))), "04_preprocessing_counts")

  inputs <- c(matrix_file, platform_file, if (file.exists(metadata_file)) metadata_file)
  write.csv(data.frame(File = substring(inputs, nchar(project_dir) + 2L), MD5 = unname(tools::md5sum(inputs))),
    file.path(preprocess_dir, "tables", "00_input_checksums.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(preprocess_dir, "sessionInfo.txt"))
  cat("Saved:", file.path(generated_dir, "GSE132903-preprocessed.RData"), "\n")
  cat("Dimensions:", nrow(expr_gene), "x", ncol(expr_gene), "\n")
  invisible(TRUE)
}

# 2. historical annotation conflict resolution -----------------------------------
# 阶段2：解决历史大小写/别名冲突（GCOM1/Gcom1、RG9MTD1/Rg9mtd1），不合并、不改核心基因数值。
# 依赖阶段1 的 preprocessed 对象；输出 GSE132903-annotation-reviewed.RData 与 annotation_review_resolution.csv。
run_annotation_review <- function(project_dir) {
  temp_dir <- file.path(project_dir, "temp-data")
  generated_dir <- file.path(project_dir, "output-results", "01_expression")
  dir.create(generated_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- file.path(project_dir, "output-results")
  find_input <- function(name, required = TRUE) {
    paths <- list.files(temp_dir, recursive = TRUE, full.names = TRUE)
    hits <- paths[basename(paths) == name & !dir.exists(paths)]
    if (length(hits) > 1L)
      stop("Duplicate input: ", name, ": ", paste(hits, collapse = "; "))
    if (!length(hits)) {
      if (required)
        stop("Missing input under temp-data: ", name)
      return(file.path(temp_dir, name))
    }
    hits[1]
  }

  src <- file.path(generated_dir, "GSE132903-preprocessed.RData")
  o <- read_rdata(src)
  e <- o$expr_gene
  if (is.null(e)) e <- o$expr
  if (is.null(e) || is.null(o$pdata)) stop("Missing expression or pdata")
  e <- as.matrix(e)
  if (!is.numeric(e) || is.null(rownames(e)) || is.null(colnames(e))) stop("Invalid expression matrix")
  original <- trimws(rownames(e))
  expected <- c("GCOM1", "Gcom1", "RG9MTD1", "Rg9mtd1")
  stopifnot(!anyNA(original), all(vapply(expected, function(g) sum(original == g) == 1L, logical(1))))
  remove <- original %in% c("Gcom1", "Rg9mtd1")
  audit <- data.frame(Original_Symbol = expected, Platform_Entrez_ID = c("145781", "145781", "54931",
    "131909"), Action = c("Retain", "Exclude", "Retain", "Exclude"), Reason = c("Retain original uppercase gene-level representative",
    "Alternative transcript group; no averaging of existing summaries", "Retain historical RG9MTD1 row; Entrez 54931 corresponds to TRMT10C",
    "Conflicting historical annotation; do not merge with Entrez 54931"))
  fixed <- e[!remove, , drop = FALSE]
  rownames(fixed) <- toupper(original[!remove])
  stopifnot(nrow(fixed) == 28857L, ncol(fixed) == 195L, !anyDuplicated(rownames(fixed)), !anyDuplicated(colnames(fixed)))
  for (g in c("BIRC3", "CD44", "NFKBIA")) {
    i <- which(original == g)
    stopifnot(length(i) == 1L, identical(as.numeric(e[i, ]), as.numeric(fixed[g, ])))
  }
  m <- as.data.frame(o$pdata)
  samples <- if ("Sample" %in% names(m)) as.character(m$Sample) else if ("SampleID" %in% names(m)) as.character(m$SampleID) else rownames(m)
  stopifnot(identical(samples, colnames(fixed)))
  outdir <- file.path(output_dir, "00_GSE132903_Preprocessing", "tables")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  write.csv(audit, file.path(outdir, "annotation_review_resolution.csv"), row.names = FALSE)
  dest <- file.path(generated_dir, "GSE132903-annotation-reviewed.RData")
  save_rdata(list(expr_gene = fixed, pdata = o$pdata, preprocessing_note = list(source = substring(src,
    nchar(project_dir) + 2L), source_md5 = unname(tools::md5sum(src)), rule = "Retain original uppercase representatives; exclude conflicting mixed-case rows",
    audit = audit)), dest)
  cat("Saved:", dest, "\nDimensions:", nrow(fixed), "x", ncol(fixed), "\n")
  cat("Core gene values unchanged; no averaging or additional normalization.\n")
  invisible(TRUE)
}
