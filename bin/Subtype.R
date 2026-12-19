# Subtype：AD 样本基于 12 个 PPI hub 的一致性聚类、稳定性与亚型 DEG。
# 谁调用：scripts/07-AD-subtyping.R、08-subtype-ORA-immune.R。
# 输入：审定表达谱与 hub 列表；输出：C1/C2 标签、稳定性表、差异表达结果。
# 本文件只定义函数；出图在 manuscript-code。

# 1. 分组检验和 ssGSEA ----------------------------------------------
# 原模块：bin/analysis/group-tests.R；本次仅合并函数，保持运算逻辑不变。

# 对每个特征做 C1 vs C2 Wilcoxon，并给出 BH-FDR 与显著性星号。
# 输入：特征×样本矩阵 e，命名向量 labels（样本→C1/C2）。
# 输出：list(tests=检验表, long=长表便于作图)。
group_tests <- function(e, labels) {
  e <- e[, names(labels), drop = FALSE]
  t <- do.call(rbind, lapply(rownames(e), function(g) data.frame(Feature = g, P = wilcox.test(e[g,
    labels == "C1"], e[g, labels == "C2"], exact = FALSE)$p.value)))
  t$FDR <- p.adjust(t$P, "BH")
  t$Stars <- ifelse(t$FDR < 0.001, "***", ifelse(t$FDR < 0.01, "**", ifelse(t$FDR < 0.05, "*",
    "ns")))
  list(tests = t, long = data.frame(Feature = rep(rownames(e), each = ncol(e)), Sample = rep(colnames(e),
    nrow(e)), Value = as.numeric(t(e)), Subtype = rep(unname(labels), nrow(e))))
}
# 用 GSVA ssGSEA 给样本打基因集分（兼容新旧 GSVA API）。
# 输入：表达矩阵 e、基因集列表 sets；输出：基因集×样本分值矩阵。
ssgsea <- function(e, sets) {
  if ("ssgseaParam" %in% getNamespaceExports("GSVA"))
    GSVA::gsva(GSVA::ssgseaParam(e, sets, minSize = 5, maxSize = Inf, alpha = 0.25, normalize = TRUE),
      verbose = FALSE, BPPARAM = BiocParallel::SerialParam()) else GSVA::gsva(e, sets, method = "ssgsea", min.sz = 5, tau = 0.25, ssgsea.norm = TRUE, parallel.sz = 1,
    verbose = FALSE)
}

# 2. 亚型聚类输入构建 ----------------------------------------------
# 原模块：bin/analysis/subtype-input.R；本次仅合并函数，保持运算逻辑不变。

# 构建亚型分析输入：筛 97 例 AD、校验 12 个 PPI hub、写出 QC 与 analysis-input.RData。
# 依赖全局 input_file / hub_file；hub 必须恰好 12 个且全在表达矩阵中。
run_inputs <- function() {
  o <- read_rdata(input_file)
  e <- o$expr_gene
  if (is.null(e))
    e <- o$expr
  m <- as.data.frame(o$pdata)
  if (is.null(e) || !nrow(m))
    stop("RDS requires expression and pdata.")
  e <- as.matrix(e)
  rn <- toupper(trimws(rownames(e)))
  if (!is.numeric(e) || is.null(rn) || anyNA(rn) || any(!nzchar(rn)) || anyDuplicated(rn) || anyDuplicated(colnames(e)))
    stop("Unique numeric gene-by-sample expression required; use reviewed RDS.")
  rownames(e) <- rn
  if (!"Sample" %in% names(m))
    m$Sample <- if ("SampleID" %in% names(m))
      m$SampleID else rownames(m)
  if (anyNA(m$Sample) || anyDuplicated(m$Sample) || !setequal(colnames(e), m$Sample) || !"Group" %in%
    names(m))
    stop("Invalid sample metadata.")
  m <- m[match(colnames(e), m$Sample), , drop = FALSE]
  ad <- tolower(trimws(as.character(m$Group))) %in% c("ad", "alzheimer disease", "alzheimer's disease")
  if (sum(ad) != 97L)
    stop("Expected 97 AD samples.")
  m <- m[ad, , drop = FALSE]
  e <- e[, ad, drop = FALSE]
  for (k in intersect(c("Donor", "donor_id", "individual"), names(m))) if (anyDuplicated(m[[k]]))
    stop("Repeated donor identities; review upstream.")
  g <- read.csv(hub_file, check.names = FALSE)
  if (!"Gene" %in% names(g))
    stop("PPI hub CSV needs Gene column.")
  genes <- toupper(trimws(as.character(g$Gene)))
  if (length(genes) != 12 || anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes))
    stop("Require exactly 12 unique PPI hub genes; never pad or truncate.")
  if (!all(genes %in% rownames(e)))
    stop("Some PPI hub genes are absent from expression.")
  good <- apply(e, 1, function(x) all(is.finite(x)) && sd(x) > 0)
  write_table(data.frame(Gene = rownames(e), Finite_variable = good), "01_gene_QC.csv")
  if (!all(good[match(genes, rownames(e))]))
    stop("Hub genes must be finite and variable within AD.")
  e <- e[good, , drop = FALSE]
  if (nrow(e) < 5000)
    stop("Need full transcriptome, not only the 12 hubs.")
  z <- t(scale(t(e[genes, , drop = FALSE])))
  write_table(m, "01_AD_metadata.csv")
  write_table(data.frame(Gene = genes), "01_hub12_genes.csv")
  write_table(data.frame(Input = c(project_relative(input_file), project_relative(hub_file)), MD5 = unname(tools::md5sum(c(input_file,
    hub_file)))), "01_input_provenance.csv")
  save_rdata(list(e = e, z = z, m = m, genes = genes, input_md5 = unname(tools::md5sum(input_file))),
    objpath("analysis-input.RData"))
}

# 3. 一致性聚类 ----------------------------------------------
# 原模块：bin/analysis/subtype-consensus.R；本次仅合并函数，保持运算逻辑不变。

# Adjusted Rand Index：比较两种聚类标签一致性（0~1，越高越一致）。
ari <- function(a, b) {
  t <- table(a, b)
  ch <- function(x) x * (x - 1)/2
  n <- sum(t)
  matrix_a <- sum(ch(rowSums(t)))
  branch_dir <- sum(ch(colSums(t)))
  edge_data <- matrix_a * branch_dir/ch(n)
  den <- (matrix_a + branch_dir)/2 - edge_data
  if (abs(den) < 1e-12)
    return(as.numeric(identical(as.vector(outer(a, a, "==")), as.vector(outer(b, b, "==")))))
  (sum(ch(t)) - edge_data)/den
}
# 在 12 hub 上做 ConsensusClusterPlus（pearson/euclidean，K=2..maxK）。
# 写稳定性指标、ARI、选定 K 的 C1/C2 标签（按锚点基因表达排序命名）。
run_consensus <- function() {
  require_packages(c("ConsensusClusterPlus", "cluster", "qpdf"))
  o <- load_data()
  z <- o$z
  allcc <- allmet <- list()
  for (mode in c("pearson", "euclidean")) {
    message("Consensus: ", mode, "; 12 hubs; K2-6; 1000 resamples")
    dest <- objpath(paste0("native_", mode))
    dir.create(dest, showWarnings = FALSE)
    cc <- ConsensusClusterPlus::ConsensusClusterPlus(z, maxK = setting_max_k, reps = setting_reps,
      pItem = 0.8, pFeature = 1, clusterAlg = "pam", distance = mode, seed = setting_seed,
      title = dest, plot = NULL, verbose = FALSE)
    allcc[[mode]] <- cc
    save_rdata(cc, objpath(paste0("consensus_", mode, ".RData")))
    dd <- if (mode == "pearson")
      as.dist(pmax(1 - cor(z), 0)) else dist(t(z))
    met <- do.call(rbind, lapply(2:setting_max_k, function(k) {
      cm <- cc[[k]]$consensusMatrix
      v <- cm[upper.tri(cm)]
      cl <- cc[[k]]$consensusClass[colnames(z)]
      grid <- seq(0, 1, length.out = 1001)
      cdf <- vapply(grid, function(t) mean(v <= t), numeric(1))
      area <- sum(diff(grid) * (head(cdf, -1) + tail(cdf, -1))/2)
      sz <- table(cl)
      write_table(data.frame(Sample = names(cl), Cluster = unname(cl)), paste0("02_membership_",
        mode, "_K", k, ".csv"))
      data.frame(Distance = mode, K = k, Area = area, PAC_01_09 = mean(v > 0.1 & v < 0.9),
        Consensus_silhouette = mean(cluster::silhouette(as.integer(cl), as.dist(1 - cm))[,
          3]), Input_distance_silhouette = mean(cluster::silhouette(as.integer(cl), dd)[,
          3]), Smallest_cluster = min(sz), Largest_cluster = max(sz))
    }))
    met$Relative_area_change <- c(met$Area[1], diff(met$Area)/head(met$Area, -1))
    allmet[[mode]] <- met
  }
  write_table(do.call(rbind, allmet), "02_stability_both_distances.csv")
  write_table(do.call(rbind, lapply(2:setting_max_k, function(k) data.frame(K = k, ARI = ari(allcc$pearson[[k]]$consensusClass[colnames(z)],
    allcc$euclidean[[k]]$consensusClass[colnames(z)])))), "02_distance_agreement_ARI.csv")
  cc <- allcc[[setting_primary_distance]]
  raw <- cc[[setting_select_k]]$consensusClass[colnames(z)]
  anchor <- sort(o$genes)[1]
  mu <- tapply(o$e[anchor, ], raw, mean)
  ord <- order(mu, names(mu))
  map <- setNames(paste0("C", seq_along(ord)), names(mu)[ord])
  labels <- setNames(unname(map[as.character(raw)]), colnames(z))
  save_rdata(list(labels = labels, genes = o$genes, K = setting_select_k, distance = setting_primary_distance,
    anchor = anchor), objpath("clusters.RData"))
  write_table(data.frame(Sample = names(labels), Subtype = unname(labels)), "02_selected_membership.csv")
  write_table(data.frame(Subtype = c("C1", "C2"), N = as.integer(table(factor(labels, levels = c("C1",
    "C2"))))), "02_cluster_sizes.csv")
  write_table(unique(data.frame(Native_cluster = as.integer(raw), Subtype = unname(labels))), "02_native_cluster_label_map.csv")

  save_rdata(list(cc = allcc, metrics = allmet, z = z, labels = labels), objpath("consensus-result.RData"))
}

# 4. 亚型差异表达分析 ----------------------------------------------
# 原模块：bin/analysis/subtype-DE.R；本次仅合并函数，保持运算逻辑不变。

# limma 亚型差异：对比 C2−C1，按 FDR 与 |logFC| 阈值标注 Up/Down/Not。
run_deg <- function() {
  require_packages("limma")
  o <- load_data()
  labels <- load_labels()
  e <- o$e[, names(labels), drop = FALSE]
  m <- data.frame(Subtype = factor(unname(labels), levels = c("C1", "C2")))
  design <- model.matrix(~0 + Subtype, m)
  colnames(design) <- c("C1", "C2")
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(e, design), limma::makeContrasts(C2 -
    C1, levels = design)), trend = TRUE)
  d <- limma::topTable(fit, number = Inf, sort.by = "P")
  d$Gene <- rownames(d)
  d$Effect <- d$logFC
  d$Direction <- ifelse(d$adj.P.Val < setting_de_fdr & d$Effect > setting_de_effect, "Up", ifelse(d$adj.P.Val <
    setting_de_fdr & d$Effect < -setting_de_effect, "Down", "Not"))
  write_table(d, "05_subtype_DE_all.csv")
  write_table(d[d$Direction != "Not", ], "05_subtype_DEGs.csv")
  save_rdata(d, objpath("subtype-DE.RData"))
  write_table(data.frame(Contrast = "C2 minus C1", FDR = setting_de_fdr, Absolute_native_effect = setting_de_effect,
    Up = sum(d$Direction == "Up"), Down = sum(d$Direction == "Down")), "05_DE_summary.csv")
}

