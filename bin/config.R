# 0. 分析参数配置 ----------------------------------------------------------
# 本文件由 bin/init.R source，集中存放流水线可调参数。
# 改阈值/种子/基因列表时只改这里，避免在各 scripts 中散落硬编码。
# 外部原始输入放 temp-data/small-data；本文件不含路径，也不写入生成数据。

# --- 随机性与交叉验证 ---
setting_seed <- 20261019L                 # 主分析随机种子（划分、模型等）
setting_train_fraction <- 0.8             # 训练集比例（其余为测试集）
setting_cv_k <- 10L                       # K 折交叉验证的折数
setting_cv_repeats <- 5L                  # 交叉验证重复次数
setting_rf_trees <- 500L                  # 随机森林树数

# --- 表达预处理与可解释性 ---
# 特征缩放协议：先在共享背景上做百分位秩，再用训练集 mean/sd 标准化
setting_preprocess <- "fixed_shared_assay_background_percentile_rank_then_training_mean_sd"
setting_shap_background_n <- 80L          # SHAP 背景样本数

# --- 差异表达 / 效应量阈值 ---
setting_p_cutoff <- 0.05                  # 名义 P 或配套阈值（按调用处解释）
setting_effect_cutoff <- 0.25             # |效应量| 下限（如 |logFC|）
setting_deg_covariates <- character(0)    # DEG 设计矩阵额外协变量；空=不校正

# --- PPI hub 与签名基因 ---
setting_branches <- "Efferocytosis"       # 当前分析分支名
setting_algorithms <- c("MCC", "DMNC", "Degree", "EPC", "MNC")  # cytoHubba 五算法
setting_top_n <- 15L                      # 各算法取 Top N 后做交集
setting_genes <- c("BIRC3", "CD44", "NFKBIA")  # 冻结的三基因签名（主模型）

# --- 富集与展示 ---
setting_min_size <- 10L                   # 基因集最小基因数
setting_max_size <- 500L                  # 基因集最大基因数
setting_top_per_direction <- 5L           # 每个方向（上/下调）展示的通路条数
setting_fdr_cutoff <- 0.05                # FDR 显著性阈值

# --- 风险组 / 免疫相关 ---
setting_adjust_age_sex <- FALSE           # 是否在相关分析中校正年龄/性别
setting_correlation_method <- "spearman"  # 相关方法
setting_estimate_platform <- "illumina"   # ESTIMATE 平台设定
setting_estimate_min_common <- 5000L      # ESTIMATE 与表达矩阵的最少共有基因
setting_estimate_scores_csv <- ""         # 可选外部 ImmuneScore CSV（相对项目根）；空=现场计算
setting_immune_min_genes <- 5L            # 免疫基因集最少命中基因数
setting_remove_signature_sensitivity <- FALSE  # TRUE 才跑去签名敏感性；主文默认 FALSE

# --- 亚型分析 ---
setting_seed_subtype <- 20261025L         # 一致性聚类专用种子（与主分析种子分开）
