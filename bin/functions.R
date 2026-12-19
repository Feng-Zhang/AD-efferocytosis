# 小型通用辅助函数（历史遗留；新分析优先用 Workflow-Utils / Figure-Utils）。
# 本文件可被独立 source，不依赖 init.R 路径体系。

# 按分组给 PCA 散点图上色。
# 输入：含 PC 与分组列的数据框；输出：ggplot 对象。
plot_pca <- function(dat, PC1 = "PC1", PC2 = "PC2", group = "group") {
  ggplot(dat, aes(x = .data[[PC1]], y = .data[[PC2]], color = .data[[group]])) +
    geom_point() +
    theme_classic()
}

# 用 z 分数找出离群点下标。
# 输入：数值向量；num_sd：|z| 阈值（默认 4）。
# 输出：满足 |z| > num_sd 的索引；非向量时给出警告并强制转换。
get_outlier_idx <- function(x, num_sd = 4) {
  if (!is.vector(x)) warning("x is not vector, Please input a vector")
  x <- as.numeric(x)
  z <- (x - mean(x, na.rm = T)) / sd(x, na.rm = T)
  idx <- which(z > num_sd | z < -num_sd)
  idx
}
