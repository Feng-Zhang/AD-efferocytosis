# 0. 图件入口初始化 --------------------------------------------------------
# 由 manuscript-code 在 source(bin/init.R) 之后再 source 本文件。
# 作用：加载 Figure-Utils、统一 Arial/Lancet 配色与经典主题，并提供 export()。
# 只做可视化；统计对象应已由 scripts 写入 plot-inputs。

require_packages(c("ggplot2", "ragg", "systemfonts", "patchwork"))
source(file.path(bin_dir, "Figure-Utils.R"))
figure_use_arial()
library(ggplot2)

# 全局字体、配色与主题（Lancet 风格色板）
setting_font <- "Arial"
palette_colours <- c("#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A",
  "#ADB6B6", "#1B1919")
subtype_colours <- c(C1 = palette_colours[1], C2 = palette_colours[2])   # 亚型 C1/C2
group_colours <- c(Control = palette_colours[1], AD = palette_colours[2]) # 对照 vs AD
setting_dpi <- 300L
theme_set(theme_classic(base_family = setting_font, base_size = 11) + theme(axis.text = element_text(colour = "black"),
  legend.position = "bottom"))

# 导出图件：PDF 写到 manuscript-code/<fig>/，ggplot 对象缓存到 output-results/rendered/。
# p：ggplot；fig：图号目录名（如 Figure5）；name：文件名主干；w/h：英寸。
export <- function(p, fig, name, w = 7, h = 5) {
  dir <- file.path(project_root, "manuscript-code", fig)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  figure_ggsave(file.path(dir, paste0(gsub("_", "-", name, fixed = TRUE), ".pdf")), p, width = w,
    height = h, bg = "white")
  cache <- file.path(output_dir, "rendered", fig)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  save_rdata(p, file.path(cache, paste0(name, ".RData")))
}
