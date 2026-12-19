# Figure-Utils：论文图件底层工具（Arial/设备、热图、Venn、PCA、网络、桑基等）。
# 谁调用：manuscript-code 经 bin/Figure-Init.R source。
# 输入：scripts 预计算的统计对象；输出：可交付 PDF 的 ggplot/grid 对象。
# 本文件只定义函数；不重跑统计分析。

# 1. 绘图设备与图形输出 ----------------------------------------------
# 原模块：bin/plot/graphics.R；本次仅合并函数，保持运算逻辑不变。

# A compiled capability flag can be TRUE even when the runtime Cairo library is missing. ------
# 探测运行时是否真能用 Cairo PDF（capabilities 为真仍可能缺库）。结果缓存到 options。
figure_cairo_available <- function() {
  cached <- getOption("figure.integrated.cairo")
  if (!is.null(cached))
    return(isTRUE(cached))
  ok <- FALSE
  if (capabilities("cairo")) {
    probe <- tempfile(fileext = ".pdf")
    before <- grDevices::dev.cur()
    suppressWarnings(tryCatch({
      grDevices::cairo_pdf(probe, width = 1, height = 1)
      after <- grDevices::dev.cur()
      if (after != before && after > 1L) {
        grDevices::dev.off()
        ok <- file.exists(probe) && file.info(probe)$size > 100
      }
    }, error = function(e) NULL))
    if (grDevices::dev.cur() != before && grDevices::dev.cur() > 1L)
      grDevices::dev.off()
    unlink(probe)
  }
  options(figure.integrated.cairo = ok)
  ok
}

# 2. Arial 字体及导出规范 ----------------------------------------------
# 原模块：bin/plot/fonts.R；本次仅合并函数，保持运算逻辑不变。

# Grid/pheatmap can measure text before a final output device is opened. Base R ------
# otherwise opens a PostScript-based PDF, whose font database does not know TTF ------
# Arial. Use a temporary font-aware device for those layout measurements. ------
# 打开临时字体感知设备，供 pheatmap/grid 在正式出图前量文字宽。
figure_layout_device <- function(width = 7, height = 7, ...) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename = tempfile("Arial_layout_", fileext = ".png"), width = width, height = height,
      units = "in", res = 144, ...)
  } else {
    grDevices::cairo_pdf(filename = tempfile("Arial_layout_", fileext = ".pdf"), width = width,
      height = height, family = "Arial", ...)
  }
  graphics::par(family = "Arial")
}

# Locate installed Arial TTF/OTF files without renaming or substituting faces. ------
# 查找系统中可用的 Arial（或等价）字体文件路径。
figure_arial_font_files <- function() {
  roots <- unique(c(path.expand("~/.local/share/fonts"), path.expand("~/fonts"), file.path(getwd(),
    "fonts")))
  files <- unlist(lapply(roots, function(d) {
    if (!dir.exists(d))
      return(character())
    list.files(d, pattern = "(?i)^arial(bd|bi|i)?\\.(ttf|otf)$", full.names = TRUE)
  }), use.names = FALSE)
  unique(normalizePath(files, winslash = "/", mustWork = FALSE))
}

# Refresh/side-load so long-lived R sessions see fonts installed after startup. ------
# 向 systemfonts/额外字体库注册 Arial，保证后续绘图能解析该族名。
figure_ensure_arial_visible <- function() {
  if (exists("reset_font_cache", asNamespace("systemfonts"), inherits = FALSE))
    systemfonts::reset_font_cache()
  if ("Arial" %in% systemfonts::system_fonts()$family)
    return(invisible(TRUE))
  files <- figure_arial_font_files()
  if (length(files) && exists("add_fonts", asNamespace("systemfonts"), inherits = FALSE)) {
    systemfonts::add_fonts(files)
    if (exists("reset_font_cache", asNamespace("systemfonts"), inherits = FALSE))
      systemfonts::reset_font_cache()
  }
  if ("Arial" %in% systemfonts::system_fonts()$family)
    return(invisible(TRUE))
  stop("Arial is not visible to R. Install Arial under ~/.local/share/fonts, run fc-cache -fv, and restart R.")
}

# Shared font policy for this Arial edition; no download or font substitution. ------
# 一键启用 Arial：注册字体并设置相关全局选项。
figure_use_arial <- function() {
  if (!requireNamespace("systemfonts", quietly = TRUE))
    stop("Arial checking requires systemfonts; install the project dependencies first.")
  figure_ensure_arial_visible()
  if (!requireNamespace("ragg", quietly = TRUE))
    stop("The Arial edition requires ragg for PNG/TIFF rendering.")
  if (!isTRUE(getOption("figure.arial.files.registered"))) {
    f <- systemfonts::system_fonts()
    f <- f[f$family == "Arial", , drop = FALSE]
    styles <- tolower(paste(f$style, f$name))
    bold <- grepl("bold", styles)
    italic <- grepl("italic|oblique", styles)
    choose <- function(b, i) {
      hits <- which(bold == b & italic == i)
      if (!length(hits))
        stop("Arial regular, bold, italic and bold-italic files are all required.")
      f$path[hits[1]]
    }
    files <- c(Regular = choose(FALSE, FALSE), Bold = choose(TRUE, FALSE), Italic = choose(FALSE,
      TRUE), BoldItalic = choose(TRUE, TRUE))
    # Verify the renderer resolves each face to an actual installed Arial file. ------
    # Registering over the existing system family is rejected by systemfonts. ------
    if (exists("match_fonts", asNamespace("systemfonts"), inherits = FALSE)) {
      matched <- systemfonts::match_fonts(rep("Arial", 4), italic = c(FALSE, FALSE, TRUE, TRUE),
        weight = c("normal", "bold", "normal", "bold"))$path
    } else {
      matched <- vapply(seq_len(4), function(i) systemfonts::match_font("Arial", bold = c(FALSE,
        TRUE, FALSE, TRUE)[i], italic = c(FALSE, FALSE, TRUE, TRUE)[i])$path, character(1))
    }
    if (!all(normalizePath(matched) %in% normalizePath(f$path)))
      stop("Font resolution substituted a non-Arial file.")
    files <- setNames(matched, names(files))
    options(figure.arial.files.registered = TRUE, figure.arial.files = files)
  }
  audit <- Sys.getenv("FIGURE_FONT_AUDIT_DIR", "")
  if (nzchar(audit)) {
    dir.create(audit, recursive = TRUE, showWarnings = FALSE)
    files <- getOption("figure.arial.files")
    write.csv(data.frame(Face = names(files), File = unname(files), MD5 = unname(tools::md5sum(files))),
      file.path(audit, "Arial_font_files.csv"), row.names = FALSE)
  }
  options(device = figure_layout_device)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    ggplot2::theme_update(text = ggplot2::element_text(family = "Arial"))
    ggplot2::update_geom_defaults("text", list(family = "Arial"))
    ggplot2::update_geom_defaults("label", list(family = "Arial"))
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      ggplot2::update_geom_defaults(ggrepel::GeomTextRepel, list(family = "Arial"))
      ggplot2::update_geom_defaults(ggrepel::GeomLabelRepel, list(family = "Arial"))
    }
  }
  invisible("Arial")
}

# Override fonts in saved ggplots, patchworks and already-built heatmap/table ------
# grobs. A saved theme/layer is not affected by changing theme_set() alone. ------
# 把 ggplot 对象各层文字族强制改为 Arial，避免主题被覆盖。
figure_force_arial <- function(p) {
  if (inherits(p, c("gg", "ggplot", "patchwork"))) {
    p <- p + ggplot2::theme(text = ggplot2::element_text(family = "Arial"))
    for (name in names(p$theme)) if (inherits(p$theme[[name]], "element_text"))
      p$theme[[name]]$family <- "Arial"
    p$mapping$family <- NULL
    for (i in seq_along(p$layers)) {
      layer <- p$layers[[i]]
      if ("family" %in% names(layer$geom$default_aes)) {
        clone_layer <- function(parent) {
          force(parent)
          ggplot2::ggproto(NULL, parent)
        }
        layer <- clone_layer(layer)
        layer$aes_params$family <- "Arial"
        layer$mapping$family <- NULL
        p$layers[[i]] <- layer
      }
    }
    if (inherits(p, "patchwork")) {
      p$patches$plots <- lapply(p$patches$plots, figure_force_arial)
      th <- p$patches$annotation$theme
      if (!is.null(th)) {
        for (name in names(th)) if (inherits(th[[name]], "element_text"))
          th[[name]]$family <- "Arial"
        th$text <- ggplot2::element_text(family = "Arial")
        p$patches$annotation$theme <- th
      }
    }
  }
  p
}

# 将 ggplot 转 grob 时确保 Arial 度量一致，供拼图/热图嵌入。
figure_arial_grob <- function(p) {
  p <- figure_force_arial(p)
  if (inherits(p, "patchwork"))
    p <- patchwork::patchworkGrob(p) else if (inherits(p, c("gg", "ggplot")))
    p <- ggplot2::ggplotGrob(p)
  if (!grid::is.grob(p))
    stop("Expected a ggplot, patchwork or grid grob for Arial export.")
  change <- function(x) {
    if (inherits(x, "gpar")) {
      x$fontfamily <- "Arial"
      return(x)
    }
    if (is.environment(x) || is.function(x) || !is.list(x))
      return(x)
    # Operate on the underlying list, avoiding gtable/unit subsetting methods. ------
    attributes_saved <- attributes(x)
    x <- lapply(unclass(x), change)
    attributes(x) <- attributes_saved
    if (grid::is.grob(x)) {
      if (is.null(x$gp))
        x$gp <- grid::gpar(fontfamily = "Arial") else x$gp$fontfamily <- "Arial"
    }
    x
  }
  change(p)
}

# 打开嵌入 Arial 的 PDF 设备（优先 Cairo/合适后端）。
figure_pdf_device <- function(filename, width = 7, height = 7, family = "Arial", ...) {
  # Quartz permits a real embedded-font check on the Mac development machine; ------
  # Linux uses Cairo and never falls back to the PostScript font database. ------
  if (Sys.info()[["sysname"]] == "Darwin" && !figure_cairo_available()) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Arial")
  } else {
    grDevices::cairo_pdf(filename = filename, width = width, height = height, family = "Arial",
      symbolfamily = grDevices::cairoSymbolFont("Arial", usePUA = FALSE), ...)
  }
}

# 打开 SVG 设备，便于矢量编辑。
figure_svg_device <- function(filename, width = 7, height = 7, ...) {
  svglite::svglite(filename = filename, width = width, height = height, system_fonts = list(sans = "Arial",
    serif = "Arial", mono = "Arial", symbol = "Arial", Arial = "Arial"), ...)
}

# 统一 ggsave 封装：按扩展名选设备并强制 Arial。
figure_ggsave <- function(filename, plot = ggplot2::last_plot(), device = NULL, ...) {
  figure_use_arial()
  grob <- figure_arial_grob(plot)
  ext <- tolower(tools::file_ext(filename))
  device <- switch(ext, pdf = figure_pdf_device, png = ragg::agg_png, tiff = ragg::agg_tiff, tif = ragg::agg_tiff,
    svg = figure_svg_device, device)
  ggplot2::ggsave(filename = filename, plot = grob, device = device, ...)
  invisible(filename)
}

# pheatmap explicitly opens pdf(NULL) even with silent=TRUE. Replace that ------
# layout-only device locally, retaining the installed function and clustering. ------
# 在字体安全设备上下文中调用 pheatmap，避免测量阶段丢 Arial。
figure_pheatmap <- function(...) {
  figure_use_arial()
  fn <- pheatmap::pheatmap
  env <- new.env(parent = environment(fn))
  env$pdf <- function(file = NULL, ...) {
    if (is.null(file))
      figure_layout_device(...) else grDevices::cairo_pdf(filename = file, family = "Arial", ...)
  }
  environment(fn) <- env
  args <- list(...)
  args$fontfamily <- "Arial"
  do.call(fn, args)
}

# Native CCP opens its own PDF/PNG devices. A private function copy replaces ------
# only those device lookups; its algorithm, seed and arguments are unchanged. ------
# 绘制一致性聚类相关热图/诊断图的封装入口。
figure_consensus_cluster <- function(...) {
  figure_use_arial()
  fn <- ConsensusClusterPlus::ConsensusClusterPlus
  env <- new.env(parent = environment(fn))
  env$pdf <- function(file, onefile = TRUE, ...) {
    figure_pdf_device(filename = file, onefile = onefile, family = "Arial", ...)
    graphics::par(family = "Arial")
  }
  env$png <- function(filename, ...) {
    grDevices::png(filename = filename, type = "cairo", ...)
    graphics::par(family = "Arial")
  }
  environment(fn) <- env
  fn(...)
}

# Only the exact original-to-Arial edit is accepted. All non-code protocol ------
# fields, including patient input hashes and scientific settings, must match. ------
# 比较前后字体协议是否兼容，决定能否复用旧版图件缓存。
figure_font_protocol_compatible <- function(previous, current) {
  if (identical(previous, current))
    return(TRUE)
  file <- file.path(.figure_code_root, "docs/Arial_scan_code_compat.csv")
  if (!file.exists(file))
    return(FALSE)
  m <- read.csv(file, stringsAsFactors = FALSE)
  if (!all(c("File", "Original_MD5", "Arial_MD5") %in% names(m)) || nrow(m) != 5L)
    return(FALSE)
  known <- setdiff(names(m), c("File", "Arial_MD5"))
  if (!any(vapply(known, function(name) identical(previous$code, m[[name]]), logical(1))) || !identical(current$code,
    m$Arial_MD5))
    return(FALSE)
  previous$code <- current$code
  identical(previous, current)
}

# 3. Venn 图 ----------------------------------------------
# 原模块：bin/plot/five-venn.R；本次仅合并函数，保持运算逻辑不变。

# 五集合 Venn/交集示意：输入命名列表 sets，返回可导出图形对象。
five_venn_plot <- function(sets) {
  setting_algorithms <- c("MNC", "Degree", "EPC", "DMNC", "MCC")
  sets <- sets[setting_algorithms]
  setting_top_n <- 15L
  allgenes <- sort(unique(unlist(sets, use.names = FALSE)))
  member <- data.frame(Gene = allgenes)
  for (a in setting_algorithms) member[[a]] <- allgenes %in% sets[[a]]
  mask <- as.numeric(as.matrix(member[, setting_algorithms]) %*% 2^(0:4))
  regions <- data.frame(Mask = 1:31, Count = tabulate(mask, nbins = 31))
  regions$Algorithms <- vapply(1:31, function(m) paste(setting_algorithms[as.logical(intToBits(m)[1:5])],
    collapse = " & "), character(1))
  regions$Genes <- vapply(1:31, function(m) paste(allgenes[mask == m], collapse = ";"), character(1))
  stopifnot(sum(regions$Count) == length(allgenes), regions$Count[31] == length(Reduce(intersect,
    sets)))
  for (i in 1:5) stopifnot(sum(regions$Count[bitwAnd(regions$Mask, 2^(i - 1)) > 0]) == setting_top_n)
  # Fixed five-ellipse geometry. Every one of the 31 distinct regions is present. ------
  # Geometry follows the standard quintuple-ellipse design used by VennDiagram; ------
  # exact memberships/counts and label positions are computed independently here. ------
  r <- 0.13
  d <- pi/180
  positions <- rbind(c(0.5 + r * sin(-20 * d), 0.5 + r * cos(-20 * d), 0), c(0.5 - r * cos(-2 *
    d), 0.5 + r * sin(-2 * d), -110), c(0.5 - r * sin(16 * d), 0.5 - r * cos(16 * d), 145), c(0.5 +
    r * sin(56 * d), 0.5 - r * cos(56 * d), 35), c(0.5 + r * cos(-38 * d), 0.5 - r * sin(-38 *
    d), -72.5))
  t <- seq(0, 2 * pi, length.out = 500)
  ellipses <- do.call(rbind, lapply(1:5, function(i) {
    angle <- positions[i, 3] * d
    u <- 0.24 * cos(t)
    v <- 0.46 * sin(t)
    data.frame(Algorithm = setting_algorithms[i], X = positions[i, 1] + u * cos(angle) - v *
      sin(angle), Y = positions[i, 2] + u * sin(angle) + v * cos(angle))
  }))
  # Find interior label anchors using the point with largest minimum normalized ------
  # clearance from the five boundaries. Check labels against the exact region mask. ------
  z <- expand.grid(X = seq(-0.1, 1.1, length.out = 750), Y = seq(-0.1, 1.1, length.out = 750))
  z$Mask <- 0
  z$Clearance <- Inf
  for (i in 1:5) {
    angle <- positions[i, 3] * d
    dx <- z$X - positions[i, 1]
    dy <- z$Y - positions[i, 2]
    u <- dx * cos(angle) + dy * sin(angle)
    v <- -dx * sin(angle) + dy * cos(angle)
    q <- sqrt((u/0.24)^2 + (v/0.46)^2)
    z$Mask <- z$Mask + (q < 1) * 2^(i - 1)
    z$Clearance <- pmin(z$Clearance, abs(q - 1))
  }
  stopifnot(all(1:31 %in% unique(z$Mask)))
  anchors <- do.call(rbind, lapply(1:31, function(m) {
    q <- z[z$Mask == m, ]
    q[which.max(q$Clearance), c("X", "Y", "Mask")]
  }))
  stopifnot(identical(as.integer(anchors$Mask), 1:31))
  regions$X <- anchors$X
  regions$Y <- anchors$Y
  cats <- data.frame(Algorithm = setting_algorithms, X = c(0.45, -0.06, 0.2, 0.91, 1.04), Y = c(1.14,
    0.78, -0.075, -0.025, 0.91))
  colours <- setNames(c("#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F"), setting_algorithms)
  p <- ggplot2::ggplot() + ggplot2::geom_polygon(data = ellipses, ggplot2::aes(X, Y, group = Algorithm,
    fill = Algorithm), alpha = 0.3, colour = NA) + ggplot2::geom_path(data = ellipses, ggplot2::aes(X,
    Y, group = Algorithm, colour = Algorithm), linewidth = 1) + ggplot2::geom_text(data = regions,
    ggplot2::aes(X, Y, label = Count), family = "Arial", size = 4.3, colour = "black") + ggplot2::geom_text(data = cats,
    ggplot2::aes(X, Y, label = Algorithm), family = "Arial", size = 5.7, colour = "black") +
    ggplot2::scale_fill_manual(values = colours) + ggplot2::scale_colour_manual(values = colours) +
    ggplot2::coord_equal(xlim = c(-0.16, 1.16), ylim = c(-0.14, 1.2), expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = "Arial") + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(8,
    8, 8, 8))
  p
}

# 4. 免疫相关图件 ----------------------------------------------
# 原模块：bin/plot/immune-EG.R；本次仅合并函数，保持运算逻辑不变。

# 组装 Figure 中免疫细胞相关面板所需的统计长表/图层数据。
run_cells <- function() {
  d <- load_checkpoint("Figure6_EFG")
  m <- d$meta
  a <- d$scores
  # One left (Low) and one right (High) density per cell. Equal maximum width within each cell. ------
  polys <- meds <- list()
  n <- 0L
  cells <- rownames(a)
  for (i in seq_along(cells)) {
    v <- a[i, ]
    dens <- lapply(levels(m$Risk), function(g) {
      u <- v[m$Risk == g]
      if (sd(u) == 0)
        return(NULL)
      den <- density(u, n = 128, from = min(u), to = max(u))
      data.frame(y = den$x, den = den$y)
    })
    dd <- unlist(lapply(dens, function(v) if (!is.null(v))
      v$den))
    mx <- if (length(dd))
      max(dd) else 1
    for (j in 1:2) {
      g <- levels(m$Risk)[j]
      side <- if (j == 1)
        -1 else 1
      u <- v[m$Risk == g]
      if (!is.null(dens[[j]])) {
        n <- n + 1L
        den <- dens[[j]]
        polys[[n]] <- data.frame(x = c(i, i + side * 0.42 * den$den/mx, i), y = c(den$y[1],
          den$y, tail(den$y, 1)), Risk = g, ID = n)
      }
      meds[[length(meds) + 1L]] <- data.frame(Cell = cells[i], x = i + side * 0.12, Risk = g,
        Median = median(u), Q1 = unname(quantile(u, 0.25)), Q3 = unname(quantile(u, 0.75)))
    }
  }
  med <- do.call(rbind, meds)
  poly <- if (length(polys))
    do.call(rbind, polys) else data.frame(x = numeric(), y = numeric(), Risk = character(), ID = integer())
  tests <- d$tests
  tests$x <- match(tests$Cell, cells)
  ran <- range(a)
  pad <- max(diff(ran), 0.01)
  tests$y <- ran[2] + pad * 0.12
  pb <- ggplot2::ggplot() + ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, fill = Risk,
    group = ID), color = "grey35", linewidth = 0.22, alpha = 0.6) + ggplot2::geom_segment(data = med,
    ggplot2::aes(x = x, xend = x, y = Q1, yend = Q3), color = "black", linewidth = 0.7) + ggplot2::geom_point(data = med,
    ggplot2::aes(x, Median), color = "black", size = 1) + ggplot2::geom_text(data = tests, ggplot2::aes(x,
    y, label = Label), family = "Arial", size = 3.2) + ggplot2::scale_fill_manual(values = c(Low = subtype_colours[1],
    High = subtype_colours[2]), breaks = c("Low", "High"), drop = FALSE) + ggplot2::scale_x_continuous(breaks = seq_along(cells),
    labels = cells, limits = c(0.4, length(cells) + 0.6), expand = c(0, 0)) + ggplot2::labs(x = NULL,
    y = "Immune-cell ssGSEA score", title = "AD: High versus Low riskScore", fill = "Risk group",
    caption = "Low: left half; High: right half. Dots: medians; lines: interquartile ranges. Stars: BH FDR across 28 tests.") +
    ggplot2::theme_bw(base_family = "Arial", base_size = 11) + ggplot2::theme(panel.grid = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 9), legend.position = "top",
    plot.caption = ggplot2::element_text(size = 8))
  pb <- pb + ggplot2::labs(title = NULL, caption = NULL)
  export(pb, "Figure6", "PanelE_immune28", 19, 7.5)
  invisible(NULL)
  long <- do.call(rbind, lapply(cells, function(cell) data.frame(Sample = m$Sample, Cell = cell,
    Risk = m$Risk, Score = as.numeric(a[cell, ]))))
  invisible(NULL)
  cr <- d$cors
  cr <- cr[order(cr$Correlation, na.last = TRUE), ]
  cr$Cell <- factor(cr$Cell, levels = cr$Cell)
  cr$FDR_group <- factor(ifelse(is.na(cr$FDR), "Not estimable", ifelse(cr$FDR < 0.001, "<0.001",
    ifelse(cr$FDR < 0.01, "0.001–<0.01", ifelse(cr$FDR < 0.05, "0.01–<0.05", ">=0.05")))),
    levels = c("<0.001", "0.001–<0.01", "0.01–<0.05", ">=0.05", "Not estimable"))
  cr$Magnitude <- factor(ifelse(abs(cr$Correlation) < 0.3, "<0.3", ifelse(abs(cr$Correlation) <=
    0.5, "0.3–0.5", ">0.5")), levels = c("<0.3", "0.3–0.5", ">0.5"))
  pe <- ggplot2::ggplot(cr, ggplot2::aes(x = Correlation, y = Cell, color = FDR_group)) + ggplot2::geom_vline(xintercept = 0,
    color = "grey60", linewidth = 0.4) + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = Correlation,
    yend = Cell), linewidth = 0.7, na.rm = TRUE) + ggplot2::geom_point(ggplot2::aes(size = Magnitude),
    na.rm = TRUE) + ggplot2::scale_color_manual(values = c(`<0.001` = subtype_colours[2], `0.001–<0.01` = subtype_colours[1],
    `0.01–<0.05` = subtype_colours[3], `>=0.05` = subtype_colours[8], `Not estimable` = "grey90"),
    drop = FALSE) + ggplot2::scale_size_manual(values = c(`<0.3` = 1.8, `0.3–0.5` = 3, `>0.5` = 4.5),
    drop = FALSE) + ggplot2::scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.25)) +
    ggplot2::labs(x = paste0(tools::toTitleCase(setting_correlation_method), " correlation with riskScore"),
      y = NULL, color = "BH FDR (28 tests)", size = "Absolute correlation", title = "AD: riskScore–immune associations") +
    ggplot2::theme_bw(base_family = "Arial", base_size = 11) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(size = 9))
  pe <- pe + ggplot2::scale_y_discrete(labels = identity) + ggplot2::labs(title = NULL)
  export(pe, "Figure6", "PanelG_correlations", 10, 9)
  invisible(NULL)
  invisible(NULL)
}

# 5. 列线图 ----------------------------------------------
# 原模块：bin/plot/nomogram.R；本次仅合并函数，保持运算逻辑不变。

# 由冻结逻辑模型对象绘制列线图（nomogram）。
nomogram_plot <- function(o) {
  fit <- o$models$Logistic
  x <- o$train_x
  b <- coef(fit$fit)[-1]
  names(b) <- gsub("`", "", names(b), fixed = TRUE)
  z <- scale_apply(x, fit$scale)
  ranges <- t(apply(z, 2, range))
  contrib <- t(vapply(names(b), function(g) sort(b[g] * ranges[g, ]), numeric(2)))
  unit <- 100/max(contrib[, 2] - contrib[, 1])
  totalmax <- sum(contrib[, 2] - contrib[, 1]) * unit
  base <- coef(fit$fit)[1] + sum(contrib[, 1])
  sample_count <- length(b)
  lines <- ticks <- labs <- list()
  addaxis <- function(y, values, positions, label) {
    lines[[length(lines) + 1]] <<- data.frame(y = y, x = min(positions), end = max(positions))
    ticks[[length(ticks) + 1]] <<- data.frame(y = y, x = positions, Label = as.character(values))
    labs[[length(labs) + 1]] <<- data.frame(y = y, Label = label)
  }
  addaxis(sample_count + 3, seq(0, 100, 20), seq(0, 100, 20), "Points")
  for (j in seq_along(b)) {
    g <- names(b)[j]
    vals <- pretty(ranges[g, ], n = 5)
    vals <- vals[vals >= ranges[g, 1] & vals <= ranges[g, 2]]
    pos <- (b[g] * vals - contrib[g, 1]) * unit
    addaxis(sample_count + 3 - j, round(vals, 2), pos, g)
  }
  addaxis(1, round(pretty(c(0, totalmax), n = 6), 1), pretty(c(0, totalmax), n = 6), "Total points")
  probs <- c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)
  pos <- (qlogis(probs) - base) * unit
  ok <- pos >= 0 & pos <= totalmax
  if (sum(ok) < 2) {
    probs <- seq(plogis(base), plogis(base + totalmax/unit), length.out = 4)
    pos <- (qlogis(probs) - base) * unit
    ok <- rep(TRUE, length(probs))
  }
  addaxis(0, round(probs[ok], 3), pos[ok], "AD probability")
  ggplot() + geom_segment(data = bind_rows_fill(lines), aes(x, y, xend = end, yend = y), linewidth = 0.4) +
    geom_segment(data = bind_rows_fill(ticks), aes(x, y, xend = x, yend = y - 0.12), linewidth = 0.3) +
    geom_text(data = bind_rows_fill(ticks), aes(x, y - 0.35, label = Label), size = 2.5) + geom_text(data = bind_rows_fill(labs),
    aes(x = -10, y, label = Label), hjust = 1, size = 3) + coord_cartesian(xlim = c(-55, max(totalmax,
    100)), clip = "off") + theme_void(base_family = setting_font) + labs(title = "Frozen training logistic nomogram",
    subtitle = "Gene axes use training-standardized expression; sample-based AD probability") +
    theme(plot.margin = margin(10, 20, 15, 25))
}

# 6. PCA 与置信椭圆 ----------------------------------------------
# 原模块：bin/plot/pca.R；本次仅合并函数，保持运算逻辑不变。

# PCA 散点 + 分组置信椭圆（默认 68%）。
pca_ellipse_plot <- function(d, v, level = 0.68) {
  for (g in unique(d$Subtype)) {
    sub <- d[d$Subtype == g, c("PC1", "PC2")]
    if (nrow(sub) < 4 || qr(cov(sub))$rank < 2)
      stop("Insufficient/rank-deficient PCA group.")
  }
  ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, color = Subtype, fill = Subtype)) + ggplot2::stat_ellipse(geom = "polygon",
    type = "norm", level = level, alpha = 0.16, linewidth = 0.7) + ggplot2::geom_point(size = 2.2,
    alpha = 0.85) + ggplot2::scale_color_manual(values = subtype_colours) + ggplot2::scale_fill_manual(values = subtype_colours) +
    ggplot2::labs(x = sprintf("PC1 (%.1f%%)", v[1]), y = sprintf("PC2 (%.1f%%)", v[2]), caption = sprintf("%.0f%% normal data ellipses",
      100 * level)) + ggplot2::coord_cartesian() + ggplot2::theme_bw(base_size = 12, base_family = "Arial") +
    ggplot2::theme(aspect.ratio = 1, panel.grid = ggplot2::element_blank(), legend.position = "right",
      axis.text = ggplot2::element_text(color = "black"))
}

# 7. PPI 网络布局 ----------------------------------------------
# 原模块：bin/plot/ppi-layout.R；本次仅合并函数，保持运算逻辑不变。

# 按参考布局绘制 PPI 网络图。
ppi_layout_plot <- function(graph, ref) {
  setting_layout_seed <- 20261116L
  setting_inner_fraction <- 0.35
  setting_node_min_mm <- 7
  setting_node_max_mm <- 19
  setting_label_size <- 3.3
  setting_degree_colours <- c("#FFF2A6", "#F2B35B", "#B80028")
  ed <- igraph::as_data_frame(graph, what = "edges")
  names(ed)[1:2] <- c("Source", "Target")
  g <- igraph::graph_from_data_frame(ed, directed = FALSE, vertices = data.frame(name = ref))
  deg <- igraph::degree(g)
  active <- names(deg)[deg > 0]
  isolates <- names(deg)[deg == 0]
  # Use a force-directed graph as an angular guide, then separate inner and outer ------
  # bands to resemble the supplied reference. Freeze coordinates for reproducibility. ------
  set.seed(setting_layout_seed)
  ga <- igraph::induced_subgraph(g, active)
  xy <- igraph::layout_with_fr(ga, weights = NA, niter = 3000)
  rownames(xy) <- igraph::V(ga)$name
  xy <- sweep(xy, 2, colMeans(xy), "-")
  ranked <- names(sort(deg[active], decreasing = TRUE))
  inner <- head(ranked, max(1L, ceiling(length(active) * setting_inner_fraction)))
  outer <- setdiff(active, inner)
  coords <- matrix(NA_real_, nrow = 46, ncol = 2, dimnames = list(ref, c("x", "y")))
  if (length(inner) == 1)
    coords[inner, ] <- c(0, 0) else {
    z <- xy[inner, , drop = FALSE]
    z <- sweep(z, 2, colMeans(z), "-")
    rad <- max(sqrt(rowSums(z^2)))
    if (rad <= 0)
      stop("Degenerate layout.")
    coords[inner, ] <- z/rad * 0.58
  }
  # Isolated inputs appear as a separate short arc below the connected network. ------
  if (length(outer)) {
    oo <- outer[order(atan2(xy[outer, 2], xy[outer, 1]))]
    theta <- seq(-pi, pi, length.out = length(oo) + 1L)[-1]
    coords[oo, ] <- cbind(cos(theta), sin(theta))
  }
  if (length(isolates)) {
    theta <- seq(1.12 * pi, 1.88 * pi, length.out = length(isolates))
    coords[isolates, ] <- 1.3 * cbind(cos(theta), sin(theta))
  }
  nodes <- data.frame(Gene = ref, Degree = as.numeric(deg[ref]), X = coords[, 1], Y = coords[,
    2], Display_band = ifelse(ref %in% isolates, "Isolated / absent from supplied connected graph",
    ifelse(ref %in% inner, "Inner", "Outer")))
  edgeplot <- data.frame(ed, X = coords[ed$Source, 1], Y = coords[ed$Source, 2], Xend = coords[ed$Target,
    1], Yend = coords[ed$Target, 2])
  # 先筛选连通节点，再分别创建圆点层和文字层，避免复制图层时覆盖类型 ------
  connected_nodes <- nodes[nodes$Degree > 0, , drop = FALSE]
  maximum <- max(nodes$Degree)
  p <- ggplot2::ggplot() + ggplot2::geom_segment(data = edgeplot, ggplot2::aes(x = X, y = Y, xend = Xend,
    yend = Yend), colour = "#777777", linewidth = 0.38, alpha = 0.7) + ggplot2::geom_point(data = connected_nodes,
    ggplot2::aes(X, Y, size = Degree, fill = Degree), shape = 21, colour = "#E5DEC6", stroke = 0.25) +
    ggplot2::geom_text(data = connected_nodes, ggplot2::aes(X, Y, label = Gene), family = "Arial", size = setting_label_size,
      colour = "black") + ggplot2::scale_size_continuous(range = c(setting_node_min_mm, setting_node_max_mm),
    limits = c(0, maximum), name = "Degree") + ggplot2::scale_fill_gradientn(colours = setting_degree_colours,
    limits = c(0, maximum), name = "Degree") + ggplot2::coord_equal(clip = "off") + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.12)) + ggplot2::theme_void(base_family = "Arial") +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(15, 15, 15, 15))
  p
}

# 8. Sankey 图 ----------------------------------------------
# 原模块：bin/plot/sankey.R；本次仅合并函数，保持运算逻辑不变。

# Draw proportional alluvial ribbons without extra plotting dependencies. ------
# Each segment uses joint counts, conserving each node's inflow/outflow. ------
# 绘制分组/亚型流向桑基图。
sankey_plot <- function(m) {
  levs <- list(c("Low", "High"), c("<=80", ">80", "Unknown"), c("Female", "Male", "Unknown"))
  cols <- list(c(Low = subtype_colours[1], High = subtype_colours[2]), c(`<=80` = subtype_colours[3],
    `>80` = subtype_colours[6], Unknown = subtype_colours[8]), c(Female = subtype_colours[5],
    Male = subtype_colours[4], Unknown = subtype_colours[8]))
  vals <- list(as.character(m$Risk), as.character(m$AgeGroup), as.character(m$Sex))
  n <- nrow(m)
  gap <- n * 0.035
  nodes <- list()
  for (j in 1:3) {
    tab <- table(factor(vals[[j]], levels = levs[[j]]))
    tab <- tab[tab > 0]
    top <- n + gap * (length(tab) - 1)
    z <- data.frame(Axis = j, Level = names(tab), N = as.numeric(tab))
    z$ymax <- top - c(0, head(cumsum(z$N + gap), -1))
    z$ymin <- z$ymax - z$N
    z$Color <- unname(cols[[j]][z$Level])
    nodes[[j]] <- z
  }
  flows <- list()
  audit <- list()
  k <- 0L
  for (j in 1:2) {
    tab <- as.data.frame(table(factor(vals[[j]], levels = nodes[[j]]$Level), factor(vals[[j +
      1]], levels = nodes[[j + 1]]$Level)))
    names(tab) <- c("From", "To", "N")
    tab <- tab[tab$N > 0, , drop = FALSE]
    tab <- tab[order(match(tab$From, nodes[[j]]$Level), match(tab$To, nodes[[j + 1]]$Level)),
      ]
    left <- setNames(nodes[[j]]$ymax, nodes[[j]]$Level)
    right <- setNames(nodes[[j + 1]]$ymax, nodes[[j + 1]]$Level)
    for (i in seq_len(nrow(tab))) {
      a <- as.character(tab$From[i])
      b <- as.character(tab$To[i])
      w <- tab$N[i]
      k <- k + 1L
      t <- seq(0, 1, length.out = 80)
      s <- t * t * (3 - 2 * t)
      upper <- (1 - s) * left[a] + s * right[b]
      lower <- upper - w
      flows[[k]] <- data.frame(x = c(j + 0.09 + t * 0.82, rev(j + 0.09 + t * 0.82)), y = c(upper,
        rev(lower)), ID = k, Color = unname(cols[[j]][a]))
      left[a] <- left[a] - w
      right[b] <- right[b] - w
    }
    audit[[j]] <- data.frame(Segment = j, tab)
  }
  nd <- do.call(rbind, nodes)
  fl <- do.call(rbind, flows)
  p <- ggplot2::ggplot() + ggplot2::geom_polygon(data = fl, ggplot2::aes(x, y, group = ID, fill = Color),
    alpha = 0.38, color = NA) + ggplot2::geom_rect(data = nd, ggplot2::aes(xmin = Axis - 0.09,
    xmax = Axis + 0.09, ymin = ymin, ymax = ymax, fill = Color), color = "grey25", linewidth = 0.5) +
    ggplot2::geom_text(data = nd, ggplot2::aes(x = Axis, y = (ymin + ymax)/2, label = paste0(Level,
      "\nn=", .data[["N"]])), family = "Arial", size = 3.7) + ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(breaks = 1:3, labels = c("riskScore group", "Age (years)", "Gender"),
      limits = c(0.8, 3.2)) + ggplot2::labs(title = "GSE132903 AD: riskScore, age and gender") +
    ggplot2::theme_void(base_family = "Arial") + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 12,
    margin = ggplot2::margin(t = 12)), plot.title = ggplot2::element_text(hjust = 0.5, size = 14),
    plot.margin = ggplot2::margin(12, 12, 16, 12))
  list(plot = p, nodes = nd, flows = do.call(rbind, audit))
}

