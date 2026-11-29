# Plot functions used by report.qmd ------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

save_fig <- function(p, name, width = 8, height = 5, dir = FIG_DIR) {
  if (!is.null(dir)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    for (ext in c("png", "pdf")) {
      ggsave(file.path(dir, paste0(name, ".", ext)), p, width = width, height = height,
             dpi = 300, bg = "white")
    }
  }
  p
}

# ---- QC ----------------------------------------------------------------------------------
plot_qc_bars <- function(qc, ss, fill_by = "group") {
  metrics <- c(library_size = "Library size (counts)", detected_genes = "Detected genes (>0)",
               pct_top100_genes = "% counts in top 100 genes")
  extra <- intersect(c("pct_assigned", "pct_chloroplast", "pct_mitochondrion"), names(qc))
  extra <- extra[vapply(extra, function(e) any(!is.na(qc[[e]])), logical(1))]
  metrics <- c(metrics, setNames(c(pct_assigned = "% reads assigned", pct_chloroplast = "% chloroplast",
                                   pct_mitochondrion = "% mitochondrion")[extra], extra))
  long <- do.call(rbind, lapply(names(metrics), function(m)
    data.frame(sample = qc$sample, metric = metrics[[m]], value = qc[[m]])))
  long$metric <- factor(long$metric, levels = unname(metrics))
  long$sample <- factor(long$sample, levels = rev(ss$sample))
  long[[fill_by]] <- ss[[fill_by]][match(long$sample, ss$sample)]
  ggplot(long, aes(value, sample, fill = .data[[fill_by]])) +
    geom_col(width = 0.72) +
    facet_wrap(~metric, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = level_colors(ss[[fill_by]]), name = fill_by) +
    scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale()),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = NULL) +
    theme_lab() + theme(panel.grid.major.y = element_blank(), legend.position = "bottom")
}

plot_count_density <- function(cts, ss, color_by = "group") {
  cpm <- log2(t(t(cts) / pmax(colSums(cts), 1) * 1e6) + 1)
  long <- data.frame(sample = rep(colnames(cpm), each = nrow(cpm)), value = as.vector(cpm))
  long[[color_by]] <- ss[[color_by]][match(long$sample, ss$sample)]
  ggplot(long, aes(value, group = sample, colour = .data[[color_by]])) +
    geom_density(linewidth = 0.5, alpha = 0.9) +
    scale_colour_manual(values = level_colors(ss[[color_by]]), name = color_by) +
    labs(x = "log2(CPM + 1)", y = "Density", title = "Count distribution per sample") +
    theme_lab()
}

plot_pca <- function(vst_mat, ss, color_by = "treatment", shape_by = "strain", ntop = 500, pcs = c(1, 2)) {
  rv <- matrixStats::rowVars(vst_mat)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  pca <- prcomp(t(vst_mat[sel, ]))
  ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  pcs <- pcs[pcs <= ncol(pca$x)]
  d <- data.frame(pca$x[, pcs, drop = FALSE], sample = colnames(vst_mat))
  d <- cbind(d, ss[match(d$sample, ss$sample), setdiff(names(ss), "sample"), drop = FALSE])
  xa <- paste0("PC", pcs[1]); ya <- paste0("PC", pcs[2])
  ggplot(d, aes(.data[[xa]], .data[[ya]], colour = .data[[color_by]], shape = .data[[shape_by]])) +
    geom_point(size = 3.4, stroke = 0.6) +
    geom_text_repel(aes(label = sample), size = 2.7, colour = "#555555", max.overlaps = 15,
                    min.segment.length = 0.3, seed = 1) +
    scale_colour_manual(values = level_colors(ss[[color_by]])) +
    labs(x = sprintf("%s (%.1f%%)", xa, ve[pcs[1]]), y = sprintf("%s (%.1f%%)", ya, ve[pcs[2]])) +
    theme_lab()
}

pca_variance <- function(vst_mat, ntop = 500) {
  rv <- matrixStats::rowVars(vst_mat)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  pca <- prcomp(t(vst_mat[sel, ]))
  ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  d <- data.frame(PC = factor(paste0("PC", seq_along(ve)), levels = paste0("PC", seq_along(ve))), var = ve)
  ggplot(head(d, 10), aes(PC, var)) +
    geom_col(fill = PAL_CAT[1], width = 0.7) +
    labs(x = NULL, y = "% variance explained", title = "Variance per principal component") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_lab() + theme(panel.grid.major.x = element_blank())
}

sample_annotation <- function(ss, vars) {
  a <- ss[, vars, drop = FALSE]
  rownames(a) <- ss$sample
  cols <- lapply(vars, function(v) level_colors(a[[v]]))
  names(cols) <- vars
  list(df = a, colors = cols)
}

# Build the heatmap once (silent), write png + pdf, and embed the png in the report.
# (Drawing grid heatmaps directly inside knitr child documents / tabsets is unreliable.)
draw_heatmap <- function(mat, name, ann, ..., width = 8, height = 6) {
  ph <- pheatmap::pheatmap(mat, annotation_col = ann$df, annotation_colors = ann$colors, border_color = NA,
                           fontsize = 9, silent = TRUE, ...)
  dir <- FIG_DIR %||% tempdir()
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  png_file <- file.path(dir, paste0(name, ".png"))
  grDevices::png(png_file, width = width, height = height, units = "in", res = 200)
  grid::grid.draw(ph$gtable); grDevices::dev.off()
  grDevices::pdf(file.path(dir, paste0(name, ".pdf")), width = width, height = height)
  grid::grid.draw(ph$gtable); grDevices::dev.off()
  knitr::include_graphics(png_file)
}

zscore_rows <- function(m) {
  z <- t(scale(t(m)))
  z[is.na(z)] <- 0
  pmin(pmax(z, -3), 3)
}

# ---- DE ----------------------------------------------------------------------------------
dir_colors <- c(up = COL_UP, down = COL_DOWN, ns = COL_NS)

plot_volcano <- function(tab, fdr, lfc, n_label = 15, highlight = character(0), title = NULL) {
  d <- tab[!is.na(tab$padj), ]
  d$mlog10 <- -log10(pmax(d$padj, 1e-300))
  d$direction <- factor(d$direction, levels = c("up", "down", "ns"))
  sig <- d[d$direction != "ns", ]
  hl <- d[d$gene_id %in% highlight, ]
  lab <- head(sig[order(sig$padj), ], n_label)
  lab <- lab[!lab$gene_id %in% hl$gene_id, ]  # highlighted genes get their own boxed label
  n_up <- sum(d$direction == "up"); n_dn <- sum(d$direction == "down")
  ggplot(d, aes(log2FoldChange, mlog10)) +
    geom_point(data = d[d$direction == "ns", ], colour = COL_NS, size = 1, alpha = 0.6) +
    geom_point(data = sig, aes(colour = direction), size = 1.6, alpha = 0.85) +
    geom_vline(xintercept = c(-lfc, lfc), linetype = "dashed", colour = "#9c9c9c", linewidth = 0.3) +
    geom_hline(yintercept = -log10(fdr), linetype = "dashed", colour = "#9c9c9c", linewidth = 0.3) +
    geom_text_repel(data = lab, aes(label = gene_label), size = 2.8, colour = "#333333",
                    max.overlaps = 30, min.segment.length = 0.2, seed = 1) +
    { if (nrow(hl)) geom_point(data = hl, shape = 21, size = 3.2, stroke = 0.9, colour = "#191919", fill = NA) } +
    { if (nrow(hl)) geom_label_repel(data = hl, aes(label = gene_label), size = 2.8, fontface = "bold",
                                     label.size = 0.2, fill = "white", seed = 2, min.segment.length = 0) } +
    scale_colour_manual(values = dir_colors, labels = c(up = paste0("up (", n_up, ")"),
                                                        down = paste0("down (", n_dn, ")")), name = NULL) +
    labs(x = "log2 fold change (shrunk)", y = expression(-log[10]~adjusted~p), title = title,
         subtitle = sprintf("FDR < %g and |log2FC| >= %g; circled = genes of interest", fdr, lfc)) +
    theme_lab()
}

plot_ma <- function(tab, title = NULL) {
  d <- tab[!is.na(tab$padj), ]
  d$direction <- factor(d$direction, levels = c("up", "down", "ns"))
  ggplot(d, aes(log10(baseMean + 1), log2FoldChange, colour = direction)) +
    geom_point(data = d[d$direction == "ns", ], size = 0.9, alpha = 0.6) +
    geom_point(data = d[d$direction != "ns", ], size = 1.4, alpha = 0.85) +
    geom_hline(yintercept = 0, colour = "#666666", linewidth = 0.3) +
    scale_colour_manual(values = dir_colors, name = NULL) +
    labs(x = "log10 mean normalised count", y = "log2 fold change (shrunk)", title = title) +
    theme_lab()
}

plot_de_counts <- function(summ) {
  d <- rbind(data.frame(contrast = summ$contrast, direction = "up", n = summ$up),
             data.frame(contrast = summ$contrast, direction = "down", n = -summ$down))
  d$contrast <- factor(d$contrast, levels = rev(summ$contrast))
  ggplot(d, aes(n, contrast, fill = direction)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = abs(n), hjust = ifelse(n > 0, -0.25, 1.25)), size = 3.2, colour = "#333333") +
    geom_vline(xintercept = 0, colour = "#666666", linewidth = 0.3) +
    scale_fill_manual(values = c(up = COL_UP, down = COL_DOWN), name = NULL) +
    scale_x_continuous(labels = abs, expand = expansion(mult = 0.15)) +
    labs(x = "Number of DE genes (down | up)", y = NULL) +
    theme_lab() + theme(panel.grid.major.y = element_blank())
}

# ---- genes of interest ---------------------------------------------------------------------
plot_goi_expression <- function(long, ss, x = "group", color_by = "treatment") {
  ggplot(long, aes(.data[[x]], log2_norm)) +
    geom_boxplot(outlier.shape = NA, width = 0.55, colour = "#9c9c9c", fill = NA, linewidth = 0.4) +
    geom_point(aes(colour = .data[[color_by]]), size = 2.6,
               position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    facet_wrap(~gene, scales = "free_y") +
    scale_colour_manual(values = level_colors(ss[[color_by]])) +
    labs(x = NULL, y = "log2(normalised count + 1)") +
    theme_lab() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

plot_tg_scatter <- function(wide, tg_col, goi_cols, ss, color_by = "group") {
  d <- do.call(rbind, lapply(goi_cols, function(g) {
    r <- suppressWarnings(cor.test(wide[[tg_col]], wide[[g]], method = "spearman", exact = FALSE))
    data.frame(sample = wide$sample, tg = wide[[tg_col]], goi = wide[[g]],
               gene = sprintf("%s  (Spearman rho = %.2f, p = %.2g)", g, r$estimate, r$p.value),
               colour = wide[[color_by]])
  }))
  ggplot(d, aes(tg, goi)) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#666666", fill = "#e6e6e6",
                linewidth = 0.5) +
    geom_point(aes(colour = colour), size = 2.8) +
    facet_wrap(~gene, scales = "free_y") +
    scale_colour_manual(values = level_colors(ss[[color_by]]), name = color_by) +
    labs(x = paste0(tg_col, ": log2(normalised count + 1)"), y = "Gene of interest: log2(normalised count + 1)") +
    theme_lab()
}

# ---- enrichment ----------------------------------------------------------------------------
plot_enrichment <- function(d, n = 12, title = NULL) {
  d <- d[!is.na(d$padj), ]
  d <- do.call(rbind, lapply(split(d, d$analysis), function(x) head(x[order(x$padj), ], n)))
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d$label <- ifelse(nchar(d$term_name) > 55, paste0(substr(d$term_name, 1, 52), "..."), d$term_name)
  d$label <- paste0(d$label, "  [", d$term_id, "]")
  d$mlog10 <- -log10(pmax(d$padj, 1e-300))
  d$dir <- ifelse(grepl("_up$", d$analysis), "up", ifelse(grepl("_down$", d$analysis), "down", "gsea"))
  d$label <- factor(d$label, levels = unique(d$label[order(d$mlog10)]))
  ggplot(d, aes(mlog10, label)) +
    geom_segment(aes(x = 0, xend = mlog10, yend = label), colour = "#c4c4c4", linewidth = 0.5) +
    geom_point(aes(size = count, colour = dir)) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#9c9c9c", linewidth = 0.3) +
    facet_wrap(~analysis, scales = "free_y", ncol = 1) +
    scale_colour_manual(values = c(up = COL_UP, down = COL_DOWN, gsea = PAL_CAT[7]), guide = "none") +
    scale_size_area(max_size = 6, name = "genes") +
    labs(x = expression(-log[10]~adjusted~p), y = NULL, title = title) +
    theme_lab()
}
