# Shared helpers for the analysis scripts and the Quarto report -------------------------

suppressPackageStartupMessages({
  library(yaml)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || identical(a, "")) b else a

get_config_path <- function(args = commandArgs(trailingOnly = TRUE)) {
  i <- which(args == "--config")
  if (length(i) == 0) stop("usage: Rscript <script> --config <outdir>/config.used.yaml")
  normalizePath(args[i + 1])
}

read_cfg <- function(path) {
  cfg <- yaml::read_yaml(path)
  cfg$.path <- path
  cfg
}

out_path <- function(cfg, ...) file.path(cfg$outdir, ...)

read_tsv_base <- function(path, ...) {
  utils::read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE, ...)
}

write_tsv_base <- function(df, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# Resolve user-supplied genes (IDs, base IDs or gene names, case-insensitive) to gene_id
resolve_genes <- function(query, ann) {
  query <- unlist(query)
  if (length(query) == 0) return(setNames(character(0), character(0)))
  hits <- vapply(query, function(q) {
    ql <- tolower(q)
    m <- which(tolower(ann$gene_id) == ql | tolower(ann$base_id) == ql)
    if (length(m) == 0) m <- which(tolower(ann$gene_name) == ql)
    if (length(m) == 0) m <- which(tolower(ann$gene_label) == ql)
    if (length(m) == 0) NA_character_ else ann$gene_id[m[1]]
  }, character(1))
  setNames(hits, query)
}

# ---- Visual system ---------------------------------------------------------------------
# Categorical slots in fixed order (validated palette, colorblind-safe for adjacent pairs).
PAL_CAT <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
COL_UP <- "#c93b3c"      # diverging red pole
COL_DOWN <- "#1b64be"    # diverging blue pole
COL_NS <- "#c4c4c4"
COL_MID <- "#efefef"     # diverging neutral midpoint
HEAT_DIV <- grDevices::colorRampPalette(c(COL_DOWN, "#84b9f3", COL_MID, "#f29a9a", COL_UP))(101)
HEAT_SEQ <- grDevices::colorRampPalette(c("#cce3fd", "#6aabf1", "#2370cd", "#0e3d7e"))(100)

level_colors <- function(x) {
  lv <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
  if (length(lv) > length(PAL_CAT)) {
    warning("more than 8 levels: colours repeat; consider faceting")
    return(setNames(rep_len(PAL_CAT, length(lv)), lv))
  }
  setNames(PAL_CAT[seq_along(lv)], lv)
}

theme_lab <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#ececec", linewidth = 0.3),
      axis.line = ggplot2::element_line(colour = "#9c9c9c", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = "#555555"),
      axis.title = ggplot2::element_text(colour = "#333333"),
      plot.title = ggplot2::element_text(face = "bold", colour = "#191919"),
      plot.subtitle = ggplot2::element_text(colour = "#666666"),
      legend.position = "right",
      strip.text = ggplot2::element_text(face = "bold", colour = "#333333")
    )
}
