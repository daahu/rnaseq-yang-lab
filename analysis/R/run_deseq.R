#!/usr/bin/env Rscript
# QC metrics + DESeq2 for every contrast in the config.
# Usage (from analysis/):  Rscript R/run_deseq.R --config <outdir>/config.used.yaml

suppressPackageStartupMessages({
  library(DESeq2)
})
source("R/utils.R")

cfg <- read_cfg(get_config_path())
set.seed(1)
message("== DESeq2 | project: ", cfg$project$name)

ss <- read_tsv_base(out_path(cfg, "samplesheet.validated.tsv"), colClasses = "character")
counts_df <- read_tsv_base(out_path(cfg, "counts", "counts.tsv"))
ann <- read_tsv_base(out_path(cfg, "annotation", "gene_annotation.tsv"), colClasses = "character")

cts <- as.matrix(counts_df[, ss$sample, drop = FALSE])
rownames(cts) <- counts_df$gene_id
storage.mode(cts) <- "integer"

# ---- QC metrics (on all genes, before filtering) ------------------------------------
lib <- colSums(cts)
top100 <- apply(cts, 2, function(x) sum(sort(x, decreasing = TRUE)[seq_len(min(100, length(x)))]))
qc <- data.frame(
  sample = ss$sample,
  library_size = as.numeric(lib),
  detected_genes = as.integer(colSums(cts > 0)),
  detected_genes_10 = as.integer(colSums(cts >= 10)),
  pct_top100_genes = round(100 * top100 / pmax(lib, 1), 2),
  stringsAsFactors = FALSE
)
for (nm in names(cfg$qc$organelle_patterns %||% list())) {
  pat <- cfg$qc$organelle_patterns[[nm]]
  idx <- grepl(pat, rownames(cts))
  qc[[paste0("pct_", nm)]] <- if (any(idx)) round(100 * colSums(cts[idx, , drop = FALSE]) / pmax(lib, 1), 3) else NA
}
fc_sum <- out_path(cfg, "counts", "featurecounts.txt.summary")
if (file.exists(fc_sum)) {
  fs <- read_tsv_base(fc_sum)
  tot <- colSums(fs[, -1, drop = FALSE])
  assigned <- unlist(fs[fs$Status == "Assigned", -1])
  qc$pct_assigned <- round(100 * assigned / tot, 2)
  qc$total_reads_fc <- as.numeric(tot)
}

# ---- filtering ------------------------------------------------------------------------
keep_ids <- c(resolve_genes(cfg$genes_of_interest$transgenes, ann),
              resolve_genes(cfg$genes_of_interest$goi, ann))
keep_ids <- keep_ids[!is.na(keep_ids)]
min_c <- cfg$qc$min_counts %||% 10
min_s <- min(cfg$qc$min_samples %||% 3, ncol(cts))
keep <- rowSums(cts >= min_c) >= min_s | rownames(cts) %in% keep_ids
message(sprintf("genes kept after filtering: %d / %d (>= %d counts in >= %d samples)",
                sum(keep), length(keep), min_c, min_s))

# ---- DESeq2 ---------------------------------------------------------------------------
design <- as.formula(cfg$deg$design)
design_vars <- all.vars(design)
cd <- ss
rownames(cd) <- cd$sample
for (v in design_vars) cd[[v]] <- factor(cd[[v]])
ref_set <- character(0)
for (ct in cfg$deg$contrasts) {  # first contrast on a variable sets its reference level
  v <- ct$variable
  if (!v %in% ref_set) {
    cd[[v]] <- relevel(cd[[v]], ref = as.character(ct$reference))
    ref_set <- c(ref_set, v)
  }
}

dds <- DESeqDataSetFromMatrix(cts[keep, , drop = FALSE], colData = cd, design = design)
dds <- DESeq(dds, quiet = TRUE)

vsd <- tryCatch(vst(dds, blind = FALSE),
                error = function(e) {
                  message("vst() not possible (", conditionMessage(e), ") -> varianceStabilizingTransformation()")
                  varianceStabilizingTransformation(dds, blind = FALSE)
                })
norm <- counts(dds, normalized = TRUE)

shrink_lfc <- function(dds, res, ct, method) {
  v <- ct$variable; test <- as.character(ct$test); ref <- as.character(ct$reference)
  chain <- unique(c(method, "ashr", "normal"))
  if (identical(method, "none")) return(list(res = res, method = "none"))
  for (m in chain) {
    out <- tryCatch({
      if (m == "apeglm") {
        if (!requireNamespace("apeglm", quietly = TRUE)) stop("apeglm not installed")
        d2 <- dds
        d2[[v]] <- relevel(d2[[v]], ref = ref)
        d2 <- nbinomWaldTest(d2, quiet = TRUE)
        coef <- paste0(v, "_", make.names(test), "_vs_", make.names(ref))
        if (!coef %in% resultsNames(d2)) stop("coef not found: ", coef)
        lfcShrink(d2, coef = coef, type = "apeglm", quiet = TRUE)
      } else if (m == "ashr") {
        if (!requireNamespace("ashr", quietly = TRUE)) stop("ashr not installed")
        lfcShrink(dds, contrast = c(v, test, ref), res = res, type = "ashr", quiet = TRUE)
      } else {
        lfcShrink(dds, contrast = c(v, test, ref), res = res, type = "normal", quiet = TRUE)
      }
    }, error = function(e) { message("  shrinkage '", m, "' unavailable: ", conditionMessage(e)); NULL })
    if (!is.null(out)) return(list(res = out, method = m))
  }
  list(res = res, method = "none")
}

fdr <- cfg$deg$fdr %||% 0.05
lfc_thr <- cfg$deg$lfc %||% 0.5
ann_idx <- match(rownames(dds), ann$gene_id)
summ <- list()
dir.create(out_path(cfg, "deseq", "deg"), recursive = TRUE, showWarnings = FALSE)

for (ct in cfg$deg$contrasts) {
  message("contrast: ", ct$name)
  res <- results(dds, contrast = c(ct$variable, as.character(ct$test), as.character(ct$reference)), alpha = fdr)
  sh <- shrink_lfc(dds, res, ct, cfg$deg$shrinkage %||% "apeglm")
  tab <- data.frame(
    gene_id = rownames(res),
    base_id = ann$base_id[ann_idx],
    gene_name = ann$gene_name[ann_idx],
    gene_label = ann$gene_label[ann_idx],
    ensembl = ann$ensembl[ann_idx],
    baseMean = res$baseMean,
    log2FoldChange = sh$res$log2FoldChange,
    lfcSE = sh$res$lfcSE,
    log2FC_unshrunk = res$log2FoldChange,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    stringsAsFactors = FALSE
  )
  tab$direction <- ifelse(!is.na(tab$padj) & tab$padj < fdr & abs(tab$log2FoldChange) >= lfc_thr,
                          ifelse(tab$log2FoldChange > 0, "up", "down"), "ns")
  tab <- tab[order(tab$padj, -abs(tab$log2FoldChange), na.last = TRUE), ]
  write_tsv_base(tab, out_path(cfg, "deseq", "deg", paste0(ct$name, ".tsv")))
  summ[[ct$name]] <- data.frame(
    contrast = ct$name, variable = ct$variable, test = ct$test, reference = ct$reference,
    n_tested = sum(!is.na(tab$padj)), up = sum(tab$direction == "up"), down = sum(tab$direction == "down"),
    fdr = fdr, lfc = lfc_thr, shrinkage = sh$method, stringsAsFactors = FALSE
  )
  message(sprintf("  up: %d  down: %d  (shrinkage: %s)", summ[[ct$name]]$up, summ[[ct$name]]$down, sh$method))
}

# ---- outputs --------------------------------------------------------------------------
saveRDS(dds, out_path(cfg, "deseq", "dds.rds"))
saveRDS(vsd, out_path(cfg, "deseq", "vsd.rds"))
write_tsv_base(data.frame(gene_id = rownames(vsd), round(assay(vsd), 4), check.names = FALSE),
               out_path(cfg, "deseq", "vst.tsv"))
write_tsv_base(data.frame(gene_id = rownames(norm), gene_label = ann$gene_label[ann_idx],
                          round(norm, 2), check.names = FALSE),
               out_path(cfg, "deseq", "normalized_counts.tsv"))
write_tsv_base(qc, out_path(cfg, "deseq", "qc_metrics.tsv"))
write_tsv_base(do.call(rbind, summ), out_path(cfg, "deseq", "summary.tsv"))
writeLines(c(
  paste("n_genes_total", nrow(cts), sep = "\t"),
  paste("n_genes_kept", sum(keep), sep = "\t"),
  paste("DESeq2", as.character(packageVersion("DESeq2")), sep = "\t"),
  paste("R", R.version.string, sep = "\t")
), out_path(cfg, "deseq", "run_info.tsv"))
message("done")
