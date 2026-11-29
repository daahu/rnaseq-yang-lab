#!/usr/bin/env Rscript
# GO over-representation (up / down separately) and GSEA per contrast, on Ensembl Plants IDs.
# Uses clusterProfiler when installed; otherwise a built-in hypergeometric ORA (GSEA skipped).
# Usage (from analysis/):  Rscript R/run_enrichment.R --config <outdir>/config.used.yaml

source("R/utils.R")
cfg <- read_cfg(get_config_path())
en <- cfg$enrichment
outdir <- out_path(cfg, "enrichment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

has_cp <- requireNamespace("clusterProfiler", quietly = TRUE)
message("clusterProfiler available: ", has_cp)

go <- NULL
if (nzchar(en$go_term2gene %||% "") && file.exists(en$go_term2gene)) {
  go <- read_tsv_base(en$go_term2gene, colClasses = "character")
  names(go)[1:3] <- c("ensembl_gene_id", "go_id", "go_name")
  go <- unique(go[nzchar(go$go_id), c("go_id", "ensembl_gene_id", "go_name")])
} else {
  message("No GO term2gene file -> GO enrichment skipped")
}

min_size <- en$min_size %||% 10
max_size <- en$max_size %||% 500

first_id <- function(x) sub("/.*$", "", x)  # "A/B" (several v5 genes) -> "A"

# Fallback ORA: hypergeometric test, BH-adjusted (same statistic as clusterProfiler::enricher)
ora_base <- function(genes, universe, t2g, t2n) {
  t2g <- t2g[t2g$gene %in% universe, ]
  sets <- split(t2g$gene, t2g$term)
  sizes <- lengths(sets)
  sets <- sets[sizes >= min_size & sizes <= max_size]
  N <- length(universe); n <- length(intersect(genes, universe))
  if (length(sets) == 0 || n == 0) return(NULL)
  rows <- lapply(names(sets), function(t) {
    s <- sets[[t]]; k <- intersect(genes, s)
    data.frame(term_id = t, set_size = length(s), count = length(k),
               gene_ratio = sprintf("%d/%d", length(k), n), bg_ratio = sprintf("%d/%d", length(s), N),
               pvalue = phyper(length(k) - 1, length(s), N - length(s), n, lower.tail = FALSE),
               genes = paste(k, collapse = "/"), stringsAsFactors = FALSE)
  })
  r <- do.call(rbind, rows)
  r <- r[r$count > 0, ]
  r$padj <- p.adjust(r$pvalue, "BH")
  r$term_name <- t2n$name[match(r$term_id, t2n$term)]
  r[order(r$pvalue), ]
}

run_ora <- function(genes, universe, t2g, t2n) {
  if (has_cp) {
    e <- tryCatch(clusterProfiler::enricher(genes, universe = universe, TERM2GENE = t2g, TERM2NAME = t2n,
                                            pvalueCutoff = 1, qvalueCutoff = 1,
                                            minGSSize = min_size, maxGSSize = max_size),
                  error = function(e) NULL)
    if (is.null(e)) return(NULL)
    d <- as.data.frame(e)
    if (nrow(d) == 0) return(NULL)
    tot <- as.integer(sub("/.*", "", d$BgRatio))
    return(data.frame(term_id = d$ID, term_name = d$Description, set_size = tot, count = d$Count,
                      gene_ratio = d$GeneRatio, bg_ratio = d$BgRatio, pvalue = d$pvalue,
                      padj = d$p.adjust, genes = d$geneID, stringsAsFactors = FALSE))
  }
  ora_base(genes, universe, t2g, t2n)
}

run_gsea <- function(ranks, t2g, t2n) {
  if (!has_cp) return(NULL)
  g <- tryCatch(clusterProfiler::GSEA(ranks, TERM2GENE = t2g, TERM2NAME = t2n, pvalueCutoff = 1,
                                      minGSSize = min_size, maxGSSize = max_size, verbose = FALSE, seed = TRUE),
                error = function(e) { message("  GSEA failed: ", conditionMessage(e)); NULL })
  if (is.null(g)) return(NULL)
  d <- as.data.frame(g)
  if (nrow(d) == 0) return(NULL)
  data.frame(term_id = d$ID, term_name = d$Description, set_size = d$setSize, count = d$setSize,
             nes = d$NES, gene_ratio = NA, bg_ratio = NA, pvalue = d$pvalue, padj = d$p.adjust,
             genes = d$core_enrichment, stringsAsFactors = FALSE)
}

summary_rows <- list()
for (ct in cfg$deg$contrasts) {
  tab <- read_tsv_base(out_path(cfg, "deseq", "deg", paste0(ct$name, ".tsv")))
  tab$ens <- first_id(tab$ensembl)
  tested <- tab[!is.na(tab$padj) & !is.na(tab$ens) & nzchar(tab$ens), ]
  n_lost <- sum(!is.na(tab$padj) & (is.na(tab$ens) | !nzchar(tab$ens)))
  universe <- unique(tested$ens)
  message(sprintf("%s: %d tested genes with Ensembl ID (%d without, excluded)", ct$name, length(universe), n_lost))

  results <- list()
  if (!is.null(go)) {
    t2g <- data.frame(term = go$go_id, gene = go$ensembl_gene_id)
    t2n <- unique(data.frame(term = go$go_id, name = go$go_name))
    for (dirn in c("up", "down")) {
      r <- run_ora(unique(tested$ens[tested$direction == dirn]), universe, t2g, t2n)
      if (!is.null(r)) { r$nes <- NA; results[[paste0("GO_ORA_", dirn)]] <- r }
    }
    if (isTRUE(en$gsea)) {
      rk <- tested[!is.na(tested$stat), ]
      rk <- rk[order(-abs(rk$stat)), ]
      rk <- rk[!duplicated(rk$ens), ]
      ranks <- sort(setNames(rk$stat, rk$ens), decreasing = TRUE)
      r <- run_gsea(ranks, t2g, t2n)
      if (!is.null(r)) results[["GO_GSEA"]] <- r
    }
  }
  if (isTRUE(en$kegg) && has_cp) {
    for (dirn in c("up", "down")) {
      k <- tryCatch(clusterProfiler::enrichKEGG(unique(tested$ens[tested$direction == dirn]), organism = "cre",
                                                keyType = "kegg", universe = universe, pvalueCutoff = 1,
                                                qvalueCutoff = 1),
                    error = function(e) { message("  KEGG failed (internet?): ", conditionMessage(e)); NULL })
      if (!is.null(k) && nrow(as.data.frame(k)) > 0) {
        d <- as.data.frame(k)
        results[[paste0("KEGG_ORA_", dirn)]] <- data.frame(
          term_id = d$ID, term_name = d$Description, set_size = as.integer(sub("/.*", "", d$BgRatio)),
          count = d$Count, gene_ratio = d$GeneRatio, bg_ratio = d$BgRatio, pvalue = d$pvalue,
          padj = d$p.adjust, genes = d$geneID, nes = NA, stringsAsFactors = FALSE)
      }
    }
  }

  # map Ensembl IDs in gene lists back to readable labels
  lab <- setNames(tested$gene_label, tested$ens)
  for (nm in names(results)) {
    r <- results[[nm]]
    r$genes <- vapply(strsplit(r$genes, "/"), function(g) paste(ifelse(is.na(lab[g]), g, lab[g]), collapse = ", "),
                      character(1))
    r$contrast <- ct$name
    r$analysis <- nm
    write_tsv_base(r, file.path(outdir, paste0(ct$name, "__", nm, ".tsv")))
    summary_rows[[paste(ct$name, nm)]] <- data.frame(
      contrast = ct$name, analysis = nm, n_terms_tested = nrow(r),
      n_significant = sum(r$padj < (en$pvalue_cutoff %||% 0.05), na.rm = TRUE),
      file = paste0(ct$name, "__", nm, ".tsv"), stringsAsFactors = FALSE)
  }
  summary_rows[[paste(ct$name, "ids")]] <- data.frame(
    contrast = ct$name, analysis = "id_mapping", n_terms_tested = length(universe), n_significant = n_lost,
    file = "", stringsAsFactors = FALSE)
}

summ <- if (length(summary_rows)) do.call(rbind, summary_rows) else
  data.frame(contrast = character(), analysis = character(), n_terms_tested = integer(),
             n_significant = integer(), file = character())
summ$engine <- if (has_cp) "clusterProfiler" else "base-R hypergeometric (GSEA skipped)"
write_tsv_base(summ, file.path(outdir, "summary.tsv"))
message("done")
