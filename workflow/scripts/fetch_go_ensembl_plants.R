#!/usr/bin/env Rscript
# One-off: download Chlamydomonas GO annotation from Ensembl Plants (v5.5 models) for the
# enrichment step, and store it in the sequencing vault.
#   Rscript workflow/scripts/fetch_go_ensembl_plants.R <vault>/annotations/go_term2gene_creinhardtii_v5.5.tsv
# Needs internet + the biomaRt package (BiocManager::install("biomaRt")).
# Output columns: ensembl_gene_id, go_id, go_name, namespace

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "go_term2gene_creinhardtii_v5.5.tsv"

mart <- biomaRt::useMart("plants_mart", dataset = "creinhardtii_eg_gene", host = "https://plants.ensembl.org")
go <- biomaRt::getBM(c("ensembl_gene_id", "go_id", "name_1006", "namespace_1003"), mart = mart)
names(go) <- c("ensembl_gene_id", "go_id", "go_name", "namespace")
go <- go[nzchar(go$go_id), ]
write.table(go, out, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("%d annotations, %d genes, %d terms -> %s", nrow(go), length(unique(go$ensembl_gene_id)),
                length(unique(go$go_id)), out))
