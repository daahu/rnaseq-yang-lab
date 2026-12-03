## Computational and Synthetic Biology (Yang) Lab's RNA-seq standarised pipeline 

#### Bulk RNA-seq pipeline: Plasmidsaurus output files 🦕 → QC 🔍 → DESeq2 📈 → Quarto report 📎

date: 2026/11/27

### Workflow and background

Hello! 👩🏻‍🔬🧑🏼‍🔬 This is a template for the lab's routine bulk RNA-seq. Given the fast turnarounds for RNAseq and our needs of performing repetitive analysis, this tool can help us streamline our results, and track our tool version use in a consistent way for reproducibility.

The pipeline takes **Plasmidsaurus** delivery files (count matrix, BAM or FASTQ) for *Chlamydomonas reinhardtii* as an input. It produces QC, differential expression and one self-contained **HTML report** which can be then shared.

As you can see in the scheme below, depending on wether you want to work with the pre-aligned counts matrix, or do a re-alignment (to insert transgene, change genome version), the pipeline can be flexible.

```
Plasmidsaurus delivery ──┬─ counts (default) ────────────────────────────┐
                         ├─ BAM   ─► featureCounts (our GTF) ────────────┤
                         └─ FASTQ ─► fastp ─► STAR ─► (UMI) ─► featureCounts
                                                                          ▼
          counts.tsv ─► gene names (v6.1) + Ensembl IDs ─► DESeq2 ─► (GO enrichment) ─► report.html
```

- **Workflow:** Snakemake. **Python env:** uv. **R env:** renv. **Command-line tools:** Docker. **Reports:** Quarto.
- Every step is driven by one `config.yaml` plus one `samplesheet.tsv` per project.

> 💡 Note: as of December 1st 2026 I was informed by the Plasmidsaurus support team that the only reference available for now is the v.5.5 of the genome. Upgrading to v.6.1 rquires realignment.
---

### 1. Requirements

#### System
| | Minimum | Notes |
|---|---|---|
| OS | macOS (Intel or Apple Silicon) or Linux | **Windows via WSL2** |
| RAM | 8 GB for entry `counts` / `bam` | ~16 GB to build a STAR index for Chlamydomonas (~111 Mb genome) |
| Disk | a few GB per project | BAM/FASTQ stay on the NAS; only results are written locally |
| NAS | sequencing vault mounted (e.g. `/Volumes/sequencing_vault`) | add the mount to `tools.docker_mounts` |

note: the sequencing vault to be set-up by dani on the lab NAS or metabolite.

#### Managers and tools
| Tool | Version | Used for | Install |
|---|---|---|---|
| [uv](https://docs.astral.sh/uv/) | ≥ 0.5 | Python env (Snakemake, pandas) | `curl -LsSf https://astral.sh/uv/install.sh \| sh` |
| R | ≥ 4.3 | DESeq2, plots | CRAN / `brew install r` |
| renv | ≥ 1.0 | R package versions (`analysis/renv.lock`) | installed by `make setup-r` |
| [Quarto](https://quarto.org) | ≥ 1.5 | HTML report | quarto.org installer |
| Docker Desktop | any recent | STAR, samtools, featureCounts, fastp, umi_tools, MultiQC | only for entries `bam` / `fastq` |
| GNU make | any | shortcuts | preinstalled on macOS/Linux |

R packages (installed by renv): DESeq2, apeglm, ashr, clusterProfiler, ggplot2, ggrepel, patchwork,
pheatmap, DT, plotly, yaml, jsonlite, matrixStats, knitr, rmarkdown.

#### Files needed per project
| File | Entry | Where |
|---|---|---|
| Plasmidsaurus count matrix | `counts` | delivery folder on the NAS |
| Plasmidsaurus BAMs | `bam` | delivery folder on the NAS |
| FASTQ (`.fastq.gz`) | `fastq` | delivery folder on the NAS |
| `samplesheet.tsv` | all | written by user (`prefill_samplesheet.py` helps) |
| Genome FASTA, GTF, STAR index | `bam` / `fastq` | **vault**, see §5 |
| v6.1 gene-name file, v5↔v6 master mapping | all (gene names) | **vault**, see §5 |
| GO annotation (Ensembl Plants IDs) | enrichment | **vault**, see §5 |

---

### 2. Setup (once per machine)

```bash
git clone https://github.com/daahu/rnaseq-yang-lab && cd rnaseq-yang-lab
make setup          # uv sync + renv (first time it creates analysis/renv.lock -> commit it)
make image          # Docker image with the command-line tools (only needed for bam / fastq)
make test           # synthetic test; report in results_test/report/
```

> 💡 Note: I reccomend to run _make test_ before working on data to check there are no conflicts or errors in a new machine ruunning the pipeline. The test is quick and on synthetic data (see §11).

On Apple Silicon the image is built natively for arm64. If a bioconda package has no arm64 build,
use `make image PLATFORM=linux/amd64`. It is slower (emulated) but always works.

---

### 3. Running a project

```bash
cp config/config.yaml config/projects/2026-12_myexp.yaml     # edit it manually according to input 

uv run python workflow/scripts/prefill_samplesheet.py \
    --matrix /Volumes/vault/.../counts.tsv --strip-order --out config/projects/2026-12_myexp.samplesheet.tsv #example to pre-fill a samplesheet

# -> fill strain / treatment / replicate by hand, then point inputs.samplesheet to it

make dryrun CONFIG=config/projects/2026-12_myexp.yaml       # what will run
make run    CONFIG=config/projects/2026-12_myexp.yaml CORES=4
make report CONFIG=...                                      # re-render the report
```

The report ends up in `<outdir>/report/<project>_report.html`. Everything else is in `<outdir>/`
(see §8).

#### Entry points (`entry:` in the config)
| Entry | Starts from | Runs | When |
|---|---|---|---|
| `counts` *(default)* | Plasmidsaurus count matrix (or per-sample count files) | checks → report | most experiments; minutes, no Docker |
| `bam` | Plasmidsaurus deduplicated BAMs | samtools stats, featureCounts with **our** GTF (+ transgene GTF), MultiQC | another annotation version, or a transgene missing from their reference |
| `fastq` | raw FASTQ | fastp → STAR (index built from FASTA + GTF + transgenes) → optional UMI dedup → featureCounts, MultiQC | realigning (e.g. to v6.1), new reference |


#### For FASTQ files as entry

The overall workflow for the alignment (most samples to upgrade to v.6.1) is detailed below. Note is important to have a Docker image to be able to run STAR and alignment (see §2).

```
FASTQ ─► fastp ─► star_align ─┐
FASTQ ─► fastp ─► star_align ─┼─► featureCounts ─► counts.tsv ─► gene names / Ensembl IDs
  ...      (×6 samples)       │                                        │
genome + GTF ─► star_index ───┘                                         ▼
                                     samtools stats ─► MultiQC      DESeq2 ─► GO enrichment
                                                                       │            │
                                                                       └──► Quarto report ◄┘
```

> 💡 Note: this step takes quite a while, sample dependent, but overall alignment is the most time-consuming step. I would reccomend to first do a report with the alignment plasmidsaurus provides and then run the full alignment.
---

### 4. Samplesheet

Naming in the lab is not standardised, so metadata goes in **explicit columns** and is never parsed
from file names:

| column | required | meaning |
|---|---|---|
| `sample` | ✔ | label used in plots/tables (unique) |
| `strain` | ✔ | e.g. `WT`, `SPA1`, `Mon-Clo` |
| `treatment` | ✔ | e.g. `control`, `treated`, `cyt` |
| `replicate` | ✔ | 1, 2, 3 … |
| `file` | bam/fastq | path to BAM / FASTQ (R1) or per-sample count file |
| `file2` | paired FASTQ | R2 |
| `counts_column` | counts | column name in the Plasmidsaurus matrix (defaults to `sample`) |
| *anything else* | | e.g. `batch`; usable in `deg.design` |

`group` (= `strain_treatment`) is added automatically. The pipeline stops with a clear message
when a value is missing, a file doesn't exist, or a contrast level is not in the samplesheet.

Contrasts (in the config):
```yaml
deg:
  design: "~ strain + treatment"      # or "~ batch + group", ...
  contrasts:
    - {name: treated_vs_control, variable: treatment, test: treated, reference: control}
    - {name: mutA_vs_WT,         variable: strain,    test: mutA,    reference: WT}
```

---

### 5. Reference files (sequencing vault)

> **Fill in the vault paths below** and copy them into the config.

| What | Config key | Vault path |
|---|---|---|
| Genome FASTA v5.5 | `genome.fasta` | `<VAULT>/references/…` |
| GTF v5.5 | `genome.gtf` | `<VAULT>/references/…` |
| STAR index v5.5 | `genome.star_index` | `<VAULT>/references/…` |
| Genome FASTA / GTF / STAR index v6.1 (CC-4532) | `genome.*` | `<VAULT>/references/…` |
| Transgene FASTA + GTF | `genome.transgene_fasta/_gtf` | `<VAULT>/constructs/…` |
| v6.1 gene names (`CreinhardtiiCC_4532_707_v6.1.geneName_supp_Ma2021.txt`) | `annotation.gene_name_file` | `<VAULT>/genome_annotations/…` |
| v5↔v6 master mapping (`master_mapping_v5_to_v6.csv`) | `annotation.v5_to_v6_mapping` | `<VAULT>/gene_id_standarisation/…` |
| GO annotation, Ensembl Plants IDs | `enrichment.go_term2gene` | `<VAULT>/annotations/…` |

`genome.version` (`v5.5` or `v6.1`) controls how gene IDs are handled. Plasmidsaurus counts are
currently **v5.5**.

---

### 6. Gene names and Ensembl IDs (helpers)

Both helpers are bulk adaptations of the lab's single-cell snippets. They run automatically after
counting, and both also work on their own.

**`workflow/scripts/annotate_gene_names.py`**: standardised gene names
- Names come from the v6.1 geneName file. A gene gets one name; if its transcripts have different
  names, they are joined with `/`.
- **v5.5 data:** each v5 ID is first converted to its v6.1 ID through the master mapping, using only
  rows with `final_annotation == safe_to_automate`.
- Genes without a name keep their ID.
- `gene_label` adds `(ID)` when several genes share a name, so plot labels stay unambiguous.

**`workflow/scripts/convert_ids.py`**: Ensembl Plants IDs (`CHLRE_01g000050v5`) for enrichment
- **v5.5:** direct regex, `Cre01.g000050` → `CHLRE_01g000050v5`.
- **v6.1:** strips `_4532.v6.1`, uses the master mapping (`safe_to_automate` rows only) to get the
  v5 ID, then applies the same regex.
- Genes that can't be converted (unplaced `g####` genes, unsafe mappings, transgenes) get an empty
  value, and the count is reported.

```bash
# standalone, e.g. on single-cell markers
uv run python workflow/scripts/convert_ids.py --input markers.csv --id-column gene_ids \
    --version v6.1 --mapping <VAULT>/.../master_mapping_v5_to_v6.csv --out markers_with_ensembl.csv
```

---

### 7. Report contents

1. **Overview:** project, input, genome, design, samplesheet, % of genes with a name and with an Ensembl ID.
2. **QC per sample:** library size, detected genes, % of counts in the top 100 genes, organelle %
   (v6.1), % assigned (bam/fastq), count distributions, automatic outlier flags, and a link to MultiQC.
3. **Sample comparison:** PCA (PC1/2, PC3/4), variance explained, and a correlation heatmap.
4. **Differential expression:**
   - a DE summary and the overlap between contrasts
   - for each contrast: a volcano plot (genes of interest circled), an interactive volcano, an MA
     plot, a heatmap of the top DE genes, and a searchable/exportable table
5. **Heatmap** of the top DE genes across all contrasts, plus an optional custom gene set.
6. **Transgene and genes of interest:**
   - expression per group, and a DE table for those genes
   - transgene vs gene-of-interest scatter with Spearman ρ
   - gene-of-interest/transgene ratio
7. **GO enrichment** (optional): ORA for up- and down-regulated genes against the tested genes,
   plus GSEA on the Wald statistic.
8. **Methods** paragraph generated from the config, output file list, and session info.

All figures are also saved as PNG and PDF in `<outdir>/figures/`.

---

### 8. Outputs

```
<outdir>/
├── config.used.yaml            resolved config (absolute paths) - provenance
├── samplesheet.validated.tsv
├── counts/counts.tsv           tidy gene x sample integer matrix
├── annotation/gene_annotation.tsv   gene_id, gene_name, gene_label, v6_id, ensembl
├── deseq/                      dds.rds, vst.tsv, normalized_counts.tsv, qc_metrics.tsv, summary.tsv
│   └── deg/<contrast>.tsv      all tested genes (shrunk + raw log2FC, padj, direction)
├── enrichment/                 <contrast>__GO_ORA_up/down.tsv, __GO_GSEA.tsv
├── figures/                    PNG + PDF of every plot
├── qc/multiqc_report.html      (bam / fastq)
├── report/<project>_report.html
└── logs/
```

---

### 9. Notes on Plasmidsaurus 3′ RNA-seq

- Reads are 3′-end tags, so all analysis is **gene-level**. There's no isoform analysis and no gene-length (TPM) normalisation.
- Counting is stranded forward (`processing.strandedness: 1`).
- **Transgenes** are counted only if they are in the reference **and** their annotation covers the
  3′ end/polyA region (for example the 3′ UTR plus bGH or SV40 polyA). Otherwise use entry `fastq`
  with `genome.transgene_fasta/gtf`.
- Plasmidsaurus BAMs are already UMI-deduplicated. Set `processing.umi.enabled: true` only for raw
  FASTQ that still carry UMIs.

---

### 10. Enrichment files

Ensembl Plants annotates the **v5.5** models, which is why IDs are converted. To create the GO
table once (needs internet and the biomaRt package):

```bash
Rscript workflow/scripts/fetch_go_ensembl_plants.R <VAULT>/annotations/go_term2gene_creinhardtii_v5.5.tsv
```
Format: TSV with columns `ensembl_gene_id, go_id, go_name` (and optionally `namespace`). KEGG
(`enrichment.kegg: true`) uses `clusterProfiler::enrichKEGG(organism = "cre")` online.

---

### 11. Testing

`make test` runs the full counts → report path on a tiny **synthetic** v5.5 dataset
(`test/make_test_data.py`: 1,996 genes, 2 strains × 2 treatments × 3 replicates). The dataset has
planted DE genes, a transgene (`TG_mVenus`), a gene of interest that tracks the transgene, two
planted GO terms, and fake v6.1 name and v5↔v6 mapping files. It takes about 1 minute and needs no Docker.

---

### Repository layout

```
config/            config.yaml (template), samplesheet.tsv (template)
workflow/          Snakefile, rules/*.smk, scripts/ (Python helpers + GO download)
analysis/          R project (renv): R/run_deseq.R, R/run_enrichment.R, R/plots.R, R/utils.R,
                   report.qmd + child templates (_contrast, _transgene, _enrichment), assets/style.css
docker/            Dockerfile + environment.yml for the command-line tools
test/              synthetic data generator, data/, config_test.yaml
Makefile           setup / image / run / report / test
```

Enjoy! 🧬🧪🪴🫧 