#!/usr/bin/env python3
"""Generate the tiny synthetic test set (Chlamydomonas v5.5 IDs). Deterministic (seed 7).

Design: 2 strains (WT, mutA) x 2 treatments (control, treated) x 3 replicates = 12 samples.
Planted signal:
  * 150 genes respond to treatment, 80 genes differ between strains
  * transgene TG_mVenus expressed in mutA only, with replicate-level dose variation
  * Cre01.g000050 (GOI) tracks the transgene dose
  * GO:TEST0001 contains treatment-UP genes, GO:TEST0002 treatment-DOWN genes
Count matrix mimics the Plasmidsaurus unified TSV: gene_id (Ensembl), gene_name (v5.5 Cre ID),
gene_biotype, then <ID>_cpm / <ID>_count per sample, fractional counts, and one sample
(mutA_treated_3) missing as if it had failed Plasmidsaurus QC.
Also writes fake v6.1 gene-name and v5->v6 mapping files to exercise both ID conversions.
"""
from pathlib import Path

import numpy as np
import pandas as pd

rng = np.random.default_rng(7)
D = Path(__file__).parent / "data"
D.mkdir(exist_ok=True)

# ---- genes ------------------------------------------------------------------------------
genes = []
for chrom in range(1, 18):
    for k in range(1, 116):
        genes.append(f"Cre{chrom:02d}.g{k * 50:06d}")
genes += [f"g{17000 + i}" for i in range(40)]          # unplaced v5.5 genes (no Ensembl regex)
genes.append("TG_mVenus")                               # transgene placeholder
G = len(genes)

# ---- samples ------------------------------------------------------------------------------
samples = []
i = 0
for strain in ["WT", "mutA"]:
    for trt in ["control", "treated"]:
        for rep in (1, 2, 3):
            i += 1
            samples.append(dict(strain=strain, treatment=trt, replicate=rep,
                                sample=f"{strain}_{trt}_{rep}",
                                column=f"TST9QX_{i}"))
S = pd.DataFrame(samples)

# ---- counts ---------------------------------------------------------------------------------
mu = np.exp(rng.normal(4.5, 1.8, G)).clip(0.5, 2e4)
lfc = np.zeros((G, len(S)))
idx = rng.permutation(np.arange(G - 41))                # only nuclear Cre genes get planted effects
trt_up, trt_down, strain_de = idx[:90], idx[90:150], idx[150:230]
is_trt = (S.treatment == "treated").values
is_mut = (S.strain == "mutA").values
lfc[np.ix_(trt_up, is_trt)] += rng.uniform(1.2, 3, len(trt_up))[:, None]
lfc[np.ix_(trt_down, is_trt)] -= rng.uniform(1.2, 3, len(trt_down))[:, None]
lfc[np.ix_(strain_de, is_mut)] += rng.choice([-1, 1], len(strain_de))[:, None] * rng.uniform(1, 2.5, len(strain_de))[:, None]

dose = np.where(is_mut, rng.uniform(0.6, 1.6, len(S)), 0.0)      # transgene dose per sample
tg = G - 1
mu[tg] = 1.0
lfc[tg] = np.log2(1500 * np.maximum(dose, 1e-3)) * is_mut
goi = genes.index("Cre01.g000050")
mu[goi] = 300
lfc[goi] = np.log2(1 + 2.5 * dose)

libsize = rng.uniform(0.6, 1.4, len(S))
means = mu[:, None] * 2 ** lfc * libsize[None, :]
disp = 0.05 + 1 / (means + 1)
counts = rng.negative_binomial(1 / disp, 1 / (1 + means * disp))

counts = counts + rng.choice([0, 0, 0, 0.25, 0.5, 0.75], counts.shape) * (counts > 0)  # fractional, like Plasmidsaurus
def ensembl_or_id(g):
    return f"CHLRE_{g[3:5]}g{g.split('.g')[1]}v5" if g.startswith("Cre") else g
m = pd.DataFrame({"gene_id": [ensembl_or_id(g) for g in genes], "gene_name": genes,
                  "gene_biotype": "protein_coding"})
cpm = counts / counts.sum(axis=0) * 1e6
keep = S["sample"] != "mutA_treated_3"            # "failed QC": absent from the delivery
for j in np.where(keep)[0]:
    m[f"{S.column[j]}_cpm"] = cpm[:, j]
    m[f"{S.column[j]}_count"] = counts[:, j]
m.to_csv(D / "plasmidsaurus_counts.tsv", sep="\t", index=False)

ss = S[["sample", "strain", "treatment", "replicate"]].copy()
ss["file"] = ""
ss["counts_column"] = S["column"]
ss.to_csv(D / "samplesheet_test.tsv", sep="\t", index=False)

# ---- fake v5 -> v6 mapping + v6.1 gene names ----------------------------------------------
cre = [g for g in genes if g.startswith("Cre")]
rows = []
for g in cre:
    chrom, num = g[3:5], int(g.split(".g")[1])
    v6 = f"Cre{chrom}.g{num + 7:06d}"                 # deliberately different numbering
    status = rng.choice(["safe_to_automate", "manual_review", "no_match"], p=[0.88, 0.08, 0.04])
    rows.append((g, v6, status))
    if rng.random() < 0.01:                             # a few split genes (1 v5 -> 2 v6)
        rows.append((g, f"Cre{chrom}.g{num + 9:06d}", "safe_to_automate"))
mp = pd.DataFrame(rows, columns=["v5_gene_name", "gffcomp_v6_gene_name", "final_annotation"])
mp.to_csv(D / "master_mapping_v5_to_v6.csv", index=False)

names = []
for j, v6 in enumerate(mp["gffcomp_v6_gene_name"]):
    if rng.random() < 0.45:
        names.append((f"{v6}_4532.1", f"TSTN{j:04d}"))
        if rng.random() < 0.05:                          # second transcript, different name
            names.append((f"{v6}_4532.2", f"TSTN{j:04d}b"))
v6_goi2 = mp.loc[mp.v5_gene_name == "Cre02.g000050", "gffcomp_v6_gene_name"].iloc[0]
names.append((f"{v6_goi2}_4532.1", "GOI2NAME"))         # GOI given by name in the test config
for v in mp["gffcomp_v6_gene_name"].sample(4, random_state=1):   # shared names -> gene_label adds ID
    names.append((f"{v}_4532.1", "SHARED1"))
pd.DataFrame(names).drop_duplicates(0, keep="last").to_csv(
    D / "geneName_v6.1_test.txt", sep="\t", header=False, index=False)

# ---- fake GO annotation on Ensembl Plants IDs ----------------------------------------------
def ens(g):
    return f"CHLRE_{g[3:5]}g{g.split('.g')[1]}v5"

go = []
for t in range(3, 43):
    for g in rng.choice(cre, rng.integers(15, 80), replace=False):
        go.append((ens(g), f"GO:TEST{t:04d}", f"random term {t}"))
for g in [genes[k] for k in trt_up[:40]] + list(rng.choice(cre, 10)):
    go.append((ens(g), "GO:TEST0001", "planted: treatment-induced"))
for g in [genes[k] for k in trt_down[:30]] + list(rng.choice(cre, 10)):
    go.append((ens(g), "GO:TEST0002", "planted: treatment-repressed"))
pd.DataFrame(go, columns=["ensembl_gene_id", "go_id", "go_name"]).drop_duplicates().to_csv(
    D / "go_term2gene_test.tsv", sep="\t", index=False)

print(f"test data: {G} genes x {len(S)} samples -> {D}")
