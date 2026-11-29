#!/usr/bin/env python3
"""Build the tidy count matrix (gene_id + one integer column per sample).

Modes
  matrix        : Plasmidsaurus (or any) gene x sample matrix; columns picked via samplesheet
                  'counts_column', renamed to 'sample'. Other columns (gene_name, length...) ignored.
                  Plasmidsaurus unified matrix: '<ID>_count' / '<ID>_cpm' pairs -> counts_column may
                  be '<ID>' and the '_count' column is used (cpm ignored).
  per-sample    : one 2-column file per sample (gene_id <tab> count), from samplesheet 'file'
  featurecounts : featureCounts output; sample columns matched to samplesheet by BAM path order
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd


def read_any(path: str) -> pd.DataFrame:
    sep = "," if path.endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, comment=None)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--mode", required=True, choices=["matrix", "per-sample", "featurecounts"])
    ap.add_argument("--matrix", default="")
    ap.add_argument("--id-column", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    ss = pd.read_csv(a.samplesheet, sep="\t", dtype=str).fillna("")

    if a.mode == "matrix":
        m = read_any(a.matrix)
        idc = a.id_column or m.columns[0]
        cols = [c if c in m.columns else f"{c}_count" for c in ss["counts_column"]]
        missing = [c for c in cols if c not in m.columns]
        if missing:
            sys.exit(f"counts_column(s) not in matrix: {missing}\nMatrix columns: {list(m.columns)}")
        # gene IDs from idc (e.g. Plasmidsaurus 'gene_name' = Cre01.g000017); rows where it is
        # empty or not unique fall back to the first column (e.g. CHLRE_01g000017v5)
        ids = m[idc].astype("string").str.strip()
        bad = ids.isna() | (ids == "") | ids.duplicated(keep=False)
        if idc != m.columns[0] and bad.any():
            print(f"NOTE: {int(bad.sum())} genes with empty/duplicated '{idc}' keep their "
                  f"'{m.columns[0]}' ID", file=sys.stderr)
            ids = ids.where(~bad, m[m.columns[0]].astype("string"))
        counts = pd.concat([ids.rename("gene_id"), m[cols]], axis=1)
        counts.columns = ["gene_id"] + ss["sample"].tolist()
    elif a.mode == "per-sample":
        parts = []
        for _, r in ss.iterrows():
            d = pd.read_csv(r["file"], sep="\t", header=None, comment="#", usecols=[0, 1],
                            names=["gene_id", r["sample"]])
            d = d[~d["gene_id"].astype(str).str.startswith("__")]  # htseq summary rows
            parts.append(d.set_index("gene_id"))
        counts = pd.concat(parts, axis=1).fillna(0).reset_index()
    else:  # featurecounts
        m = pd.read_csv(a.matrix, sep="\t", comment="#")
        sample_cols = m.columns[6:]
        if len(sample_cols) != len(ss):
            sys.exit("featureCounts columns do not match samplesheet length")
        counts = m[["Geneid"] + list(sample_cols)].copy()
        counts.columns = ["gene_id"] + ss["sample"].tolist()

    counts["gene_id"] = counts["gene_id"].astype(str)
    if counts["gene_id"].duplicated().any():
        n = int(counts["gene_id"].duplicated().sum())
        print(f"WARNING: {n} duplicated gene IDs summed", file=sys.stderr)
        counts = counts.groupby("gene_id", sort=False, as_index=False).sum()

    vals = counts.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
    if vals.isna().any().any():
        sys.exit("non-numeric values in count columns")
    if (vals < 0).any().any():
        sys.exit("negative counts found")
    if not np.allclose(vals, vals.round()):
        print("WARNING: non-integer counts rounded (DESeq2 needs integers)", file=sys.stderr)
    counts.iloc[:, 1:] = vals.round().astype(int)

    counts.to_csv(a.out, sep="\t", index=False)
    print(f"counts: {counts.shape[0]} genes x {counts.shape[1] - 1} samples")


if __name__ == "__main__":
    main()
