#!/usr/bin/env python3
"""Add Ensembl Plants gene IDs (CHLRE_01g000050v5) to any table of Chlamydomonas genes.

Bulk adaptation of the lab's single-cell marker helper. Ensembl Plants models are v5.5, so:
  * v5.5 IDs : direct regex   Cre01.g000050            -> CHLRE_01g000050v5
  * v6.1 IDs : strip suffix   Cre01.g000050_4532.v6.1  -> Cre01.g000050 (v6)
               -> master mapping (final_annotation == "safe_to_automate" only)
               -> v5 gene name -> regex -> CHLRE_..v5
IDs that cannot be converted (unplaced g#### genes, unsafe mappings, transgenes) get NA
and are reported, never silently dropped.

Used by the pipeline on the gene annotation table, and usable standalone, e.g.:
  uv run python workflow/scripts/convert_ids.py --input markers.csv --id-column gene_ids \
      --version v6.1 --mapping master_mapping_v5_to_v6.csv --out markers_with_ensembl.csv
"""
from __future__ import annotations

import argparse
import json

import pandas as pd

from chlamy_ids import base_ids, load_mapping, read_table, v5_to_ensembl


def to_ensembl(ids: pd.Series, version: str, mapping: str = "", keep: str = "safe_to_automate") -> pd.Series:
    base = base_ids(ids, version)
    if version == "v5.5":
        return v5_to_ensembl(base).values
    if not mapping:
        raise SystemExit("v6.1 IDs need --mapping (master_mapping_v5_to_v6.csv)")
    safe = load_mapping(mapping, keep or None)
    safe["ensembl"] = v5_to_ensembl(safe["v5_gene_name"])
    # one v6 gene -> one Ensembl ID; if several v5 genes map to it, join them
    lookup = (safe.dropna(subset=["ensembl"])
                  .groupby("gffcomp_v6_gene_name")["ensembl"]
                  .agg(lambda s: "/".join(sorted(set(s)))))
    return base.map(lookup).values


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="CSV or TSV table")
    ap.add_argument("--id-column", default="gene_id")
    ap.add_argument("--version", required=True, choices=["v5.5", "v6.1"])
    ap.add_argument("--mapping", default="")
    ap.add_argument("--mapping-filter", default="safe_to_automate")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", default="")
    a = ap.parse_args()

    df = read_table(a.input)
    if a.id_column not in df.columns:
        raise SystemExit(f"Column '{a.id_column}' not in {a.input}. Columns: {list(df.columns)}")

    df["ensembl"] = to_ensembl(df[a.id_column], a.version, a.mapping, a.mapping_filter)
    n_ok = int(df["ensembl"].notna().sum())
    print(f"Ensembl ID found for {n_ok} / {len(df)} genes")
    missing = df.loc[df["ensembl"].isna(), a.id_column].head(10).tolist()
    if missing:
        print(f"  examples without Ensembl ID: {missing}")

    sep = "," if a.out.endswith(".csv") else "\t"
    df.to_csv(a.out, sep=sep, index=False)
    if a.stats:
        with open(a.stats, "w") as fh:
            json.dump({"n_genes": len(df), "n_ensembl": n_ok}, fh, indent=2)
    print("success")


if __name__ == "__main__":
    main()
