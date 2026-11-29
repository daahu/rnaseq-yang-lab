#!/usr/bin/env python3
"""Attach standardised gene names to the genes of a bulk count matrix.

Bulk adaptation of the lab's single-cell AnnData helper:
  * names come from the v6.1 geneName file (transcript_id <tab> gene_name, no header)
  * one name per gene; if transcripts of a gene carry different names they are joined by "/"
  * v5.5 data are first translated to v6.1 IDs through the master mapping
    (only rows with final_annotation == mapping_filter, default "safe_to_automate")
  * genes without a name keep their ID (as Cre01.g000050), so every gene has a readable label
  * gene_label = gene_name, plus "(ID)" when several genes share a name (unambiguous plot labels)

Output TSV columns: gene_id, base_id, v6_id, gene_name, gene_label, has_name
"""
from __future__ import annotations

import argparse
import json
import sys

import pandas as pd

from chlamy_ids import base_ids, join_unique, load_mapping


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True, help="counts.tsv (first column gene_id)")
    ap.add_argument("--version", required=True, choices=["v5.5", "v6.1"])
    ap.add_argument("--name-file", default="", help="v6.1 geneName file")
    ap.add_argument("--mapping", default="", help="master_mapping_v5_to_v6.csv (needed for v5.5)")
    ap.add_argument("--mapping-filter", default="safe_to_automate")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", default="", help="optional JSON with naming statistics")
    a = ap.parse_args()

    genes = pd.read_csv(a.counts, sep="\t", usecols=[0], dtype=str).iloc[:, 0]
    ann = pd.DataFrame({"gene_id": genes})
    ann["base_id"] = base_ids(ann["gene_id"], a.version).values

    # ---- v6.1 ID for every gene -------------------------------------------------
    if a.version == "v6.1":
        ann["v6_id"] = ann["base_id"]
    elif a.mapping:
        m = load_mapping(a.mapping, a.mapping_filter or None)
        v5_to_v6 = m.groupby("v5_gene_name")["gffcomp_v6_gene_name"].agg(join_unique)
        ann["v6_id"] = ann["base_id"].map(v5_to_v6)
    else:
        print("WARNING: genome v5.5 but no v5->v6 mapping given; gene names cannot be attached.",
              file=sys.stderr)
        ann["v6_id"] = pd.NA

    # ---- names --------------------------------------------------------------------
    if a.name_file:
        ref = pd.read_csv(a.name_file, sep="\t", header=None, usecols=[0, 1],
                          names=["transcript_id", "gene_name"], dtype=str)
        ref["base_id"] = ref["transcript_id"].str.split("_").str[0]  # Cre01.g000050_4532.1 -> Cre01.g000050
        name_map = ref.groupby("base_id")["gene_name"].agg(join_unique)

        def lookup(v6: object) -> object:
            if pd.isna(v6):
                return pd.NA
            # a v5 gene can map to several v6 genes ("A/B"): collect all their names
            names = [name_map.get(x) for x in str(v6).split("/")]
            return join_unique(pd.Series(names, dtype=object)) or pd.NA

        ann["gene_name"] = ann["v6_id"].map(lookup)
    else:
        print("WARNING: no gene-name file given; gene_name = gene_id.", file=sys.stderr)
        ann["gene_name"] = pd.NA

    ann["has_name"] = ann["gene_name"].notna()
    n_named = int(ann["has_name"].sum())
    print(f"gene_name found for {n_named} / {len(ann)} genes")

    ann["gene_name"] = ann["gene_name"].fillna(ann["base_id"])
    shared = ann["gene_name"].duplicated(keep=False)
    ann["gene_label"] = ann["gene_name"].where(~shared, ann["gene_name"] + " (" + ann["base_id"] + ")")

    ann.to_csv(a.out, sep="\t", index=False)
    if a.stats:
        with open(a.stats, "w") as fh:
            json.dump({"n_genes": len(ann), "n_named": n_named,
                       "n_v6_mapped": int(ann["v6_id"].notna().sum()),
                       "genome_version": a.version}, fh, indent=2)


if __name__ == "__main__":
    main()
