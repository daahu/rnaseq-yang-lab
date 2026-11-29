#!/usr/bin/env python3
"""Validate the samplesheet against the config and write a cleaned copy.

Required columns: sample, strain, treatment, replicate (+ file and/or counts_column).
Extra columns (batch, date, ...) are kept and can be used in the design formula.
Adds 'group' = strain_treatment.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

REQUIRED = ["sample", "strain", "treatment", "replicate"]


def fail(msgs: list[str]) -> None:
    print("\nSAMPLESHEET / CONFIG ERRORS:", file=sys.stderr)
    for m in msgs:
        print(f"  - {m}", file=sys.stderr)
    sys.exit(1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cfg = yaml.safe_load(open(a.config))
    entry = cfg["entry"]
    ss = pd.read_csv(a.samplesheet, sep="\t", dtype=str).fillna("")
    ss.columns = [c.strip() for c in ss.columns]
    errors: list[str] = []

    for c in REQUIRED:
        if c not in ss.columns:
            errors.append(f"missing column '{c}'")
    if errors:
        fail(errors)

    for c in REQUIRED:
        empty = ss.loc[ss[c].str.strip() == "", "sample"].tolist()
        if empty:
            errors.append(f"empty '{c}' for samples: {empty or '(row without sample)'}")
    dup = ss["sample"][ss["sample"].duplicated()].tolist()
    if dup:
        errors.append(f"duplicated sample names: {dup}")

    if "file" not in ss.columns:
        ss["file"] = ""
    if "counts_column" not in ss.columns:
        ss["counts_column"] = ""
    ss.loc[ss["counts_column"] == "", "counts_column"] = ss["sample"]

    needs_file = entry in ("bam", "fastq") or (entry == "counts" and not cfg["inputs"].get("counts_matrix"))
    if needs_file:
        for _, r in ss.iterrows():
            files = [r["file"]] + ([r["file2"]] if "file2" in ss.columns and r.get("file2") else [])
            for f in files:
                if not f:
                    errors.append(f"sample {r['sample']}: 'file' is empty (entry: {entry})")
                elif not Path(f).exists():
                    errors.append(f"sample {r['sample']}: file not found: {f}")

    # Plasmidsaurus matrices only contain samples that passed their QC: drop the others (reported)
    dropped = pd.DataFrame(columns=["sample", "counts_column", "reason"])
    matrix = cfg["inputs"].get("counts_matrix", "")
    if entry == "counts" and matrix:
        sep = "," if matrix.endswith(".csv") else "\t"
        header = set(pd.read_csv(matrix, sep=sep, nrows=0).columns)
        present = ss["counts_column"].map(lambda c: c in header or f"{c}_count" in header)
        if not present.any():
            fail([f"no samplesheet counts_column found in {matrix}. Matrix columns: {sorted(header)[:12]} ..."])
        if not present.all() and not cfg["inputs"].get("drop_missing_samples", True):
            fail([f"samples not in the count matrix: {ss.loc[~present, 'sample'].tolist()} "
                  f"(set inputs.drop_missing_samples: true to drop them)"])
        dropped = ss.loc[~present, ["sample", "counts_column"]].assign(
            reason="not in count matrix (failed Plasmidsaurus QC?)")
        for _, r in dropped.iterrows():
            print(f"WARNING: sample {r['sample']} ({r['counts_column']}) not in the count matrix -> dropped",
                  file=sys.stderr)
        ss = ss[present].copy()
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    dropped.to_csv(Path(a.out).parent / "dropped_samples.tsv", sep="\t", index=False)

    ss["group"] = ss["strain"] + "_" + ss["treatment"]

    # ---- design & contrasts -------------------------------------------------------
    design_vars = re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", cfg["deg"]["design"].replace("~", " "))
    for v in design_vars:
        if v not in ss.columns:
            errors.append(f"design variable '{v}' is not a samplesheet column")
        elif ss[v].nunique() < 2:
            errors.append(f"design variable '{v}' has a single level ({ss[v].iloc[0]}); "
                          f"remove it from deg.design")
    for c in cfg["deg"].get("contrasts", []):
        v = c["variable"]
        if v not in ss.columns:
            errors.append(f"contrast '{c['name']}': variable '{v}' not in samplesheet")
            continue
        if v not in design_vars:
            errors.append(f"contrast '{c['name']}': variable '{v}' is not in deg.design")
        for lvl in (c["test"], c["reference"]):
            if str(lvl) not in set(ss[v]):
                errors.append(f"contrast '{c['name']}': level '{lvl}' not found in column '{v}' "
                              f"(levels: {sorted(set(ss[v]))})")
    if errors:
        fail(errors)

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    ss.to_csv(a.out, sep="\t", index=False)
    print(f"samplesheet OK: {len(ss)} samples, groups: {sorted(ss['group'].unique())}")


if __name__ == "__main__":
    main()
