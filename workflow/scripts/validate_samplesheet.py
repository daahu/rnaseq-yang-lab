#!/usr/bin/env python3
"""Validate the samplesheet against the config and write a cleaned copy.

Required columns: sample, strain, treatment, replicate (+ file for entries bam / fastq).
'sample' must be the sample ID as delivered: for a Plasmidsaurus matrix e.g. LSXZB2_1 (the
LSXZB2_1_count column is used).
Optional 'time' column (e.g. 0h, 24h, 48h) for time courses.
Optional 'display_name' column (also accepted: display, label, "display name"): label used in
plots (empty = sample); data files keep 'sample'.
Extra columns (batch, date, ...) are kept and can be used in the design formula.
Adds 'group' = strain_treatment (+ _time when a time column is present).
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

REQUIRED = ["sample", "strain", "treatment", "replicate"]
DISPLAY_ALIASES = {"display_name", "display", "displayname", "display_names", "label", "plot_label", "plot_name"}


def norm_col(c: str) -> str:
    """Header -> lowercase snake_case: 'Display name' -> 'display_name'."""
    return re.sub(r"[\s\-]+", "_", c.strip()).lower()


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
    # utf-8-sig drops an Excel BOM; strip() removes stray spaces and \r from Excel/Windows line endings
    ss = pd.read_csv(a.samplesheet, sep="\t", dtype=str, encoding="utf-8-sig").fillna("")
    ss.columns = [norm_col(c) for c in ss.columns]
    ss = ss.rename(columns={c: "display_name" for c in ss.columns if c in DISPLAY_ALIASES})
    if ss.columns.duplicated().any():
        fail([f"duplicated column names (after normalising): {sorted(set(ss.columns[ss.columns.duplicated()]))}"])
    ss = ss.apply(lambda col: col.str.strip())
    ss = ss[~(ss == "").all(axis=1)].reset_index(drop=True)   # blank lines at the end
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

    if "display_name" in ss.columns:
        ss["display_name"] = ss["display_name"].str.strip()
        ss.loc[ss["display_name"] == "", "display_name"] = ss["sample"]
        dup_dn = sorted(set(ss["display_name"][ss["display_name"].duplicated()]))
        if dup_dn:
            errors.append(f"duplicated display_name values (must be unique): {dup_dn}")
        print("display names used in plots: " + ", ".join(f"{s} -> {d}" for s, d in zip(ss["sample"], ss["display_name"])))
    else:
        print("no display_name column: plots use the 'sample' IDs")

    if "file" not in ss.columns:
        ss["file"] = ""
    # the matrix column of each sample comes from 'sample' (LSXZB2_1 -> LSXZB2_1_count).
    # A 'counts_column' left in an older samplesheet is ignored, so placeholder values cannot break the run.
    if "counts_column" in ss.columns:
        print("NOTE: 'counts_column' in the samplesheet is ignored; matrix columns are taken from 'sample'")
    ss["counts_column"] = ss["sample"]   # internal only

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
    dropped = pd.DataFrame(columns=["sample", "reason"])
    matrix = cfg["inputs"].get("counts_matrix", "")
    if entry == "counts" and matrix:
        sep = "," if matrix.endswith(".csv") else "\t"
        header = set(pd.read_csv(matrix, sep=sep, nrows=0).columns)
        present = ss["counts_column"].map(lambda c: c in header or f"{c}_count" in header)
        if not present.any():
            looked_for = ss["counts_column"].tolist()
            fail([f"none of the samplesheet samples were found in {matrix}",
                  f"looked for: {looked_for}  ('sample' must be the delivered ID, e.g. LSXZB2_1 -> "
                  f"column LSXZB2_1_count; put readable names in 'display_name')",
                  f"matrix sample columns: {sorted(c for c in header if c.endswith('_count'))[:20]}"])
        if not present.all() and not cfg["inputs"].get("drop_missing_samples", True):
            fail([f"samples not in the count matrix: {ss.loc[~present, 'sample'].tolist()} "
                  f"(set inputs.drop_missing_samples: true to drop them)"])
        keep_cols = ["sample"] + (["display_name"] if "display_name" in ss.columns else [])
        dropped = ss.loc[~present, keep_cols].assign(
            reason="not in count matrix (failed Plasmidsaurus QC?)")
        for _, r in dropped.iterrows():
            print(f"WARNING: sample {r['sample']} not in the count matrix -> dropped",
                  file=sys.stderr)
        ss = ss[present].copy()
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    dropped.to_csv(Path(a.out).parent / "dropped_samples.tsv", sep="\t", index=False)

    ss["group"] = ss["strain"] + "_" + ss["treatment"]
    if "time" in ss.columns:
        empty_t = ss.loc[ss["time"].str.strip() == "", "sample"].tolist()
        if empty_t:
            errors.append(f"'time' column present but empty for samples: {empty_t}")
        ss["group"] = ss["group"] + "_" + ss["time"]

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
