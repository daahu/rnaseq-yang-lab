#!/usr/bin/env python3
"""Pre-fill a samplesheet from a Plasmidsaurus delivery (BAM/FASTQ folder or count matrix).

Fills 'sample', 'file' / 'counts_column'; strain, treatment and replicate are left
EMPTY on purpose (our naming is not standardised) - fill them in by hand.

Plasmidsaurus names files <ORDERCODE>_<n>_<SAMPLE>...; --strip-order removes that prefix
from the sample label, e.g. JPY6QT_1_Mon-Clo__cyt__col.1-1.bam -> Mon-Clo__cyt__col.1-1

  uv run python workflow/scripts/prefill_samplesheet.py --dir /path/to/delivery --ext .bam \
      --strip-order --out config/samplesheet.tsv
  uv run python workflow/scripts/prefill_samplesheet.py --matrix counts.tsv --out config/samplesheet.tsv
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

ORDER_PREFIX = re.compile(r"^[A-Z0-9]{4,8}_\d+_")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", help="folder with BAM / FASTQ / per-sample count files")
    ap.add_argument("--ext", default=".bam", help=".bam | .fastq.gz | .txt ...")
    ap.add_argument("--matrix", help="count matrix; sample columns = '<ID>_count' columns if present, "
                                     "else all but the first")
    ap.add_argument("--strip-order", action="store_true", help="drop the <ORDER>_<n>_ prefix")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rows = []
    if a.matrix:
        sep = "," if a.matrix.endswith(".csv") else "\t"
        cols = list(pd.read_csv(a.matrix, sep=sep, nrows=0).columns)
        count_cols = [c[: -len("_count")] for c in cols if c.endswith("_count")]
        cols = count_cols or cols[1:]   # Plasmidsaurus unified matrix: <ID>_count / <ID>_cpm pairs
        for c in cols:
            stripped = ORDER_PREFIX.sub("", c) if a.strip_order else c
            label = stripped or c          # LSXZB2_1 has nothing after the prefix -> keep it
            rows.append({"sample": label, "file": "", "counts_column": c})
    elif a.dir:
        for f in sorted(Path(a.dir).glob(f"*{a.ext}")):
            stem = f.name[: -len(a.ext)]
            label = ORDER_PREFIX.sub("", stem) if a.strip_order else stem
            rows.append({"sample": label, "file": str(f.resolve()), "counts_column": label})
    else:
        ap.error("give --dir or --matrix")

    df = pd.DataFrame(rows)
    for c in ["strain", "treatment", "replicate"]:
        df[c] = ""
    df = df[["sample", "strain", "treatment", "replicate", "file", "counts_column"]]
    df.to_csv(a.out, sep="\t", index=False)
    print(f"wrote {len(df)} samples to {a.out} - now fill strain / treatment / replicate")


if __name__ == "__main__":
    main()
