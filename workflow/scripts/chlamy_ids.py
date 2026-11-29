"""Shared Chlamydomonas gene-ID helpers (v5.5 / v6.1 / Ensembl Plants)."""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

V5_RE = r"^Cre(\d+)\.g(\d+)$"
ENSEMBL_REPL = r"CHLRE_\1g\2v5"  # Cre01.g000050 -> CHLRE_01g000050v5
ENSEMBL_RE = r"^CHLRE_(\d+)g(\d+)v5$"  # and back


def base_id(gene_id: str, version: str) -> str:
    """Strip transcript/version suffixes so IDs match the mapping tables.

    v6.1: Cre01.g000050_4532.v6.1 / Cre01.g000050_4532.1 -> Cre01.g000050
    v5.5: Cre01.g000050.t1.2 / Cre01.g000050.v5.5        -> Cre01.g000050
    v5.5: CHLRE_01g000050v5 (Ensembl Plants / Plasmidsaurus) -> Cre01.g000050
    """
    gid = str(gene_id)
    if version.startswith("v6"):
        return gid.split("_")[0]
    m = re.match(ENSEMBL_RE, gid)
    if m:
        return f"Cre{m.group(1)}.g{m.group(2)}"
    gid = re.sub(r"\.v5\.5$", "", gid)
    gid = re.sub(r"\.t\d+(\.\d+)?$", "", gid)
    return gid


def base_ids(ids: pd.Series, version: str) -> pd.Series:
    return ids.astype(str).map(lambda g: base_id(g, version))


def v5_to_ensembl(v5_ids: pd.Series) -> pd.Series:
    """Cre01.g000050 -> CHLRE_01g000050v5. Non-matching IDs (e.g. g12345) -> NaN."""
    s = v5_ids.astype("string")
    out = s.str.replace(V5_RE, ENSEMBL_REPL, regex=True)
    return out.where(s.str.match(V5_RE), pd.NA)


def read_table(path: str | Path) -> pd.DataFrame:
    path = str(path)
    sep = "," if path.endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, dtype=str)


def load_mapping(path: str | Path, keep: str | None = "safe_to_automate") -> pd.DataFrame:
    """Load the v5 <-> v6 master mapping, keeping only rows safe for automation."""
    m = read_table(path)
    required = {"v5_gene_name", "gffcomp_v6_gene_name", "final_annotation"}
    missing = required - set(m.columns)
    if missing:
        raise SystemExit(f"Mapping file {path} is missing columns: {sorted(missing)}")
    if keep:
        m = m[m["final_annotation"] == keep].copy()
    return m.dropna(subset=["v5_gene_name", "gffcomp_v6_gene_name"])


def join_unique(s: pd.Series) -> str | None:
    vals = sorted(set(v for v in s.dropna() if str(v) != ""))
    return "/".join(vals) if vals else None
