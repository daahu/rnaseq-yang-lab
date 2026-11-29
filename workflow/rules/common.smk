import json
import sys
import math
import os
import re
from pathlib import Path

import pandas as pd
import yaml

REPO = Path(workflow.basedir).parent.resolve()
OUT = str(Path(config.get("outdir", "results")).resolve())
ENTRY = config["entry"]
assert ENTRY in ("counts", "bam", "fastq"), f"entry must be counts|bam|fastq, got {ENTRY}"

SS_RAW = config["inputs"]["samplesheet"]
SS = f"{OUT}/samplesheet.validated.tsv"
_ss = pd.read_csv(SS_RAW, sep="\t", dtype=str).fillna("")
SAMPLES = _ss["sample"].tolist()
_ss_idx = _ss.set_index("sample")
CONTRASTS = [c["name"] for c in config["deg"].get("contrasts", [])]
ENRICH = bool(config.get("enrichment", {}).get("enabled", False))
PROC = config.get("processing", {})
PAIRED = bool(PROC.get("paired", False))
UMI = bool(PROC.get("umi", {}).get("enabled", False))
THREADS = int(PROC.get("threads", 4))
GEN = config["genome"]
PY = sys.executable


def sample_col(s, col):
    return _ss_idx.loc[s, col] if col in _ss_idx.columns else ""


def nonempty(*paths):
    return [p for p in paths if p]


def tool_prefix():
    """Prefix for command-line tools: run them in the lab Docker image, or locally."""
    t = config.get("tools", {})
    if t.get("runner", "docker") == "local":
        return ""
    mounts = {str(REPO), OUT} | set(t.get("docker_mounts", []))
    candidates = [GEN.get(k, "") for k in ("fasta", "gtf", "star_index", "transgene_fasta", "transgene_gtf")]
    candidates += _ss.get("file", pd.Series(dtype=str)).tolist() + _ss.get("file2", pd.Series(dtype=str)).tolist()
    for p in candidates:
        if p:
            mounts.add(str(Path(p).resolve().parent))
    vols = " ".join(f"-v '{m}':'{m}'" for m in sorted(mounts))
    return f"docker run --rm -u $(id -u):$(id -g) {vols} -w '{REPO}' {t.get('image', 'rnaseq-tools:latest')}"


TOOL = tool_prefix()


def final_outputs():
    outs = [
        f"{OUT}/report/{report_name()}",
        f"{OUT}/deseq/summary.tsv",
    ]
    if ENTRY in ("bam", "fastq"):
        outs.append(f"{OUT}/qc/multiqc_report.html")
    return outs


def report_name():
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", config["project"].get("name", "project"))
    return f"{name}_report.html"


# -----------------------------------------------------------------------------
# Resolved config (single source of truth for the R scripts + provenance)
# -----------------------------------------------------------------------------
rule dump_config:
    output:
        f"{OUT}/config.used.yaml",
    params:
        cfg=json.dumps(config, sort_keys=True, default=str),
    run:
        cfg = json.loads(params.cfg)
        cfg["outdir"] = OUT
        # make every file path absolute (R scripts and Quarto run from analysis/)
        path_keys = {
            "inputs": ["samplesheet", "counts_matrix"],
            "genome": ["fasta", "gtf", "star_index", "transgene_fasta", "transgene_gtf"],
            "annotation": ["gene_name_file", "v5_to_v6_mapping"],
            "enrichment": ["go_term2gene"],
        }
        for sec, keys in path_keys.items():
            for k in keys:
                v = cfg.get(sec, {}).get(k)
                if v:
                    cfg[sec][k] = str(Path(v).resolve())
        cfg["repo"] = str(REPO)
        Path(output[0]).parent.mkdir(parents=True, exist_ok=True)
        with open(output[0], "w") as fh:
            yaml.safe_dump(cfg, fh, sort_keys=False)


rule validate_samplesheet:
    input:
        ss=SS_RAW,
        cfg=f"{OUT}/config.used.yaml",
    output:
        SS,
    log:
        f"{OUT}/logs/validate_samplesheet.log",
    shell:
        "{PY} {REPO}/workflow/scripts/validate_samplesheet.py --config {input.cfg} "
        "--samplesheet {input.ss} --out {output} 2>&1 | tee {log}"
