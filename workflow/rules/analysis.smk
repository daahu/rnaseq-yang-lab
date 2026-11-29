# DESeq2, enrichment and the Quarto report (R project lives in analysis/, managed by renv)

import hashlib

RDIR = f"{REPO}/analysis"


rule deseq2:
    input:
        cfg=f"{OUT}/config.used.yaml",
        ss=SS,
        counts=f"{OUT}/counts/counts.tsv",
        ann=f"{OUT}/annotation/gene_annotation.tsv",
        fc=[f"{OUT}/counts/featurecounts.txt.summary"] if ENTRY in ("bam", "fastq") else [],
    output:
        dds=f"{OUT}/deseq/dds.rds",
        summary=f"{OUT}/deseq/summary.tsv",
        qc=f"{OUT}/deseq/qc_metrics.tsv",
        deg=expand(f"{OUT}/deseq/deg/{{c}}.tsv", c=CONTRASTS),
    log:
        f"{OUT}/logs/deseq2.log",
    shell:
        "cd {RDIR} && Rscript R/run_deseq.R --config {input.cfg} > {log} 2>&1"


rule enrichment:
    input:
        cfg=f"{OUT}/config.used.yaml",
        deg=expand(f"{OUT}/deseq/deg/{{c}}.tsv", c=CONTRASTS),
        go=nonempty(config.get("enrichment", {}).get("go_term2gene", "")),
    output:
        f"{OUT}/enrichment/summary.tsv",
    log:
        f"{OUT}/logs/enrichment.log",
    shell:
        "cd {RDIR} && Rscript R/run_enrichment.R --config {input.cfg} > {log} 2>&1"


rule report:
    input:
        cfg=f"{OUT}/config.used.yaml",
        dds=f"{OUT}/deseq/dds.rds",
        summary=f"{OUT}/deseq/summary.tsv",
        enrich=[f"{OUT}/enrichment/summary.tsv"] if ENRICH else [],
        qmd=f"{RDIR}/report.qmd",
        child=[f"{RDIR}/{x}" for x in ("_contrast.qmd", "_enrichment.qmd", "_enrich_contrast.qmd", "_transgene.qmd", "R/plots.R", "R/utils.R")],
    output:
        f"{OUT}/report/{report_name()}",
    params:
        tmp=f"report_{hashlib.md5(OUT.encode()).hexdigest()[:8]}.html",
    log:
        f"{OUT}/logs/report.log",
    shell:
        "cd {RDIR} && quarto render report.qmd -P config:{input.cfg} --output {params.tmp} > {log} 2>&1 "
        "&& mkdir -p $(dirname {output}) && mv {params.tmp} {output}"
