# Count matrix (all entries converge here) + gene names + Ensembl IDs

ANN = config.get("annotation", {})


def counts_inputs(w):
    if ENTRY == "counts":
        m = config["inputs"].get("counts_matrix", "")
        return {"ss": SS, "src": m} if m else {"ss": SS, "src": [sample_col(s, "file") for s in SAMPLES]}
    return {"ss": SS, "src": f"{OUT}/counts/featurecounts.txt"}


def counts_args():
    if ENTRY == "counts":
        m = config["inputs"].get("counts_matrix", "")
        if m:
            idc = config["inputs"].get("counts_id_column", "")
            return f"--mode matrix --matrix {m}" + (f" --id-column '{idc}'" if idc else "")
        return "--mode per-sample"
    return f"--mode featurecounts --matrix {OUT}/counts/featurecounts.txt"


rule build_counts:
    input:
        unpack(counts_inputs),
    output:
        f"{OUT}/counts/counts.tsv",
    params:
        args=counts_args(),
    log:
        f"{OUT}/logs/build_counts.log",
    shell:
        "{PY} {REPO}/workflow/scripts/build_counts.py --samplesheet {input.ss} {params.args} "
        "--out {output} 2>&1 | tee {log}"


rule gene_names:
    input:
        counts=f"{OUT}/counts/counts.tsv",
        extra=nonempty(ANN.get("gene_name_file", ""), ANN.get("v5_to_v6_mapping", "")),
    output:
        tsv=f"{OUT}/annotation/gene_names.tsv",
        stats=f"{OUT}/annotation/gene_names.stats.json",
    params:
        ver=GEN["version"],
        names=f"--name-file '{ANN['gene_name_file']}'" if ANN.get("gene_name_file") else "",
        mapping=f"--mapping '{ANN['v5_to_v6_mapping']}'" if ANN.get("v5_to_v6_mapping") else "",
        filt=ANN.get("mapping_filter", "safe_to_automate"),
    log:
        f"{OUT}/logs/gene_names.log",
    shell:
        "{PY} {REPO}/workflow/scripts/annotate_gene_names.py --counts {input.counts} "
        "--version {params.ver} {params.names} {params.mapping} --mapping-filter '{params.filt}' "
        "--out {output.tsv} --stats {output.stats} 2>&1 | tee {log}"


rule ensembl_ids:
    input:
        tsv=f"{OUT}/annotation/gene_names.tsv",
        extra=nonempty(ANN.get("v5_to_v6_mapping", "")),
    output:
        tsv=f"{OUT}/annotation/gene_annotation.tsv",
        stats=f"{OUT}/annotation/ensembl.stats.json",
    params:
        ver=GEN["version"],
        mapping=f"--mapping '{ANN['v5_to_v6_mapping']}'" if ANN.get("v5_to_v6_mapping") else "",
        filt=ANN.get("mapping_filter", "safe_to_automate"),
    log:
        f"{OUT}/logs/ensembl_ids.log",
    run:
        # v6.1 without a mapping file cannot be converted -> keep going with an empty column
        if GEN["version"] == "v6.1" and not ANN.get("v5_to_v6_mapping"):
            df = pd.read_csv(input.tsv, sep="\t", dtype=str)
            df["ensembl"] = pd.NA
            df.to_csv(output.tsv, sep="\t", index=False)
            json.dump({"n_genes": len(df), "n_ensembl": 0}, open(output.stats, "w"))
        else:
            shell(
                "{PY} {REPO}/workflow/scripts/convert_ids.py --input {input.tsv} --id-column gene_id "
                "--version {params.ver} {params.mapping} --mapping-filter '{params.filt}' "
                "--out {output.tsv} --stats {output.stats} 2>&1 | tee {log}"
            )
