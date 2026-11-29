# Entries "bam" and "fastq": reference prep, trimming, alignment, counting, QC.
# Every command-line tool runs through {TOOL} (Docker image or local PATH).

HAS_TG = bool(GEN.get("transgene_fasta") or GEN.get("transgene_gtf"))


# ---------------------------------------------------------------- reference --
rule ref_gtf:
    input:
        nonempty(GEN.get("gtf", ""), GEN.get("transgene_gtf", "")),
    output:
        f"{OUT}/reference/genes.gtf",
    shell:
        "cat {input} > {output}"


rule ref_fasta:
    input:
        nonempty(GEN.get("fasta", ""), GEN.get("transgene_fasta", "")),
    output:
        f"{OUT}/reference/genome.fa",
    shell:
        "cat {input} > {output}"


def star_index_dir():
    if GEN.get("star_index") and not HAS_TG:
        return GEN["star_index"]
    return f"{OUT}/reference/star_index"


def sa_nbases(fasta):
    # STAR recommendation: min(14, log2(genome_length)/2 - 1)  (~12 for Chlamydomonas, 111 Mb)
    size = max(os.path.getsize(fasta), 1) if os.path.exists(fasta) else 111_000_000
    return min(14, int(math.log2(size) / 2 - 1))


rule star_index:
    input:
        fa=f"{OUT}/reference/genome.fa",
        gtf=f"{OUT}/reference/genes.gtf",
    output:
        directory(f"{OUT}/reference/star_index"),
    threads: THREADS
    params:
        nb=lambda w, input: sa_nbases(input.fa),
    log:
        f"{OUT}/logs/star_index.log",
    shell:
        "mkdir -p {output} && {TOOL} STAR --runMode genomeGenerate --runThreadN {threads} "
        "--genomeDir {output} --genomeFastaFiles {input.fa} --sjdbGTFfile {input.gtf} "
        "--genomeSAindexNbases {params.nb} > {log} 2>&1"


# -------------------------------------------------------------------- reads --
def raw_fastq(w):
    r = [sample_col(w.sample, "file")]
    if PAIRED:
        r.append(sample_col(w.sample, "file2"))
    return r


rule umi_extract:  # single-end only; UMIs moved from the read into the read name
    input:
        raw_fastq,
    output:
        f"{OUT}/umi/{{sample}}.fastq.gz",
    params:
        pat=PROC.get("umi", {}).get("extract_pattern", "NNNNNNNNNN"),
    log:
        f"{OUT}/logs/umi_extract/{{sample}}.log",
    shell:
        "{TOOL} umi_tools extract --bc-pattern={params.pat} -I {input[0]} -S {output} > {log} 2>&1"


def fastp_input(w):
    return [f"{OUT}/umi/{w.sample}.fastq.gz"] if UMI else raw_fastq(w)


rule fastp:
    input:
        fastp_input,
    output:
        r1=f"{OUT}/fastp/{{sample}}_R1.fastq.gz",
        r2=f"{OUT}/fastp/{{sample}}_R2.fastq.gz" if PAIRED else [],
        json=f"{OUT}/fastp/{{sample}}.fastp.json",
        html=f"{OUT}/fastp/{{sample}}.fastp.html",
    threads: THREADS
    params:
        io=lambda w, input, output: (
            f"-i {input[0]} -I {input[1]} -o {output.r1} -O {output.r2}" if PAIRED
            else f"-i {input[0]} -o {output.r1}"
        ),
        extra=PROC.get("fastp_extra", ""),
    log:
        f"{OUT}/logs/fastp/{{sample}}.log",
    shell:
        "{TOOL} fastp {params.io} -w {threads} -j {output.json} -h {output.html} {params.extra} > {log} 2>&1"


rule star_align:
    input:
        r=lambda w: [f"{OUT}/fastp/{w.sample}_R1.fastq.gz"]
        + ([f"{OUT}/fastp/{w.sample}_R2.fastq.gz"] if PAIRED else []),
        idx=star_index_dir(),
    output:
        bam=f"{OUT}/star/{{sample}}.Aligned.sortedByCoord.out.bam",
        log=f"{OUT}/star/{{sample}}.Log.final.out",
    threads: THREADS
    params:
        prefix=f"{OUT}/star/{{sample}}.",
        extra=PROC.get("star_extra", ""),
    shell:
        "{TOOL} STAR --runThreadN {threads} --genomeDir {input.idx} --readFilesIn {input.r} "
        "--readFilesCommand zcat --outSAMtype BAM SortedByCoordinate "
        "--outFileNamePrefix {params.prefix} {params.extra}"


rule index_bam:
    input:
        "{path}.bam",
    output:
        "{path}.bam.bai",
    shell:
        "{TOOL} samtools index {input}"


rule umi_dedup:
    input:
        bam=f"{OUT}/star/{{sample}}.Aligned.sortedByCoord.out.bam",
        bai=f"{OUT}/star/{{sample}}.Aligned.sortedByCoord.out.bam.bai",
    output:
        f"{OUT}/dedup/{{sample}}.bam",
    log:
        f"{OUT}/logs/umi_dedup/{{sample}}.log",
    shell:
        "{TOOL} umi_tools dedup -I {input.bam} -S {output} > {log} 2>&1"


def bam_for(s):
    if ENTRY == "bam":
        return sample_col(s, "file")
    if UMI:
        return f"{OUT}/dedup/{s}.bam"
    return f"{OUT}/star/{s}.Aligned.sortedByCoord.out.bam"


# ---------------------------------------------------------------- counting --
rule featurecounts:
    input:
        bams=[bam_for(s) for s in SAMPLES],
        gtf=f"{OUT}/reference/genes.gtf",
        ss=SS,
    output:
        counts=f"{OUT}/counts/featurecounts.txt",
        summary=f"{OUT}/counts/featurecounts.txt.summary",
    threads: THREADS
    params:
        strand=PROC.get("strandedness", 1),
        paired="-p --countReadPairs" if PAIRED else "",
        extra=PROC.get("featurecounts_extra", "-t exon -g gene_id"),
    log:
        f"{OUT}/logs/featurecounts.log",
    shell:
        "{TOOL} featureCounts -T {threads} -s {params.strand} {params.paired} {params.extra} "
        "-a {input.gtf} -o {output.counts} {input.bams} > {log} 2>&1"


# ---------------------------------------------------------------------- QC --
rule samtools_stats:
    input:
        lambda w: bam_for(w.sample),
    output:
        stats=f"{OUT}/qc/samtools/{{sample}}.stats",
        flagstat=f"{OUT}/qc/samtools/{{sample}}.flagstat",
    shell:
        "{TOOL} samtools stats {input} > {output.stats} && "
        "{TOOL} samtools flagstat {input} > {output.flagstat}"


def multiqc_inputs(w):
    files = expand(f"{OUT}/qc/samtools/{{s}}.stats", s=SAMPLES)
    files += [f"{OUT}/counts/featurecounts.txt.summary"]
    if ENTRY == "fastq":
        files += expand(f"{OUT}/fastp/{{s}}.fastp.json", s=SAMPLES)
        files += expand(f"{OUT}/star/{{s}}.Log.final.out", s=SAMPLES)
    return files


rule multiqc:
    input:
        multiqc_inputs,
    output:
        f"{OUT}/qc/multiqc_report.html",
    log:
        f"{OUT}/logs/multiqc.log",
    shell:
        "{TOOL} multiqc --force -o {OUT}/qc -n multiqc_report.html {input} > {log} 2>&1"
