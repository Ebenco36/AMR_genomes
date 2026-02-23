# workflow/rules/06_variants.smk
"""
Read‑based variant calling against E. coli K‑12 MG1655.
Per‑sample VCFs, merged VCF, and core SNP alignment using snp-sites.
"""
from snakemake.io import expand
import pandas as pd
import sys, os
sys.path.insert(0, os.getcwd())

# -------------------------------------------------------------------
# Reference genome (idempotent download)
rule download_reference:
    output:
        fasta = "data/genomes/ecoli/reference/NC_000913.3.fna"
    run:
        from snakemake.shell import shell
        shell("mkdir -p data/genomes/ecoli/reference")
        if not os.path.exists(output.fasta):
            shell("ncbi-datasets-cli download genome accession NC_000913.3 "
                  "--include genome --filename tmp_ref.zip")
            shell("unzip -p tmp_ref.zip ncbi_dataset/data/NC_000913.3/NC_000913.3.fna > {output.fasta}")
            shell("rm tmp_ref.zip")

rule index_reference:
    input:
        fasta = "data/genomes/ecoli/reference/NC_000913.3.fna"
    output:
        bwa_pac = "data/genomes/ecoli/reference/NC_000913.3.fna.pac",
        fai = "data/genomes/ecoli/reference/NC_000913.3.fna.fai"
    run:
        from snakemake.shell import shell
        shell("bwa-mem2 index {input.fasta}")
        shell("samtools faidx {input.fasta}")

# -------------------------------------------------------------------
# Per‑sample rules
def get_sra_for_sample(wildcards):
    """Retrieve SRA accession from checkpoint sample sheet."""
    from workflow.scripts.utils import get_ecor72_samples
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    df = get_ecor72_samples(checkpoint_out, columns=["sample_id", "sra_accession"])
    df = df.set_index("sample_id")
    return df.loc[wildcards.sample_id, "sra_accession"]

rule download_fastq:
    output:
        r1 = "data/reads/ecoli/{sample_id}/{sample_id}_1.fastq.gz",
        r2 = "data/reads/ecoli/{sample_id}/{sample_id}_2.fastq.gz"
    params:
        sra = get_sra_for_sample
    threads: 4
    run:
        from snakemake.shell import shell
        outdir = os.path.dirname(output.r1)
        shell("mkdir -p {outdir}")
        sra_acc = params.sra
        shell("fasterq-dump --split-files --outdir {outdir} --threads {threads} {sra_acc}")
        shell("pigz {outdir}/{sra_acc}_1.fastq")
        shell("pigz {outdir}/{sra_acc}_2.fastq")
        shell("mv {outdir}/{sra_acc}_1.fastq.gz {output.r1}")
        shell("mv {outdir}/{sra_acc}_2.fastq.gz {output.r2}")

rule align_bwa:
    input:
        r1 = "data/reads/ecoli/{sample_id}/{sample_id}_1.fastq.gz",
        r2 = "data/reads/ecoli/{sample_id}/{sample_id}_2.fastq.gz",
        ref = "data/genomes/ecoli/reference/NC_000913.3.fna",
        idx = rules.index_reference.output
    output:
        bam = "results/variants/ecoli/{sample_id}/aligned.bam"
    params:
        sample = "{sample_id}"
    threads: 8
    run:
        from snakemake.shell import shell
        outdir = os.path.dirname(output.bam)
        shell("mkdir -p {outdir}")
        shell("bwa-mem2 mem -t {threads} -R '@RG\\tID:{params.sample}\\tSM:{params.sample}' "
              "{input.ref} {input.r1} {input.r2} | "
              "samtools sort -@ {threads} -o {output.bam} -")
        shell("samtools index {output.bam}")

rule call_variants:
    input:
        bam = "results/variants/ecoli/{sample_id}/aligned.bam",
        ref = "data/genomes/ecoli/reference/NC_000913.3.fna",
        ref_fai = rules.index_reference.output[1]
    output:
        vcf = "results/variants/ecoli/{sample_id}/raw_variants.vcf.gz"
    params:
        sample = "{sample_id}"
    threads: 4
    run:
        from snakemake.shell import shell
        outdir = os.path.dirname(output.vcf)
        shell("bcftools mpileup -f {input.ref} --threads {threads} {input.bam} | "
              "bcftools call --threads {threads} -mv -Oz -o {output.vcf}")
        shell("bcftools index {output.vcf}")

# -------------------------------------------------------------------
# Aggregation
def get_ecor72_variant_targets(wildcards):
    from workflow.scripts.utils import get_ecor72_samples_with_sra
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    samples = get_ecor72_samples_with_sra(checkpoint_out)
    return expand("results/variants/ecoli/{sample}/raw_variants.vcf.gz", sample=samples)

rule merge_vcfs:
    input:
        vcfs = get_ecor72_variant_targets
    output:
        merged = "results/variants/ecoli/merged/ecor72_merged.vcf.gz"
    threads: 4
    run:
        from snakemake.shell import shell
        shell("mkdir -p results/variants/ecoli/merged")
        shell("bcftools merge --threads {threads} -Oz -o {output.merged} {input.vcfs}")
        shell("bcftools index {output.merged}")

rule core_snp_alignment:
    """Generate core SNP alignment using snp-sites."""
    input:
        vcf = "results/variants/ecoli/merged/ecor72_merged.vcf.gz"
    output:
        aln = "results/variants/ecoli/merged/core_snps.fasta"
    run:
        from snakemake.shell import shell
        shell("snp-sites -c -o {output.aln} {input.vcf}")

# -------------------------------------------------------------------
rule variants_ecor72:
    input:
        get_ecor72_variant_targets
    output:
        touch("results/variants/ecoli/ecor72_variants.done")