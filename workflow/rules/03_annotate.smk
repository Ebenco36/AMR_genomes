# workflow/rules/03_annotate.smk
"""
Annotate assemblies with Prokka.
"""
import sys, os
sys.path.insert(0, os.getcwd())
from snakemake.io import expand

# -------------------------------------------------------------------
rule prokka_annotate:
    input:
        fasta = "data/genomes/ecoli/assemblies/{accession}.fna"
    output:
        gff = "results/annotation/ecoli/{accession}/PROKKA_*.gff",
        faa = "results/annotation/ecoli/{accession}/PROKKA_*.faa",
        ffn = "results/annotation/ecoli/{accession}/PROKKA_*.ffn",
        txt = "results/annotation/ecoli/{accession}/PROKKA_*.txt"
    params:
        accession = "{accession}",
        prefix = "PROKKA",
        outdir = "results/annotation/ecoli/{accession}"
    threads: 4
    run:
        from snakemake.shell import shell
        shell("prokka --outdir {params.outdir} "
              "--prefix {params.prefix} "
              "--cpus {threads} "
              "--kingdom Bacteria "
              "--genus Escherichia "
              "--species coli "
              "--strain {params.accession} "
              "--locustag {params.accession} "
              "--centre UPGF "
              "{input.fasta}")

# -------------------------------------------------------------------
def get_ecor72_annotation_targets(wildcards):
    from workflow.scripts.utils import get_ecor72_accessions
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    accessions = get_ecor72_accessions(checkpoint_out)
    return expand("results/annotation/ecoli/{acc}/PROKKA_*.gff", acc=accessions)

rule annotate_ecor72:
    input:
        get_ecor72_annotation_targets
    output:
        touch("results/annotation/ecoli/ecor72_annotated.done")