# workflow/rules/01_download.smk
"""
Download assemblies using NCBI Datasets CLI.
Uses checkpoint to get accession list.
"""
import sys, os
sys.path.insert(0, os.getcwd())
from snakemake.io import expand

# -------------------------------------------------------------------
rule download_assembly:
    """Download a single assembly."""
    output:
        fasta = "data/genomes/ecoli/assemblies/{accession}.fna"
    params:
        accession = "{accession}",
        retries = config["download"]["retries"],
        delay = config["download"]["delay"]
    run:
        from snakemake.shell import shell
        acc = params.accession
        out = output.fasta
        shell("ncbi-datasets-cli download genome accession {acc} "
              "--include genome --filename {out}.zip")
        shell("unzip -p {out}.zip ncbi_dataset/data/{acc}/{acc}*.fna > {out}")
        shell("rm {out}.zip")

# -------------------------------------------------------------------
def get_ecor72_assembly_targets(wildcards):
    """Input function: wait for checkpoint, return list of FASTA files."""
    from workflow.scripts.utils import get_ecor72_accessions
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    accessions = get_ecor72_accessions(checkpoint_out)
    return expand("data/genomes/ecoli/assemblies/{acc}.fna", acc=accessions)

rule download_ecor72_assemblies:
    """Aggregate rule: download all ECOR72 assemblies."""
    input:
        get_ecor72_assembly_targets
    output:
        touch("data/genomes/ecoli/ecor72_download.done")