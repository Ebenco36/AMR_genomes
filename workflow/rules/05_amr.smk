# workflow/rules/05_amr.smk
"""
Run AMRFinderPlus on Prokka FAA files.
"""
from snakemake.io import expand
import sys, os
sys.path.insert(0, os.getcwd())

# -------------------------------------------------------------------
rule amrfinder_single:
    input:
        faa = "results/annotation/ecoli/{accession}/PROKKA_*.faa"
    output:
        tsv = "results/amr/ecoli/{accession}/amrfinder.tsv"
    params:
        organism = config["amr"]["organism"],
        plus = config["amr"]["plus_opts"],
        accession = "{accession}"
    threads: config["amr"]["threads"]
    run:
        from snakemake.shell import shell
        outdir = os.path.dirname(output.tsv)
        shell("mkdir -p {outdir}")
        shell("amrfinder --protein {input.faa} "
              "--organism {params.organism} "
              "{params.plus} "
              "--threads {threads} "
              "-o {output.tsv}")

# -------------------------------------------------------------------
def get_ecor72_amr_targets(wildcards):
    from workflow.scripts.utils import get_ecor72_accessions
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    accessions = get_ecor72_accessions(checkpoint_out)
    return expand("results/amr/ecoli/{acc}/amrfinder.tsv", acc=accessions)

rule amr_ecor72:
    input:
        get_ecor72_amr_targets
    output:
        touch("results/amr/ecoli/ecor72_amr.done")