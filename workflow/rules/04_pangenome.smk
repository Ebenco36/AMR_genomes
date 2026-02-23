# workflow/rules/04_pangenome.smk
"""
Pangenome analysis with Panaroo (ECOR72).
"""
import sys, os
sys.path.insert(0, os.getcwd())
from snakemake.io import expand

# -------------------------------------------------------------------
rule panaroo_ecor72:
    input:
        gffs = get_ecor72_annotation_targets
    output:
        gene_presence_absence = "results/pangenome/ecor72/gene_presence_absence.csv",
        core_alignment = "results/pangenome/ecor72/core_gene_alignment.aln",
        panaroo_dir = directory("results/pangenome/ecor72/panaroo_output")
    params:
        outdir = "results/pangenome/ecor72",
        mode = config["panaroo"]["mode"],
        core = config["panaroo"]["core_threshold"]
    threads: 8
    conda:
        "../../envs/panaroo.yaml"
    run:
        from snakemake.shell import shell
        gff_list = " ".join(input.gffs)
        shell("panaroo --input {gff_list} "
              "--outdir {params.outdir}/panaroo_output "
              "--mode {params.mode} "
              "--core_threshold {params.core} "
              "--clean-mode strict "
              "-t {threads} "
              "&& cp {params.outdir}/panaroo_output/gene_presence_absence.csv {output.gene_presence_absence} "
              "&& cp {params.outdir}/panaroo_output/core_gene_alignment.aln {output.core_alignment}")