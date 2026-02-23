# workflow/rules/07_features.smk
"""
Build ML‑ready feature table using FeatureBuilder class.
"""
import sys, os
sys.path.insert(0, os.getcwd())
from snakemake.io import expand

# -------------------------------------------------------------------
def get_ecor72_amr_targets(wildcards):
    """Re‑use from 05_amr.smk (import would be better, but Snakemake doesn't support cross‑file easily).
       We define it here for simplicity."""
    from workflow.scripts.utils import get_ecor72_accessions
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    accessions = get_ecor72_accessions(checkpoint_out)
    return expand("results/amr/ecoli/{acc}/amrfinder.tsv", acc=accessions)

# -------------------------------------------------------------------
rule build_ecor72_features:
    input:
        pan_gene_pa = "results/pangenome/ecor72/gene_presence_absence.csv",
        amr_results = get_ecor72_amr_targets
    output:
        parquet = config["feature_table"]["output"]
    script:
        "../scripts/FeatureBuilder.py"