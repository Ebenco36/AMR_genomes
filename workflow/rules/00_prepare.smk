# workflow/rules/00_prepare.smk
"""
Prepare sample sheets. All downstream rules use checkpoints.
"""
import sys, os
sys.path.insert(0, os.getcwd())
import pandas as pd
import os

configfile: "config/config.yaml"

# -------------------------------------------------------------------
# Full E. coli sample sheet (script‑based)
rule prepare_ecoli_all:
    output:
        samples = config["samples"]["ecoli_all"]
    params:
        metadata = config["metadata"],
        species = config["datasets"]["ecoli"]["species_filter"]
    script:
        "../scripts/parquet_to_samples.py"

# -------------------------------------------------------------------
# ECOR72 sample sheet – CHECKPOINT
checkpoint prepare_ecoli_ecor72:
    input:
        ecor72_csv = "config/samples/ecor72_accessions.csv"
    output:
        samples = config["samples"]["ecoli_ecor72"]
    run:
        df = pd.read_csv(input.ecor72_csv)
        df = df.rename(columns={
            "strain#": "sample_id",
            "Assembly_accession": "assembly_accession",
            "SRA_accession": "sra_accession"
        })
        df["species"] = "Escherichia coli"
        os.makedirs(os.path.dirname(output.samples), exist_ok=True)
        df.to_csv(output.samples, sep="\t", index=False)