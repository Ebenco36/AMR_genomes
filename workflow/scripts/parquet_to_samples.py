#!/usr/bin/env python
# workflow/scripts/parquet_to_samples.py
import pandas as pd
import snakemake

metadata_path = snakemake.params.metadata
species_filter = snakemake.params.species
output_tsv = snakemake.output.samples

cols = [
    "Genome ID",
    "Species",
    "Assembly Accession",
    "SRA Accession",
    "MLST",
    "Isolation Country",
    "Collection Year",
    "Host Name"
]
df = pd.read_parquet(metadata_path, columns=cols)

df = df[df["Species"] == species_filter]
df = df.drop_duplicates(subset=["Genome ID", "Assembly Accession"])
df = df[df["Assembly Accession"].notna()]

df = df.rename(columns={
    "Genome ID": "sample_id",
    "Assembly Accession": "assembly_accession",
    "SRA Accession": "sra_accession",
    "Isolation Country": "country",
    "Collection Year": "year",
    "Host Name": "host"
})

df.to_csv(output_tsv, sep="\t", index=False)