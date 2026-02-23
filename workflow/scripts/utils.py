#!/usr/bin/env python
# workflow/scripts/utils.py
"""Shared utility functions for the UPGF Snakemake pipeline."""
import pandas as pd
from snakemake.io import expand

def get_ecor72_samples(checkpoint_output, columns=None):
    """
    Load ECOR72 sample sheet from a checkpoint.
    
    Parameters
    ----------
    checkpoint_output : str
        Path to the sample sheet TSV file.
    columns : list, optional
        List of columns to return. If None, return full DataFrame.
    
    Returns
    -------
    pandas.DataFrame
    """
    df = pd.read_csv(checkpoint_output, sep="\t")
    if columns:
        df = df[columns]
    return df

def get_ecor72_accessions(checkpoint_output):
    """Return list of assembly accessions from checkpoint."""
    df = get_ecor72_samples(checkpoint_output, columns=["assembly_accession"])
    return df["assembly_accession"].dropna().unique().tolist()

def get_ecor72_samples_with_sra(checkpoint_output):
    """Return list of sample_ids that have SRA accessions."""
    df = get_ecor72_samples(checkpoint_output, 
                           columns=["sample_id", "sra_accession"])
    df = df[df["sra_accession"].notna()]
    return df["sample_id"].tolist()