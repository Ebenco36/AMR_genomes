#!/usr/bin/env python
# workflow/scripts/FeatureBuilder.py
"""Build ML‑ready feature matrix from pangenome and AMR data."""
#!/usr/bin/env python
import sys, os
sys.path.insert(0, os.getcwd())   # adds /work to Python path
from workflow.scripts.utils import *   # if needed
import pandas as pd
import logging

import snakemake

class FeatureBuilder:
    """Combine pangenome presence/absence and AMR gene counts."""
    
    def __init__(self, pan_gene_pa_path, amr_result_paths, output_path):
        self.pan_path = pan_gene_pa_path
        self.amr_paths = amr_result_paths
        self.output_path = output_path
        self.logger = logging.getLogger(__name__)
    
    def load_pangenome_matrix(self):
        """Load and transpose pangenome gene presence/absence."""
        self.logger.info("Loading pangenome matrix from %s", self.pan_path)
        pan = pd.read_csv(self.pan_path, low_memory=False)
        # Expected format: Gene, strain1, strain2, ...
        pan = pan.set_index("Gene").T
        pan.index.name = "sample_id"
        return pan
    
    def load_amr_matrix(self):
        """Load AMRFinderPlus results and create gene count matrix."""
        self.logger.info("Processing %d AMR result files", len(self.amr_paths))
        amr_list = []
        for f in self.amr_paths:
            if not os.path.exists(f):
                self.logger.warning("File not found: %s", f)
                continue
            df = pd.read_csv(f, sep="\t")
            if df.empty:
                continue
            sample = os.path.basename(os.path.dirname(f))
            df["sample_id"] = sample
            amr_list.append(df)
        
        if not amr_list:
            self.logger.warning("No AMR results found; returning empty DataFrame")
            return pd.DataFrame()
        
        amr = pd.concat(amr_list, ignore_index=True)
        # Pivot: rows = sample_id, columns = Gene symbol, values = count
        amr_pivot = amr.pivot_table(
            index="sample_id",
            columns="Gene symbol",
            values="Element subtype",
            aggfunc="count",
            fill_value=0
        )
        return amr_pivot
    
    def build(self):
        """Assemble feature matrix and save to Parquet."""
        pan = self.load_pangenome_matrix()
        amr = self.load_amr_matrix()
        
        if pan.empty and amr.empty:
            raise ValueError("Both pangenome and AMR matrices are empty!")
        
        # Merge, preferring pangenome index
        features = pan.join(amr, how="outer").fillna(0)
        
        self.logger.info("Feature matrix shape: %s", features.shape)
        features.to_parquet(self.output_path)
        return features

if __name__ == "__main__":
    # Snakemake will pass input/output via snakemake object
    builder = FeatureBuilder(
        pan_gene_pa_path=snakemake.input.pan_gene_pa,
        amr_result_paths=snakemake.input.amr_results,
        output_path=snakemake.output.parquet
    )
    builder.build()