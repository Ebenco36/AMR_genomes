"""
AMR Data Preprocessor for BV-BRC MIC Benchmark Paper (Updated with Accessions).

This module provides a class-based pipeline to:
- Load raw BV-BRC metadata parquet file.
- Filter to lab-measured MICs for E. coli.
- Parse MIC values and handle censoring.
- Extract essential metadata, including all accession columns.
- Optionally merge with AMR gene presence matrix from AMRFinderPlus.
- Generate train/validation/test splits for generalization testing.
- Save processed data and splits for downstream modeling.
- Export a clean genome accession mapping for assembly downloads.
- Provide summary methods to assess dataset composition (genome counts, antibiotic coverage).

Author: [Your Name]
Date: 2025-03-16
"""

import logging
from pathlib import Path
from typing import Optional, List, Dict, Any, Union
import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split, GroupShuffleSplit
from dataclasses import dataclass, field
import sys


# -------------------- Configuration --------------------
@dataclass
class PreprocessorConfig:
    """Configuration settings for the data preprocessor."""
    # File paths
    raw_data_path: Path = Path("./data/metadata/large_merged.parquet")
    output_dir: Path = Path("./data/processed")
    amr_gene_matrix_path: Optional[Path] = None  # if None, skip merging

    # Filtering parameters
    taxon_id: int = 562  # E. coli
    valid_units: List[str] = field(default_factory=lambda: ["mg/L", "µg/mL", "ug/mL"])

    # MIC parsing
    mic_value_col: str = "Measurement Value"
    mic_sign_col: str = "Measurement Sign"
    mic_unit_col: str = "Measurement Unit"

    # Censoring handling
    handle_censoring: bool = True
    left_censored_factor: float = 0.5  # for <=x, use x * factor
    right_censored_factor: float = 2.0  # for >=x, use x * factor

    # Metadata columns to keep (now includes all accession columns)
    metadata_cols: List[str] = field(default_factory=lambda: [
        "Genome ID", "Antibiotic", "Collection Year", "Isolation Country",
        "MLST", "Assembly Accession", "Strain", "Host Name", "Host Common Name",
        "BioProject Accession", "BioSample Accession", "SRA Accession", "GenBank Accessions"
    ])

    # Split parameters
    test_size: float = 0.15
    val_size: float = 0.15
    time_split_year: int = 2015  # train <= this year, test > this year
    min_samples_per_split: int = 10  # minimum samples to create a split

    # Logging
    log_level: str = "INFO"


# -------------------- Main Preprocessor Class --------------------
class AMRDataPreprocessor:
    """
    A production-ready pipeline for preprocessing BV-BRC AMR data.
    """

    def __init__(self, config: PreprocessorConfig):
        self.config = config
        self._setup_logging()
        self._ensure_output_dir()

        # Data containers
        self.raw_df: Optional[pd.DataFrame] = None
        self.filtered_df: Optional[pd.DataFrame] = None
        self.phenotype_df: Optional[pd.DataFrame] = None
        self.genome_features_df: Optional[pd.DataFrame] = None

        self.logger.info("AMRDataPreprocessor initialized with config: %s", config)

    def _setup_logging(self):
        """Configure logging."""
        self.logger = logging.getLogger(self.__class__.__name__)
        handler = logging.StreamHandler(sys.stdout)
        formatter = logging.Formatter(
            '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
        )
        handler.setFormatter(formatter)
        self.logger.addHandler(handler)
        self.logger.setLevel(self.config.log_level)

    def _ensure_output_dir(self):
        """Create output directory if it doesn't exist."""
        self.config.output_dir.mkdir(parents=True, exist_ok=True)
        self.logger.info("Output directory: %s", self.config.output_dir)

    # -------------------- Step 1: Load raw data --------------------
    def load_raw_data(self) -> pd.DataFrame:
        """Load raw parquet file."""
        self.logger.info("Loading raw data from %s", self.config.raw_data_path)
        self.raw_df = pd.read_parquet(self.config.raw_data_path)
        self.logger.info("Loaded %d rows, %d columns", len(self.raw_df), len(self.raw_df.columns))
        return self.raw_df

    # -------------------- Step 2: Filter to lab evidence --------------------
    def filter_lab_evidence(self) -> pd.DataFrame:
        """Keep only rows with Evidence == 'Laboratory Method'."""
        if self.raw_df is None:
            raise ValueError("Raw data not loaded. Call load_raw_data() first.")
        self.logger.info("Filtering to lab evidence...")
        df = self.raw_df[self.raw_df['Evidence'] == 'Laboratory Method'].copy()
        self.logger.info("Remaining rows after lab evidence filter: %d", len(df))
        return df

    # -------------------- Step 3: Filter by MIC units --------------------
    def filter_mic_units(self, df: pd.DataFrame) -> pd.DataFrame:
        """Keep rows with measurement units in valid_units list."""
        self.logger.info("Filtering to MIC units: %s", self.config.valid_units)
        unit_col = self.config.mic_unit_col
        valid_lower = [u.lower() for u in self.config.valid_units]
        mask = df[unit_col].str.lower().isin(valid_lower)
        df_mic = df[mask].copy()
        self.logger.info("Remaining rows after unit filter: %d", len(df_mic))
        return df_mic

    # -------------------- Step 4: Filter by taxon --------------------
    def filter_taxon(self, df: pd.DataFrame, taxon_col: str = "Taxon ID") -> pd.DataFrame:
        """Keep only rows for the target taxon."""
        self.logger.info("Filtering to taxon ID %d", self.config.taxon_id)
        df_taxon = df[df[taxon_col] == self.config.taxon_id].copy()
        self.logger.info("Remaining rows after taxon filter: %d", len(df_taxon))
        return df_taxon

    # -------------------- Step 5: Parse MIC values --------------------
    def parse_mic_values(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Convert Measurement Value to float, create mic_raw column.
        Drops rows where conversion fails or value missing.
        """
        self.logger.info("Parsing MIC values...")
        val_col = self.config.mic_value_col
        sign_col = self.config.mic_sign_col

        # Ensure string and replace empty strings with NaN
        df[val_col] = df[val_col].astype(str).replace('', np.nan)
        df = df.dropna(subset=[val_col]).copy()

        # Convert to float, coerce errors to NaN
        df['mic_raw'] = pd.to_numeric(df[val_col], errors='coerce')
        df = df.dropna(subset=['mic_raw']).copy()

        self.logger.info("Remaining rows after parsing MIC values: %d", len(df))
        self.logger.info("Sign distribution:\n%s", df[sign_col].value_counts())
        return df

    # -------------------- Step 6: Add log2-transformed MIC --------------------
    def add_log2_mic(self, df: pd.DataFrame) -> pd.DataFrame:
        """Add mic_log2 column (log2 of mic_raw + small epsilon)."""
        df['mic_log2'] = np.log2(df['mic_raw'] + 1e-9)
        return df

    # -------------------- Step 7: Handle censoring --------------------
    def handle_censoring(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Create adjusted MIC column based on censoring signs.
        If handle_censoring is False, adjusted column equals raw.
        """
        if not self.config.handle_censoring:
            df['mic_adj'] = df['mic_raw']
            df['mic_adj_log2'] = df['mic_log2']
            return df

        self.logger.info("Handling censored values with left factor=%.2f, right factor=%.2f",
                         self.config.left_censored_factor, self.config.right_censored_factor)
        sign_col = self.config.mic_sign_col

        def adjust(row):
            sign = row[sign_col]
            val = row['mic_raw']
            if sign == '<=':
                return val * self.config.left_censored_factor
            elif sign == '>=':
                return val * self.config.right_censored_factor
            else:  # '=' or other
                return val

        df['mic_adj'] = df.apply(adjust, axis=1)
        df['mic_adj_log2'] = np.log2(df['mic_adj'] + 1e-9)
        return df

    # -------------------- Step 8: Extract essential metadata --------------------
    def extract_metadata(self, df: pd.DataFrame) -> pd.DataFrame:
        """Keep only the columns listed in config.metadata_cols, plus mic columns."""
        # Add mic-related columns and other useful columns
        extra_cols = [
            'mic_raw', 'mic_log2', 'mic_adj', 'mic_adj_log2',
            self.config.mic_sign_col, self.config.mic_unit_col,
            'Testing Standard', 'Testing Standard Year'
        ]
        keep_cols = list(set(self.config.metadata_cols + extra_cols))
        # Only keep columns that actually exist
        existing_cols = [col for col in keep_cols if col in df.columns]
        df_meta = df[existing_cols].copy()
        self.logger.info("Metadata columns: %s", df_meta.columns.tolist())
        return df_meta

    # -------------------- Step 9: Merge with AMR gene features --------------------
    def merge_amr_features(self, phenotype_df: pd.DataFrame) -> pd.DataFrame:
        """
        Merge phenotype data with genome-level AMR gene presence matrix.
        Assumes amr_gene_matrix has index = genome ID, columns = genes.
        Returns phenotype_df with all gene columns added (repeated per row).
        Warning: This can create a very wide DataFrame if many genes.
        """
        if self.config.amr_gene_matrix_path is None:
            self.logger.info("No AMR gene matrix provided, skipping merge.")
            return phenotype_df

        self.logger.info("Loading AMR gene matrix from %s", self.config.amr_gene_matrix_path)
        gene_df = pd.read_csv(self.config.amr_gene_matrix_path, index_col=0)
        # Ensure index name is 'Genome ID' for merge
        gene_df.index.name = 'Genome ID'

        # Merge on Genome ID
        merged = phenotype_df.merge(gene_df, left_on='Genome ID', right_index=True, how='left')
        self.logger.info("Merged phenotype with %d gene features", len(gene_df.columns))
        return merged

    # -------------------- Step 10: Generate benchmark splits --------------------
    def create_splits(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Add split columns to the phenotype DataFrame:
        - split_random: random train/val/test
        - split_lineage: out-of-lineage (by MLST)
        - split_time: out-of-time (by Collection Year)
        - split_geo: out-of-geography (by Isolation Country)
        Each split column contains values: 'train', 'val', 'test'.
        """
        self.logger.info("Generating benchmark splits...")
        df_out = df.copy()

        # Helper to assign splits
        def assign_splits(n, test_size, val_size):
            n_test = int(n * test_size)
            n_val = int(n * val_size)
            n_train = n - n_test - n_val
            return ['train'] * n_train + ['val'] * n_val + ['test'] * n_test

        # ----- Random split -----
        df_out = df_out.sample(frac=1, random_state=42).reset_index(drop=True)
        n_total = len(df_out)
        df_out['split_random'] = assign_splits(n_total, self.config.test_size, self.config.val_size)

        # ----- Out-of-lineage split (by MLST) -----
        # Handle missing MLST by filling with a placeholder
        mlst_groups = df_out['MLST'].fillna('unknown').values
        gss = GroupShuffleSplit(n_splits=1, test_size=self.config.test_size, random_state=42)
        train_idx, test_idx = next(gss.split(df_out, groups=mlst_groups))
        df_out.loc[test_idx, 'split_lineage'] = 'test'

        train_df = df_out.iloc[train_idx].copy()
        mlst_groups_train = train_df['MLST'].fillna('unknown').values
        val_size_adj = self.config.val_size / (1 - self.config.test_size)
        gss2 = GroupShuffleSplit(n_splits=1, test_size=val_size_adj, random_state=42)
        train2_idx, val_idx = next(gss2.split(train_df, groups=mlst_groups_train))
        df_out.loc[train_df.iloc[train2_idx].index, 'split_lineage'] = 'train'
        df_out.loc[train_df.iloc[val_idx].index, 'split_lineage'] = 'val'

        # ----- Out-of-time split -----
        year_col = 'Collection Year'
        if year_col in df_out.columns:
            df_out[year_col] = pd.to_numeric(df_out[year_col], errors='coerce')
            train_mask = df_out[year_col] <= self.config.time_split_year
            test_mask = df_out[year_col] > self.config.time_split_year
            train_indices = df_out[train_mask].index.tolist()
            if len(train_indices) > 0:
                train_idx, val_idx = train_test_split(
                    train_indices, test_size=self.config.val_size, random_state=42
                )
                df_out.loc[train_idx, 'split_time'] = 'train'
                df_out.loc[val_idx, 'split_time'] = 'val'
            df_out.loc[test_mask, 'split_time'] = 'test'
        else:
            self.logger.warning("Collection Year column not found, skipping time split.")
            df_out['split_time'] = np.nan

        # ----- Out-of-geography split -----
        country_col = 'Isolation Country'
        if country_col in df_out.columns:
            country_counts = df_out[country_col].value_counts()
            test_countries = country_counts[country_counts >= self.config.min_samples_per_split].index[:2].tolist()
            val_countries = country_counts[country_counts >= self.config.min_samples_per_split].index[2:4].tolist()
            df_out['split_geo'] = 'train'
            df_out.loc[df_out[country_col].isin(test_countries), 'split_geo'] = 'test'
            df_out.loc[df_out[country_col].isin(val_countries), 'split_geo'] = 'val'
        else:
            self.logger.warning("Isolation Country column not found, skipping geography split.")
            df_out['split_geo'] = np.nan

        self.logger.info("Split assignment complete.")
        return df_out

    # -------------------- Step 11: Export genome accession mapping --------------------
    def export_genome_accessions(self, phenotype_df: pd.DataFrame) -> pd.DataFrame:
        """
        Create a clean mapping from Genome ID to the best available assembly accession
        (and other accessions). Saves to a CSV file for downstream downloading.
        """
        self.logger.info("Creating genome accession mapping...")
        # Select relevant accession columns
        accession_cols = ['Genome ID', 'Assembly Accession', 'GenBank Accessions',
                          'BioSample Accession', 'SRA Accession', 'BioProject Accession']
        existing_acc_cols = [c for c in accession_cols if c in phenotype_df.columns]
        acc_df = phenotype_df[existing_acc_cols].copy()

        # For each Genome ID, take the first non-null value for each column
        # This is safe because all rows with same Genome ID should have same accessions
        genome_acc = acc_df.groupby('Genome ID').first().reset_index()

        # Create a 'best_assembly' column: use Assembly Accession if available,
        # otherwise try to extract from GenBank Accessions (e.g., WGS accession)
        def get_best_assembly(row):
            if pd.notna(row.get('Assembly Accession')):
                return row['Assembly Accession']
            elif pd.notna(row.get('GenBank Accessions')):
                # Take the first accession if multiple (split by ';' or whitespace)
                gb = row['GenBank Accessions']
                if isinstance(gb, str):
                    return gb.split(';')[0].strip()
            return None

        genome_acc['best_assembly_accession'] = genome_acc.apply(get_best_assembly, axis=1)

        # Save to CSV
        out_path = self.config.output_dir / "genome_accessions.csv"
        genome_acc.to_csv(out_path, index=False)
        self.logger.info("Saved genome accession mapping to %s", out_path)
        return genome_acc

    # -------------------- Step 12: Save outputs --------------------
    def save_outputs(self, phenotype_df: pd.DataFrame, genome_features_df: Optional[pd.DataFrame] = None):
        """Save phenotype table, genome features, and split definitions."""
        # Save phenotype
        phenotype_path = self.config.output_dir / "phenotype.parquet"
        phenotype_df.to_parquet(phenotype_path, index=False)
        self.logger.info("Saved phenotype table to %s", phenotype_path)

        # Save genome features if provided
        if genome_features_df is not None:
            features_path = self.config.output_dir / "genome_features.parquet"
            genome_features_df.to_parquet(features_path)
            self.logger.info("Saved genome features to %s", features_path)

        # Save split assignments as CSV for easy inspection
        split_cols = ['Genome ID', 'Antibiotic', 'split_random', 'split_lineage', 'split_time', 'split_geo']
        existing_split_cols = [c for c in split_cols if c in phenotype_df.columns]
        splits_df = phenotype_df[existing_split_cols].drop_duplicates()
        splits_path = self.config.output_dir / "splits.csv"
        splits_df.to_csv(splits_path, index=False)
        self.logger.info("Saved split assignments to %s", splits_path)

        # Also export genome accession mapping
        self.export_genome_accessions(phenotype_df)

    # -------------------- New: Print genome summary --------------------
    def print_genome_summary(self):
        """
        Print the number of unique genomes in the phenotype table and
        how many have a valid best_assembly_accession.
        """
        self.logger.info("Generating genome summary...")
        # Load phenotype from saved file (or use stored attribute if available)
        if self.phenotype_df is not None:
            phenotype = self.phenotype_df
        else:
            phenotype_path = self.config.output_dir / "phenotype.parquet"
            if not phenotype_path.exists():
                self.logger.error("Phenotype file not found. Run the pipeline first.")
                return
            phenotype = pd.read_parquet(phenotype_path)

        n_genomes = phenotype['Genome ID'].nunique()
        self.logger.info("Unique genomes: %d", n_genomes)

        # Load accession mapping
        acc_path = self.config.output_dir / "genome_accessions.csv"
        if not acc_path.exists():
            self.logger.error("Genome accessions file not found. Run the pipeline first.")
            return
        acc_df = pd.read_csv(acc_path)
        n_with_assembly = acc_df['best_assembly_accession'].notna().sum()
        self.logger.info("Genomes with best_assembly_accession: %d out of %d", n_with_assembly, len(acc_df))

        return n_genomes, n_with_assembly, len(acc_df)

    # -------------------- New: Generate antibiotic summary for subset with assemblies --------------------
    def generate_antibiotic_summary(self, shortlist: List[str], save_path: Optional[Path] = None) -> pd.DataFrame:
        """
        For each antibiotic in the shortlist, compute and print:
        - Number of MIC records in the subset of genomes that have assemblies.
        - Unique MLST types, range of collection years, unique countries.
        - Top 10 MLST types by frequency.
        Optionally save the summary to a CSV file.

        Args:
            shortlist: List of antibiotic names.
            save_path: Optional path to save the summary DataFrame.

        Returns:
            A DataFrame with the summary for each antibiotic.
        """
        self.logger.info("Generating antibiotic summary for subset with assemblies...")

        # Load phenotype and accession mapping
        phenotype_path = self.config.output_dir / "phenotype.parquet"
        if not phenotype_path.exists():
            self.logger.error("Phenotype file not found. Run the pipeline first.")
            return pd.DataFrame()
        phenotype = pd.read_parquet(phenotype_path)

        acc_path = self.config.output_dir / "genome_accessions.csv"
        if not acc_path.exists():
            self.logger.error("Genome accessions file not found. Run the pipeline first.")
            return pd.DataFrame()
        acc_df = pd.read_csv(acc_path)

        # Get list of genome IDs with valid assembly
        genomes_with_assembly = acc_df[acc_df['best_assembly_accession'].notna()]['Genome ID'].astype(str).tolist()
        subset = phenotype[phenotype['Genome ID'].isin(genomes_with_assembly)]

        summary_rows = []
        for ab in shortlist:
            df_ab = subset[subset['Antibiotic'] == ab]
            if df_ab.empty:
                self.logger.warning("No records found for antibiotic: %s", ab)
                continue

            n = len(df_ab)
            mlst_unique = df_ab['MLST'].nunique()
            year_min = df_ab['Collection Year'].min()
            year_max = df_ab['Collection Year'].max()
            countries_unique = df_ab['Isolation Country'].nunique()
            top_mlst = df_ab['MLST'].value_counts().head(10).to_dict()

            # Print to console
            print(f"\n{ab} (n={n})")
            print(f"Unique MLST types: {mlst_unique}")
            print(f"Collection years range: {year_min} - {year_max}")
            print(f"Unique countries: {countries_unique}")
            print("Top MLST types:")
            for mlst, count in top_mlst.items():
                print(f"  {mlst}: {count}")

            # Store in summary
            summary_rows.append({
                'antibiotic': ab,
                'n_records': n,
                'unique_mlst': mlst_unique,
                'year_min': year_min,
                'year_max': year_max,
                'unique_countries': countries_unique
            })

        summary_df = pd.DataFrame(summary_rows)
        if save_path:
            summary_df.to_csv(save_path, index=False)
            self.logger.info("Saved antibiotic summary to %s", save_path)

        return summary_df

    # -------------------- Full pipeline --------------------
    def run_pipeline(self) -> Dict[str, Any]:
        """Execute the entire preprocessing pipeline."""
        self.logger.info("Starting full preprocessing pipeline.")

        # 1. Load raw
        self.load_raw_data()

        # 2. Filter lab evidence
        df_lab = self.filter_lab_evidence()

        # 3. Filter MIC units
        df_mic = self.filter_mic_units(df_lab)

        # 4. Filter taxon
        df_taxon = self.filter_taxon(df_mic)

        # 5. Parse MIC values
        df_parsed = self.parse_mic_values(df_taxon)

        # 6. Add log2 MIC
        df_log = self.add_log2_mic(df_parsed)

        # 7. Handle censoring
        df_cens = self.handle_censoring(df_log)

        # 8. Extract metadata
        df_meta = self.extract_metadata(df_cens)

        # 9. Optionally merge with AMR gene features
        if self.config.amr_gene_matrix_path:
            df_merged = self.merge_amr_features(df_meta)
        else:
            df_merged = df_meta

        # 10. Generate splits
        df_final = self.create_splits(df_merged)

        # 11. Separate genome features (if any) and phenotype
        exclude_cols = set(self.config.metadata_cols + [
            'mic_raw', 'mic_log2', 'mic_adj', 'mic_adj_log2',
            self.config.mic_sign_col, self.config.mic_unit_col,
            'Testing Standard', 'Testing Standard Year',
            'split_random', 'split_lineage', 'split_time', 'split_geo'
        ])
        feature_cols = [c for c in df_final.columns if c not in exclude_cols and c != 'Genome ID']
        if feature_cols:
            genome_features = df_final[['Genome ID'] + feature_cols].drop_duplicates(subset=['Genome ID'])
            genome_features = genome_features.set_index('Genome ID')
            self.genome_features_df = genome_features
            df_final = df_final.drop(columns=feature_cols)
        else:
            self.genome_features_df = None

        self.phenotype_df = df_final

        # 12. Save outputs (includes genome accession mapping)
        self.save_outputs(self.phenotype_df, self.genome_features_df)

        self.logger.info("Pipeline completed successfully.")
        return {
            'phenotype': self.phenotype_df,
            'genome_features': self.genome_features_df,
            'output_dir': self.config.output_dir
        }


# -------------------- Example usage --------------------
if __name__ == "__main__":
    config = PreprocessorConfig(
        raw_data_path=Path("./data/metadata/large_merged.parquet"),
        output_dir=Path("./data/processed"),
        # amr_gene_matrix_path=Path("./data/amr_gene_matrix.csv"),  # optional
        taxon_id=562,
        valid_units=["mg/L", "µg/mL"],
        handle_censoring=True,
        time_split_year=2015,
        log_level="INFO"
    )

    preprocessor = AMRDataPreprocessor(config)
    results = preprocessor.run_pipeline()
    print("Outputs saved to:", results['output_dir'])

    # After pipeline, you can call the summary methods:
    preprocessor.print_genome_summary()

    shortlist = ['ciprofloxacin', 'ceftazidime', 'meropenem', 'cefotaxime', 'piperacillin/tazobactam']
    preprocessor.generate_antibiotic_summary(shortlist, save_path=config.output_dir / "antibiotic_summary.csv")