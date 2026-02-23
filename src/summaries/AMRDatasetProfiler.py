from __future__ import annotations

import json
import logging
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional, Tuple, Union

import numpy as np
import pandas as pd


LabelSource = Literal["laboratory", "computational", "all"]
DedupKeep = Literal["last", "first"]
MICPolicy = Literal["keep_bounds", "drop_censored"]


@dataclass(frozen=True)
class AMRProfilerConfig:
    input_path: Union[str, Path]
    output_dir: Union[str, Path] = "amr_profile_out"

    # Core columns (BV-BRC)
    genome_id_col: str = "Genome ID"
    antibiotic_col: str = "Antibiotic"
    phenotype_col: str = "Resistant Phenotype"

    measurement_col: str = "Measurement"
    meas_sign_col: str = "Measurement Sign"
    meas_value_col: str = "Measurement Value"
    meas_unit_col: str = "Measurement Unit"

    testing_standard_col: str = "Testing Standard"
    testing_year_col: str = "Testing Standard Year"
    lab_method_col: str = "Laboratory Typing Method"
    comp_method_col: str = "Computational Method"

    species_col: str = "Species"
    genus_col: str = "Genus"
    mlst_col: str = "MLST"
    country_col: str = "Isolation Country"
    year_col: str = "Collection Year"
    host_common_col: str = "Host Common Name"

    # Behaviour
    label_source: LabelSource = "laboratory"
    dedup_keep: DedupKeep = "last"
    dedup_subset: Tuple[str, ...] = ("Genome ID", "Antibiotic")
    drop_unknown_phenotypes: bool = False

    # MIC handling
    mic_censoring_policy: MICPolicy = "keep_bounds"
    bootstrap_n: int = 400
    bootstrap_seed: int = 7

    # Group filters
    min_group_n_default: int = 25  # for country/year/mlst summaries


class AMRDatasetProfiler:
    """
    Production-grade BV-BRC AMR profiler (Parquet).
    Designed for large datasets (millions of rows).

    Outputs:
      - cleaned.parquet
      - global_summary.json
      - summary tables in parquet + csv
    """

    PHENO_MAP = {
        "s": "Susceptible",
        "susceptible": "Susceptible",
        "i": "Intermediate",
        "intermediate": "Intermediate",
        "r": "Resistant",
        "resistant": "Resistant",
        "unknown": "Unknown",
        "na": "Unknown",
        "n/a": "Unknown",
        "": "Unknown",
    }

    PHENO_LEVELS = ["Susceptible", "Intermediate", "Resistant", "Unknown"]

    def __init__(self, config: AMRProfilerConfig, log_level: int = logging.INFO):
        self.cfg = config
        self.input_path = Path(config.input_path)
        self.output_dir = Path(config.output_dir)

        self.logger = self._setup_logger(log_level)

        self.raw: Optional[pd.DataFrame] = None
        self.df: Optional[pd.DataFrame] = None

        self._rng = np.random.default_rng(self.cfg.bootstrap_seed)

    # ---------------------------
    # Public pipeline
    # ---------------------------
    def run_all(self) -> Dict[str, Any]:
        self.load()
        self.validate_schema()
        self.clean_and_normalize()
        self.filter_label_source()
        self.deduplicate()

        global_summary = self.global_summary()

        tables: Dict[str, pd.DataFrame] = {
            "antibiotic_summary": self.summary_by([self.cfg.antibiotic_col], with_bootstrap_ci=True, min_n=1),
            "antibiotic_by_species": self.summary_by(
                [self.cfg.antibiotic_col, self.cfg.species_col], with_bootstrap_ci=True, min_n=25
            ),
            "by_country": self.summary_by(
                [self.cfg.country_col, self.cfg.antibiotic_col],
                with_bootstrap_ci=True,
                min_n=self.cfg.min_group_n_default,
            ),
            "by_year": self.summary_by(
                [self.cfg.year_col, self.cfg.antibiotic_col],
                with_bootstrap_ci=True,
                min_n=self.cfg.min_group_n_default,
            ),
            "by_mlst": self.summary_by(
                [self.cfg.mlst_col, self.cfg.antibiotic_col],
                with_bootstrap_ci=True,
                min_n=self.cfg.min_group_n_default,
            ),
            "mic_by_antibiotic": self.mic_summary_by([self.cfg.antibiotic_col], min_n=25),
            "mic_by_antibiotic_species": self.mic_summary_by(
                [self.cfg.antibiotic_col, self.cfg.species_col], min_n=25
            ),
            "missingness": self.missingness_report(),
            "label_source_breakdown": self.label_source_breakdown(),
            "duplicates_preview": self.duplicates_preview(max_rows=2000),
        }

        self.export_all(global_summary, tables)

        return {
            "global_summary": global_summary,
            "outputs": {k: {"rows": int(v.shape[0]), "cols": int(v.shape[1])} for k, v in tables.items()},
        }

    # ---------------------------
    # Load / Validate
    # ---------------------------
    def load(self) -> "AMRDatasetProfiler":
        if not self.input_path.exists():
            raise FileNotFoundError(f"Input parquet not found: {self.input_path}")

        self.logger.info(f"Loading parquet: {self.input_path}")

        # Robust engine auto-detect
        try:
            self.raw = pd.read_parquet(self.input_path, engine="pyarrow")
            self.logger.info("Loaded using pyarrow engine.")
        except ImportError:
            try:
                self.raw = pd.read_parquet(self.input_path, engine="fastparquet")
                self.logger.info("Loaded using fastparquet engine.")
            except ImportError as e:
                raise RuntimeError("No parquet engine found. Install: pip install pyarrow") from e

        self.df = self.raw.copy()
        self.logger.info(f"Loaded rows={len(self.df):,} cols={len(self.df.columns):,}")
        return self

    def validate_schema(self) -> None:
        assert self.df is not None
        required = [
            self.cfg.genome_id_col,
            self.cfg.antibiotic_col,
            self.cfg.phenotype_col,
            self.cfg.meas_value_col,
            self.cfg.meas_unit_col,
            self.cfg.meas_sign_col,
        ]
        missing = [c for c in required if c not in self.df.columns]
        if missing:
            raise ValueError(f"Missing required columns: {missing}")

    # ---------------------------
    # Cleaning / Normalization
    # ---------------------------
    def clean_and_normalize(self) -> "AMRDatasetProfiler":
        assert self.df is not None
        df = self.df

        # Strip common string columns (if present)
        str_cols = [
            self.cfg.antibiotic_col,
            self.cfg.phenotype_col,
            self.cfg.meas_unit_col,
            self.cfg.meas_sign_col,
            self.cfg.testing_standard_col,
            self.cfg.lab_method_col,
            self.cfg.comp_method_col,
            self.cfg.species_col,
            self.cfg.genus_col,
            self.cfg.mlst_col,
            self.cfg.country_col,
            self.cfg.host_common_col,
        ]
        for c in str_cols:
            if c in df.columns:
                df[c] = df[c].astype("string").fillna("").str.strip()

        # Normalize phenotype
        ph = df[self.cfg.phenotype_col].astype("string").fillna("").str.strip().str.lower()
        df[self.cfg.phenotype_col] = ph.map(self.PHENO_MAP).fillna("Unknown")

        # Numeric conversions
        for c in [self.cfg.meas_value_col, self.cfg.testing_year_col, self.cfg.year_col]:
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors="coerce")

        # Normalize MIC to mg/L (basic equivalences)
        df[self.cfg.meas_unit_col] = df[self.cfg.meas_unit_col].astype("string").str.lower()
        df["mic_value_mg_l"] = pd.to_numeric(df[self.cfg.meas_value_col], errors="coerce")

        unit = df[self.cfg.meas_unit_col].fillna("")
        # ug/mL == mg/L numerically
        ugml = unit.isin(["ug/ml", "µg/ml", "μg/ml"])
        mg_l = unit.isin(["mg/l", "mg/liter", "mg/ l", "mg per l", "mg/l."])
        # Keep numeric as-is for these known equivalents
        df.loc[ugml | mg_l, "mic_value_mg_l"] = df.loc[ugml | mg_l, "mic_value_mg_l"]

        # MIC censoring bounds
        df = self._derive_mic_bounds(df)

        # Guard log2 (avoid divide-by-zero warnings)
        mic = pd.to_numeric(df["mic_value_mg_l"], errors="coerce")
        mic = mic.where(mic > 0, np.nan)  # <=0 -> NaN
        df["mic_value_mg_l"] = mic
        df["log2_mic"] = np.log2(mic)

        # Optional drop unknown phenotypes
        if self.cfg.drop_unknown_phenotypes:
            before = len(df)
            df = df[df[self.cfg.phenotype_col].isin(["Susceptible", "Intermediate", "Resistant"])].copy()
            self.logger.info(f"Dropped Unknown phenotypes: {before - len(df):,}")

        self.df = df
        return self

    def _derive_mic_bounds(self, df: pd.DataFrame) -> pd.DataFrame:
        sign = df[self.cfg.meas_sign_col].astype("string").fillna("").str.strip()
        v = pd.to_numeric(df["mic_value_mg_l"], errors="coerce")

        df["mic_lower_mg_l"] = np.nan
        df["mic_upper_mg_l"] = np.nan

        is_le = sign.isin(["<=", "<"])
        is_ge = sign.isin([">=", ">"])

        if self.cfg.mic_censoring_policy == "drop_censored":
            before = len(df)
            df = df[~(is_le | is_ge)].copy()
            self.logger.info(f"Dropped censored MIC rows: {before - len(df):,}")
            return df

        df.loc[is_le, "mic_upper_mg_l"] = v.loc[is_le]
        df.loc[is_ge, "mic_lower_mg_l"] = v.loc[is_ge]
        return df

    # ---------------------------
    # Label source filtering
    # ---------------------------
    def filter_label_source(self) -> "AMRDatasetProfiler":
        assert self.df is not None
        df = self.df

        lab_present = (
            (df.get(self.cfg.lab_method_col, pd.Series("", index=df.index)).astype("string").str.len() > 0)
            | (df.get(self.cfg.testing_standard_col, pd.Series("", index=df.index)).astype("string").str.len() > 0)
        )
        comp_present = df.get(self.cfg.comp_method_col, pd.Series("", index=df.index)).astype("string").str.len() > 0

        df["label_source"] = np.select(
            [lab_present & ~comp_present, comp_present & ~lab_present, lab_present & comp_present],
            ["laboratory", "computational", "both"],
            default="unknown",
        )

        if self.cfg.label_source == "laboratory":
            before = len(df)
            df = df[df["label_source"].isin(["laboratory", "both"])].copy()
            self.logger.info(f"Filter label_source=laboratory kept {len(df):,}/{before:,}")
        elif self.cfg.label_source == "computational":
            before = len(df)
            df = df[df["label_source"].isin(["computational", "both"])].copy()
            self.logger.info(f"Filter label_source=computational kept {len(df):,}/{before:,}")
        else:
            self.logger.info("Filter label_source=all (no filtering)")

        self.df = df
        return self

    # ---------------------------
    # Deduplication
    # ---------------------------
    def deduplicate(self) -> "AMRDatasetProfiler":
        assert self.df is not None
        df = self.df

        subset = list(self.cfg.dedup_subset)
        for c in subset:
            if c not in df.columns:
                raise ValueError(f"Dedup column missing: {c}")

        sort_cols: List[str] = []
        if self.cfg.year_col in df.columns:
            sort_cols.append(self.cfg.year_col)
        if "Date Modified" in df.columns:
            sort_cols.append("Date Modified")

        if sort_cols:
            df = df.sort_values(sort_cols)

        before = len(df)
        df = df.drop_duplicates(subset=subset, keep=self.cfg.dedup_keep).copy()
        self.logger.info(f"Deduplicated on {subset}: removed {before - len(df):,}")

        self.df = df
        return self

    # ---------------------------
    # Summaries (ROBUST)
    # ---------------------------
    def summary_by(self, group_cols: List[str], with_bootstrap_ci: bool = True, min_n: int = 1) -> pd.DataFrame:
        """
        Robust phenotype summary by group_cols.
        Uses stable vectorized operations (no groupby.apply).
        """
        assert self.df is not None
        df = self.df

        # Ensure group columns exist
        for c in group_cols:
            if c not in df.columns:
                df[c] = ""

        # Total rows per group
        n_df = df.groupby(group_cols, dropna=False).size().rename("n").reset_index()

        # Phenotype counts per group (stable unstack)
        ph_counts = (
            df.groupby(group_cols + [self.cfg.phenotype_col], dropna=False)
            .size()
            .unstack(fill_value=0)
            .reset_index()
        )

        # Ensure all phenotype columns exist
        for p in self.PHENO_LEVELS:
            if p not in ph_counts.columns:
                ph_counts[p] = 0

        ph_counts = ph_counts.rename(
            columns={
                "Resistant": "n_resistant",
                "Susceptible": "n_susceptible",
                "Intermediate": "n_intermediate",
                "Unknown": "n_unknown",
            }
        )

        out = n_df.merge(ph_counts[group_cols + ["n_resistant", "n_susceptible", "n_intermediate", "n_unknown"]],
                         on=group_cols, how="left")

        # Unique genomes per group
        uniq = df.groupby(group_cols, dropna=False)[self.cfg.genome_id_col].nunique().rename("unique_genomes").reset_index()
        out = out.merge(uniq, on=group_cols, how="left")

        # Filter groups
        out = out[out["n"] >= min_n].copy()

        # Resistance rate excluding Unknown (S+I+R)
        denom = out["n_resistant"] + out["n_susceptible"] + out["n_intermediate"]
        out["resistance_rate"] = np.where(denom > 0, out["n_resistant"] / denom, np.nan)

        # Bootstrap CI for resistance rate (optional)
        if with_bootstrap_ci:
            ci = self._bootstrap_ci_for_groups(df, group_cols)
            out = out.merge(ci, on=group_cols, how="left")

        # Sort safely (always exists now)
        out = out.sort_values(["n"], ascending=False)

        return out

    def mic_summary_by(self, group_cols: List[str], min_n: int = 1) -> pd.DataFrame:
        """
        MIC distribution summary by group.
        Uses point estimates (mic_value_mg_l, log2_mic) and indicates censoring presence.
        """
        assert self.df is not None
        df = self.df

        for c in group_cols:
            if c not in df.columns:
                df[c] = ""

        def iqr(x: pd.Series) -> float:
            x = x.dropna()
            if len(x) == 0:
                return np.nan
            return float(np.nanpercentile(x, 75) - np.nanpercentile(x, 25))

        g = df.groupby(group_cols, dropna=False)

        out = g.agg(
            n_mic=("mic_value_mg_l", lambda x: int(x.notna().sum())),
            mic_median_mg_l=("mic_value_mg_l", "median"),
            mic_iqr_mg_l=("mic_value_mg_l", iqr),
            log2_mic_median=("log2_mic", "median"),
            log2_mic_iqr=("log2_mic", iqr),
            any_censored=("mic_lower_mg_l", lambda x: int(pd.notna(x).any())),
        ).reset_index()

        out = out[out["n_mic"] >= min_n].copy()
        return out.sort_values(["n_mic"], ascending=False)

    def global_summary(self) -> Dict[str, Any]:
        assert self.df is not None
        df = self.df

        def nunique(col: str) -> int:
            return int(df[col].nunique(dropna=True)) if col in df.columns else 0

        year_min = float(df[self.cfg.year_col].min()) if self.cfg.year_col in df.columns else np.nan
        year_max = float(df[self.cfg.year_col].max()) if self.cfg.year_col in df.columns else np.nan

        return {
            "input_path": str(self.input_path),
            "rows_after_filtering": int(len(df)),
            "unique_genomes": nunique(self.cfg.genome_id_col),
            "unique_antibiotics": nunique(self.cfg.antibiotic_col),
            "unique_species": nunique(self.cfg.species_col),
            "unique_countries": nunique(self.cfg.country_col),
            "collection_year_range": [year_min, year_max],
            "phenotype_counts": df[self.cfg.phenotype_col].value_counts(dropna=False).to_dict(),
            "label_source_counts": df["label_source"].value_counts(dropna=False).to_dict(),
            "config": asdict(self.cfg),
        }

    def missingness_report(self) -> pd.DataFrame:
        assert self.df is not None
        df = self.df
        rows = []
        for col in df.columns:
            s = df[col]
            rows.append(
                {
                    "column": col,
                    "missing_n": int(s.isna().sum()),
                    "missing_rate": float(s.isna().mean()),
                    "empty_string_n": int((s.astype("string").fillna("") == "").sum())
                    if (s.dtype == "string" or s.dtype == object)
                    else 0,
                }
            )
        return pd.DataFrame(rows).sort_values(["missing_rate", "missing_n"], ascending=False)

    def label_source_breakdown(self) -> pd.DataFrame:
        assert self.df is not None
        df = self.df
        return (
            df.groupby(["label_source", self.cfg.antibiotic_col], dropna=False)
            .size()
            .reset_index(name="n")
            .sort_values("n", ascending=False)
        )

    def duplicates_preview(self, max_rows: int = 2000) -> pd.DataFrame:
        """
        Shows duplicates based on dedup_subset in the *current* dataframe.
        After dedup, there should be none; this is mainly for debugging if you call it earlier.
        """
        assert self.df is not None
        df = self.df
        subset = list(self.cfg.dedup_subset)
        if any(c not in df.columns for c in subset):
            return pd.DataFrame()

        dup = df.duplicated(subset=subset, keep=False)
        cols = subset + [self.cfg.phenotype_col, "mic_value_mg_l", "label_source"]
        cols = [c for c in cols if c in df.columns]
        return df.loc[dup, cols].head(max_rows).copy()

    # ---------------------------
    # Bootstrap CI
    # ---------------------------
    def _bootstrap_ci_for_groups(self, df: pd.DataFrame, group_cols: List[str]) -> pd.DataFrame:
        """
        Bootstrap 95% CI for resistance_rate per group using valid phenotypes (S/I/R).
        """
        for c in group_cols:
            if c not in df.columns:
                df[c] = ""

        ph = df[self.cfg.phenotype_col]
        valid = ph.isin(["Susceptible", "Intermediate", "Resistant"])
        resistant = (ph == "Resistant").astype(np.int8)

        work = df.loc[valid, group_cols].copy()
        work["_resistant"] = resistant.loc[valid].values

        grouped = work.groupby(group_cols, dropna=False)

        B = int(self.cfg.bootstrap_n)
        rng = self._rng

        rows = []
        for key, g in grouped:
            arr = g["_resistant"].to_numpy()
            n = len(arr)

            # CI unstable for tiny groups
            if n < 10:
                ci_low, ci_high = np.nan, np.nan
            else:
                idx = rng.integers(0, n, size=(B, n))
                means = arr[idx].mean(axis=1)
                ci_low = float(np.quantile(means, 0.025))
                ci_high = float(np.quantile(means, 0.975))

            row: Dict[str, Any] = {}
            if len(group_cols) == 1:
                row[group_cols[0]] = key
            else:
                for c, v in zip(group_cols, key):
                    row[c] = v
            row["resistance_rate_ci_low"] = ci_low
            row["resistance_rate_ci_high"] = ci_high
            rows.append(row)

        return pd.DataFrame(rows)

    # ---------------------------
    # Export
    # ---------------------------
    def export_all(self, global_summary: Dict[str, Any], tables: Dict[str, pd.DataFrame]) -> None:
        self.output_dir.mkdir(parents=True, exist_ok=True)

        assert self.df is not None
        cleaned_path = self.output_dir / "cleaned.parquet"
        self.df.to_parquet(cleaned_path, index=False)
        self.logger.info(f"Wrote cleaned parquet: {cleaned_path}")

        summary_path = self.output_dir / "global_summary.json"
        with open(summary_path, "w", encoding="utf-8") as f:
            json.dump(global_summary, f, indent=2)
        self.logger.info(f"Wrote global summary: {summary_path}")

        for name, t in tables.items():
            p_path = self.output_dir / f"{name}.parquet"
            c_path = self.output_dir / f"{name}.csv"
            t.to_parquet(p_path, index=False)
            t.to_csv(c_path, index=False)
            self.logger.info(f"Wrote table {name}: {p_path} / {c_path}")

    # ---------------------------
    # Logger
    # ---------------------------
    def _setup_logger(self, log_level: int) -> logging.Logger:
        logger = logging.getLogger("AMRDatasetProfiler")
        logger.setLevel(log_level)
        if not logger.handlers:
            h = logging.StreamHandler()
            fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
            h.setFormatter(fmt)
            logger.addHandler(h)
        return logger


if __name__ == "__main__":
    cfg = AMRProfilerConfig(
        input_path="large_merged.parquet",
        output_dir="amr_profile_out",
        label_source="laboratory",          # publication-grade default
        mic_censoring_policy="keep_bounds", # preserves <= / >= information
        bootstrap_n=400,                    # tune for speed vs precision
        min_group_n_default=25,
    )

    profiler = AMRDatasetProfiler(cfg, log_level=logging.INFO)
    result = profiler.run_all()
    print(json.dumps(result["global_summary"], indent=2))
