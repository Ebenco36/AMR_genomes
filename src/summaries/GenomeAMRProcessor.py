"""
Genome Download and AMR Feature Extraction Module (Enhanced for SRA + Assembly)

This module provides a robust pipeline for:
- Downloading pre-assembled genomes (via assembly accession) or
- Downloading raw SRA reads and assembling them (using Shovill)
- Running AMRFinderPlus/ResFinder for AMR gene detection
- Parsing results into a unified feature matrix
- Handling interruptions gracefully and resuming from where it left off

All required tools are assumed to be installed in the current conda environment.
"""

import os
import sys
import logging
import subprocess
import time
import json
import hashlib
import zipfile
from pathlib import Path
from typing import Optional, List, Dict, Any, Tuple
from dataclasses import dataclass, field
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import shutil
from tqdm import tqdm
import gzip


# -------------------- Configuration --------------------
@dataclass
class GenomeDownloaderConfig:
    """Configuration for genome download and AMR feature extraction."""

    # Paths
    genome_accessions_file: Path = Path("./data/processed/genome_accessions.csv")
    output_dir: Path = Path("./data/genomes")
    amr_results_dir: Path = Path("./data/amr_results")
    feature_matrix_path: Path = Path("./data/processed/genome_features.parquet")
    status_file: Path = Path("./data/processed/download_status.json")
    reads_dir: Path = Path("./data/reads")               # temporary SRA reads
    assembly_dir: Path = Path("./data/assemblies")       # assembled genomes

    # Download settings
    download_tool: str = "datasets"          # "datasets", "ncbi-genome-download", "ncbi-acc-download"
    sra_download_tool: str = "fastq-dump"    # "fastq-dump" or "fasterq-dump"
    max_retries: int = 3
    retry_delay: int = 5
    timeout: int = 1200                        # increased for SRA downloads
    max_concurrent_downloads: int = 4
    max_concurrent_assemblies: int = 2        # CPU‑intensive, keep low
    max_concurrent_amr: int = 2

    # NCBI email (optional, may be required)
    ncbi_email: Optional[str] = None

    # Assembly settings
    assembler: str = "shovill"                # or "spades", "unicycler"
    shovill_options: str = "--trim --cpus 1 --force"  # added --force to overwrite existing directory
    min_contig_count: int = 500                # flag assemblies with too many contigs

    # AMR tool settings
    amr_tool: str = "amrfinderplus"
    amrfinderplus_path: Optional[str] = None
    resfinder_path: Optional[str] = None
    resfinder_db_path: Optional[str] = None

    # AMRFinderPlus parameters
    amr_ident_min: float = 0.9
    amr_coverage_min: float = 0.5
    amr_organism: str = "Escherichia"          # Important: use "Escherichia", not "Escherichia coli"

    # ResFinder parameters
    resfinder_identity: float = 0.9
    resfinder_coverage: float = 0.6
    resfinder_species: str = "Escherichia coli"

    # Logging
    log_level: str = "INFO"
    log_file: Optional[Path] = Path("./data/processed/download.log")


# -------------------- Main Downloader Class --------------------
class GenomeAMRProcessor:
    """
    Enhanced pipeline: downloads pre‑assembled genomes OR downloads SRA reads,
    assembles them, then runs AMR detection.
    """

    def __init__(self, config: GenomeDownloaderConfig):
        self.config = config
        self._setup_logging()
        self._ensure_directories()

        # Initialize status tracking (extended)
        self.status = self._load_status()
        self.accessions_df = None

        # Conda environment detection
        self.conda_prefix = os.environ.get("CONDA_PREFIX")
        if self.conda_prefix:
            self.conda_bin = Path(self.conda_prefix) / "bin"
            self.logger.info(f"Conda environment detected: {self.conda_prefix}")
        else:
            self.conda_bin = None
            self.logger.info("No conda environment detected, relying on system PATH")

        self.logger.info("GenomeAMRProcessor initialized with config: %s", config)

    def _get_executable_path(self, exe_name: str) -> str:
        if self.conda_bin:
            full_path = self.conda_bin / exe_name
            if full_path.exists():
                return str(full_path)
        return exe_name

    def _setup_logging(self):
        log_format = '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
        logging.basicConfig(level=self.config.log_level, format=log_format,
                            handlers=[logging.StreamHandler(sys.stdout)])
        if self.config.log_file:
            self.config.log_file.parent.mkdir(parents=True, exist_ok=True)
            file_handler = logging.FileHandler(self.config.log_file)
            file_handler.setFormatter(logging.Formatter(log_format))
            logging.getLogger().addHandler(file_handler)
        self.logger = logging.getLogger(self.__class__.__name__)

    def _ensure_directories(self):
        self.config.output_dir.mkdir(parents=True, exist_ok=True)
        self.config.amr_results_dir.mkdir(parents=True, exist_ok=True)
        self.config.reads_dir.mkdir(parents=True, exist_ok=True)
        self.config.assembly_dir.mkdir(parents=True, exist_ok=True)
        self.config.status_file.parent.mkdir(parents=True, exist_ok=True)

    def _load_status(self) -> Dict:
        """Load status from JSON, ensuring all required keys exist."""
        default_status = {
            "downloaded": [],
            "reads_downloaded": [],
            "assembled": [],
            "failed_download": [],
            "failed_assembly": [],
            "amr_completed": [],
            "last_run": None,
            "total_genomes": 0
        }
        if self.config.status_file.exists():
            try:
                with open(self.config.status_file, 'r') as f:
                    loaded = json.load(f)
                default_status.update(loaded)
                # Ensure all keys exist (especially new ones)
                for key in default_status:
                    if key not in loaded:
                        if key.endswith(('downloaded', 'assembled', 'completed', 'failed')):
                            default_status[key] = []
            except json.JSONDecodeError:
                self.logger.warning("Status file corrupted, starting fresh")
        return default_status

    def _save_status(self):
        self.status["last_run"] = time.strftime("%Y-%m-%d %H:%M:%S")
        with open(self.config.status_file, 'w') as f:
            json.dump(self.status, f, indent=2)

    def load_accessions(self) -> pd.DataFrame:
        if not self.config.genome_accessions_file.exists():
            raise FileNotFoundError(f"Accessions file not found: {self.config.genome_accessions_file}")

        self.accessions_df = pd.read_csv(self.config.genome_accessions_file)
        self.status["total_genomes"] = len(self.accessions_df)
        self._save_status()
        self.logger.info(f"Loaded {len(self.accessions_df)} genomes")
        return self.accessions_df

    # -------------------- Download Methods (pre‑assembled) --------------------
    def download_with_ncbi_genome_download(self, accession: str, output_dir: Path) -> bool:
        try:
            base_acc = accession.split('.')[0]
            exe = self._get_executable_path("ncbi-genome-download")
            cmd = [
                exe,
                "--section", "genbank",
                "--format", self.config.assembly_format,
                "--output-folder", str(output_dir),
                "--parallel", "1",
                "--flat-output",
                "--verbose",
                "--uri", "https",
                "--taxids", "562",
                base_acc
            ]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=self.config.timeout)
            if result.returncode == 0:
                downloaded_files = list(output_dir.glob(f"*{base_acc}*.fna.gz"))
                downloaded_files.extend(list(output_dir.glob(f"*{base_acc}*.fna")))
                if downloaded_files:
                    target_file = output_dir / f"{accession}.fna.gz"
                    shutil.move(str(downloaded_files[0]), str(target_file))
                    return True
            else:
                self.logger.error(f"ncbi-genome-download stderr: {result.stderr}")
            return False
        except Exception as e:
            self.logger.error(f"Error downloading {accession}: {e}")
            return False

    def download_with_ncbi_acc_download(self, accession: str, output_dir: Path) -> bool:
        try:
            output_file = output_dir / f"{accession}.fna"
            if output_file.exists() and output_file.stat().st_size > 1000:
                return True
            exe = self._get_executable_path("ncbi-acc-download")
            cmd = [exe, "--format", "fasta", "--out", str(output_file), "--verbose"]
            if self.config.ncbi_email:
                os.environ["NCBI_EMAIL"] = self.config.ncbi_email
            cmd.append(accession)
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=self.config.timeout)
            if result.returncode == 0 and output_file.exists():
                with open(output_file, 'rb') as f_in:
                    with gzip.open(str(output_file) + ".gz", 'wb') as f_out:
                        shutil.copyfileobj(f_in, f_out)
                output_file.unlink()
                return True
            else:
                self.logger.error(f"ncbi-acc-download stderr: {result.stderr}")
            return False
        except Exception as e:
            self.logger.error(f"Error downloading {accession}: {e}")
            return False

    def download_with_datasets(self, accession: str, genome_id: str) -> bool:
        genome_dir = self.config.output_dir / genome_id
        genome_dir.mkdir(exist_ok=True)
        zip_path = genome_dir / f"{accession}.zip"
        expected_fasta = genome_dir / f"{accession}.fna"
        if expected_fasta.exists():
            return True
        try:
            exe = self._get_executable_path("datasets")
            cmd = [
                exe, "download", "genome", "accession", accession,
                "--include", "genome",
                "--filename", str(zip_path)
            ]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=self.config.timeout)
            if result.returncode != 0:
                self.logger.error(f"datasets download failed for {accession}: {result.stderr}")
                return False
            with zipfile.ZipFile(zip_path, 'r') as zip_ref:
                fna_files = [f for f in zip_ref.namelist() if f.endswith('.fna')]
                if not fna_files:
                    self.logger.error(f"No .fna file found in {zip_path}")
                    return False
                zip_ref.extract(fna_files[0], genome_dir)
                extracted = genome_dir / fna_files[0]
                extracted.rename(expected_fasta)
            zip_path.unlink()
            return True
        except Exception as e:
            self.logger.error(f"Error downloading {accession} with datasets: {e}")
            return False

    def download_preassembled_genome(self, accession: str, genome_id: str) -> bool:
        genome_dir = self.config.output_dir / genome_id
        genome_dir.mkdir(exist_ok=True)
        for attempt in range(self.config.max_retries):
            try:
                self.logger.info(f"Downloading pre‑assembled {genome_id} (accession: {accession}), attempt {attempt+1}")
                if self.config.download_tool == "ncbi-genome-download":
                    success = self.download_with_ncbi_genome_download(accession, genome_dir)
                elif self.config.download_tool == "ncbi-acc-download":
                    success = self.download_with_ncbi_acc_download(accession, genome_dir)
                elif self.config.download_tool == "datasets":
                    success = self.download_with_datasets(accession, genome_id)
                else:
                    raise ValueError(f"Unknown download tool: {self.config.download_tool}")

                if success:
                    self.status["downloaded"].append(genome_id)
                    self._save_status()
                    return True
            except Exception as e:
                self.logger.error(f"Error downloading {genome_id}: {e}")
            if attempt < self.config.max_retries - 1:
                time.sleep(self.config.retry_delay * (2 ** attempt))
        self.status["failed_download"].append(genome_id)
        self._save_status()
        return False

    # -------------------- SRA read download --------------------
    def download_sra_reads(self, sra_accession: str, genome_id: str) -> bool:
        reads_dir = self.config.reads_dir / genome_id
        reads_dir.mkdir(exist_ok=True)

        if genome_id in self.status["reads_downloaded"]:
            self.logger.debug(f"SRA reads for {genome_id} already downloaded")
            return True

        exe = self._get_executable_path(self.config.sra_download_tool)
        # For fastq-dump: use --split-files for paired-end, --gzip to compress
        # For fasterq-dump: use --split-files, output is not compressed, so we'll compress later
        cmd = [exe, "--split-files", "--outdir", str(reads_dir), sra_accession]
        if "fastq-dump" in exe:
            cmd.insert(1, "--gzip")
        # For fasterq-dump, we'll add --threads 2 for speed (adjust as needed)
        if "fasterq-dump" in exe:
            cmd.insert(1, "--threads")
            cmd.insert(2, "2")
            # fasterq-dump produces uncompressed fastq, we'll gzip them after

        for attempt in range(self.config.max_retries):
            try:
                self.logger.info(f"Downloading SRA {sra_accession} for {genome_id}, attempt {attempt+1}")
                result = subprocess.run(cmd, capture_output=True, text=True, timeout=self.config.timeout)
                if result.returncode == 0:
                    # For fasterq-dump, compress the resulting fastq files
                    if "fasterq-dump" in exe:
                        for f in reads_dir.glob("*.fastq"):
                            with open(f, 'rb') as f_in:
                                with gzip.open(str(f) + ".gz", 'wb') as f_out:
                                    shutil.copyfileobj(f_in, f_out)
                            f.unlink()
                    # Verify at least one fastq.gz file exists
                    if any(reads_dir.glob("*.fastq.gz")):
                        self.status["reads_downloaded"].append(genome_id)
                        self._save_status()
                        return True
                else:
                    self.logger.error(f"{self.config.sra_download_tool} stderr: {result.stderr}")
            except Exception as e:
                self.logger.error(f"Error downloading SRA for {genome_id}: {e}")
            if attempt < self.config.max_retries - 1:
                time.sleep(self.config.retry_delay * (2 ** attempt))

        self.status["failed_download"].append(genome_id)
        self._save_status()
        return False

    # -------------------- Assembly --------------------
    def assemble_genome(self, genome_id: str) -> Optional[Path]:
        reads_dir = self.config.reads_dir / genome_id
        if not reads_dir.exists():
            self.logger.error(f"Reads directory not found for {genome_id}")
            return None

        # Find read files
        read_files = list(reads_dir.glob("*.fastq.gz"))
        if not read_files:
            self.logger.error(f"No read files for {genome_id}")
            return None

        # Determine if paired‑end
        if len(read_files) >= 2:
            r1 = reads_dir / f"{genome_id}_1.fastq.gz"
            r2 = reads_dir / f"{genome_id}_2.fastq.gz"
            if not (r1.exists() and r2.exists()):
                # fallback: use first two files as R1/R2
                r1, r2 = sorted(read_files)[:2]
            pair_args = ["--R1", str(r1), "--R2", str(r2)]
        else:
            r1 = read_files[0]
            pair_args = ["--R1", str(r1)]

        assembly_out = self.config.assembly_dir / genome_id
        # Remove existing assembly directory to avoid Shovill's "already exists" error
        if assembly_out.exists():
            self.logger.warning(f"Removing existing assembly directory: {assembly_out}")
            shutil.rmtree(assembly_out)

        # Skip if already assembled (but we just removed it, so this won't happen)
        if genome_id in self.status["assembled"]:
            self.logger.debug(f"Assembly for {genome_id} already exists")
            return assembly_out / "contigs.fa"

        exe = self._get_executable_path("shovill")
        cmd = [
            exe,
            "--outdir", str(assembly_out),
            *pair_args,
            "--cpus", "1",               # each process uses 1 CPU; parallelism via executor
            "--ram", "4",                 # GB, adjust as needed
        ] + self.config.shovill_options.split()

        for attempt in range(self.config.max_retries):
            try:
                self.logger.info(f"Assembling {genome_id}, attempt {attempt+1}")
                result = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)  # 1h timeout
                contigs = assembly_out / "contigs.fa"
                if result.returncode == 0 and contigs.exists():
                    # Optional: check contig count
                    with open(contigs) as f:
                        contig_count = sum(1 for line in f if line.startswith('>'))
                    if contig_count > self.config.min_contig_count:
                        self.logger.warning(f"{genome_id} has {contig_count} contigs, may be low quality")
                    self.status["assembled"].append(genome_id)
                    self._save_status()
                    # Optionally delete reads to save space
                    shutil.rmtree(reads_dir)
                    return contigs
                else:
                    self.logger.error(f"Shovill failed for {genome_id}: {result.stderr}")
            except Exception as e:
                self.logger.error(f"Error assembling {genome_id}: {e}")
            if attempt < self.config.max_retries - 1:
                time.sleep(self.config.retry_delay * (2 ** attempt))

        self.status["failed_assembly"].append(genome_id)
        self._save_status()
        return None

    # -------------------- AMR Detection --------------------
    def run_amrfinderplus(self, genome_id: str, fasta_path: Path) -> Optional[Path]:
        output_file = self.config.amr_results_dir / f"{genome_id}.tsv"
        if genome_id in self.status["amr_completed"] and output_file.exists():
            return output_file

        exe = self._get_executable_path("amrfinder")
        if not shutil.which(exe) and not Path(exe).exists():
            self.logger.error(f"AMRFinderPlus executable not found: {exe}")
            return None

        cmd = [
            exe,
            "-n", str(fasta_path),
            "-o", str(output_file),
            "--plus",
            "--ident_min", str(self.config.amr_ident_min),
            "--coverage_min", str(self.config.amr_coverage_min),
            "--organism", self.config.amr_organism
        ]
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=self.config.timeout)
            if result.returncode == 0 and output_file.exists():
                self.status["amr_completed"].append(genome_id)
                self._save_status()
                return output_file
            else:
                self.logger.error(f"AMRFinderPlus failed for {genome_id}: {result.stderr}")
                return None
        except Exception as e:
            self.logger.error(f"Error running AMRFinderPlus for {genome_id}: {e}")
            return None

    def run_resfinder(self, genome_id: str, fasta_path: Path) -> Optional[Path]:
        output_dir = self.config.amr_results_dir / genome_id
        output_dir.mkdir(exist_ok=True)
        result_file = output_dir / "ResFinder_results_tab.txt"
        if genome_id in self.status["amr_completed"] and result_file.exists():
            return result_file

        if self.conda_bin:
            python_exe = str(self.conda_bin / "python")
        else:
            python_exe = "python"

        try:
            cmd = [
                python_exe, "-m", "resfinder",
                "-ifa", str(fasta_path),
                "-o", str(output_dir),
                "-s", self.config.resfinder_species,
                "--acquired",
                "-l", str(self.config.resfinder_coverage),
                "-t", str(self.config.resfinder_identity)
            ]
            if self.config.resfinder_db_path:
                cmd.extend(["-db_res", self.config.resfinder_db_path])

            result = subprocess.run(cmd, capture_output=True, text=True, timeout=self.config.timeout * 2)
            if result.returncode == 0:
                self.status["amr_completed"].append(genome_id)
                self._save_status()
                return result_file
            else:
                self.logger.error(f"ResFinder failed for {genome_id}: {result.stderr}")
                return None
        except Exception as e:
            self.logger.error(f"Error running ResFinder for {genome_id}: {e}")
            return None

    # -------------------- Pipeline Orchestration --------------------
    def process_genome(self, row) -> Dict[str, Any]:
        genome_id = str(row['Genome ID'])
        assembly_acc = row.get('best_assembly_accession')
        sra_acc = row.get('SRA Accession')

        result = {"genome_id": genome_id, "success": False, "fasta": None, "error": None}

        # Step 1: Obtain assembly FASTA
        fasta_path = None
        if pd.notna(assembly_acc):
            if genome_id not in self.status["downloaded"]:
                ok = self.download_preassembled_genome(assembly_acc, genome_id)
                if not ok:
                    result["error"] = "Failed to download pre‑assembled genome"
                    return result
            genome_dir = self.config.output_dir / genome_id
            fasta_candidates = list(genome_dir.glob("*.fna")) + list(genome_dir.glob("*.fna.gz"))
            if fasta_candidates:
                fasta_path = fasta_candidates[0]
            else:
                result["error"] = "Downloaded but FASTA not found"
                return result

        elif pd.notna(sra_acc):
            if genome_id not in self.status["reads_downloaded"]:
                ok = self.download_sra_reads(sra_acc, genome_id)
                if not ok:
                    result["error"] = "Failed to download SRA reads"
                    return result
            if genome_id not in self.status["assembled"]:
                fasta_path = self.assemble_genome(genome_id)
                if not fasta_path:
                    result["error"] = "Assembly failed"
                    return result
            else:
                fasta_path = self.config.assembly_dir / genome_id / "contigs.fa"
                if not fasta_path.exists():
                    result["error"] = "Assembly missing despite status"
                    return result
        else:
            result["error"] = "No assembly accession or SRA accession"
            return result

        # Step 2: Run AMR detection
        if self.config.amr_tool == "amrfinderplus":
            amr_result = self.run_amrfinderplus(genome_id, fasta_path)
        else:
            amr_result = self.run_resfinder(genome_id, fasta_path)

        if amr_result:
            result["success"] = True
            result["amr_file"] = amr_result
        else:
            result["error"] = "AMR detection failed"

        return result

    def run_full_pipeline(self, max_genomes: Optional[int] = None) -> Dict[str, Any]:
        self.logger.info("Starting full genome processing pipeline")

        self.load_accessions()
        all_genomes = self.accessions_df.to_dict('records')

        if max_genomes:
            all_genomes = all_genomes[:max_genomes]

        self.logger.info(f"Processing {len(all_genomes)} genomes")

        results = []
        with ThreadPoolExecutor(max_workers=self.config.max_concurrent_downloads) as executor:
            future_to_genome = {executor.submit(self.process_genome, row): row for row in all_genomes}
            with tqdm(total=len(all_genomes), desc="Processing genomes") as pbar:
                for future in as_completed(future_to_genome):
                    res = future.result()
                    results.append(res)
                    pbar.update(1)

        successful = sum(1 for r in results if r["success"])
        self.logger.info(f"Processing complete: {successful}/{len(results)} successful")

        if self.config.amr_tool == "amrfinderplus":
            feature_matrix = self.create_amrfinderplus_matrix()
        else:
            feature_matrix = self.create_resfinder_matrix()

        return {
            "success": True,
            "processed": len(results),
            "successful": successful,
            "feature_matrix": feature_matrix,
            "feature_matrix_path": self.config.feature_matrix_path,
            "output_dir": self.config.output_dir
        }

    # -------------------- Feature Matrix Creation --------------------
    def create_amrfinderplus_matrix(self) -> pd.DataFrame:
        gene_matrix = {}
        result_files = list(self.config.amr_results_dir.glob("*.tsv"))
        for tsv_file in tqdm(result_files, desc="Parsing AMR results"):
            genome_id = tsv_file.stem
            try:
                df = pd.read_csv(tsv_file, sep='\t', comment='#')
                if 'Gene symbol' in df.columns:
                    genes = df['Gene symbol'].dropna().unique()
                elif 'Element name' in df.columns:
                    genes = df['Element name'].dropna().unique()
                else:
                    continue
                for gene in genes:
                    if pd.notna(gene) and gene.strip():
                        gene_matrix[(genome_id, gene.strip())] = 1
            except Exception as e:
                self.logger.error(f"Error parsing {tsv_file}: {e}")
        if gene_matrix:
            series = pd.Series(gene_matrix)
            df_features = series.unstack(fill_value=0)
            df_features.index.name = 'Genome ID'
            df_features.to_parquet(self.config.feature_matrix_path)
            self.logger.info(f"Saved feature matrix with {len(df_features)} genomes and {len(df_features.columns)} genes")
            return df_features
        else:
            self.logger.warning("No features found")
            return pd.DataFrame()

    def create_resfinder_matrix(self) -> pd.DataFrame:
        gene_matrix = {}
        for genome_dir in tqdm(list(self.config.amr_results_dir.iterdir()), desc="Parsing ResFinder results"):
            if not genome_dir.is_dir():
                continue
            genome_id = genome_dir.name
            result_file = genome_dir / "ResFinder_results_tab.txt"
            if result_file.exists():
                try:
                    df = pd.read_csv(result_file, sep='\t')
                    if 'Resistance gene' in df.columns:
                        genes = df['Resistance gene'].dropna().unique()
                    elif 'Gene' in df.columns:
                        genes = df['Gene'].dropna().unique()
                    else:
                        continue
                    for gene in genes:
                        if pd.notna(gene) and gene.strip():
                            gene_matrix[(genome_id, gene.strip())] = 1
                except Exception as e:
                    self.logger.error(f"Error parsing {result_file}: {e}")
        if gene_matrix:
            series = pd.Series(gene_matrix)
            df_features = series.unstack(fill_value=0)
            df_features.index.name = 'Genome ID'
            df_features.to_parquet(self.config.feature_matrix_path)
            return df_features
        else:
            return pd.DataFrame()

    def merge_with_phenotype(self, phenotype_path: Path) -> pd.DataFrame:
        phenotype = pd.read_parquet(phenotype_path)
        if not self.config.feature_matrix_path.exists():
            self.logger.error(f"Feature matrix not found: {self.config.feature_matrix_path}")
            return phenotype
        features = pd.read_parquet(self.config.feature_matrix_path)
        merged = phenotype.merge(features, left_on='Genome ID', right_index=True, how='left')
        output_path = phenotype_path.parent / "phenotype_with_features.parquet"
        merged.to_parquet(output_path)
        self.logger.info(f"Saved merged phenotype with features to {output_path}")
        return merged


# -------------------- Example Usage --------------------
if __name__ == "__main__":
    config = GenomeDownloaderConfig(
        genome_accessions_file=Path("./data/processed/genome_accessions.csv"),
        output_dir=Path("./data/genomes"),
        amr_results_dir=Path("./data/amr_results"),
        feature_matrix_path=Path("./data/processed/genome_features.parquet"),
        status_file=Path("./data/processed/download_status.json"),
        log_file=Path("./data/processed/download.log"),
        download_tool="datasets",
        sra_download_tool="fastq-dump",   # can change to "fasterq-dump" if installed
        assembler="shovill",
        amr_tool="amrfinderplus",
        max_concurrent_downloads=4,
        max_concurrent_assemblies=2,
        max_concurrent_amr=2,
        amr_ident_min=0.9,
        amr_coverage_min=0.5,
        amr_organism="Escherichia",
        shovill_options="--trim --cpus 1 --force",  # --force added
        timeout=1200,   # 20 minutes for SRA downloads
    )

    processor = GenomeAMRProcessor(config)
    results = processor.run_full_pipeline()   # test with a few

    if results["success"]:
        print(f"\nPipeline completed successfully!")
        print(f"Processed: {results['processed']}, Successful: {results['successful']}")
        phenotype_path = Path("./data/processed/phenotype.parquet")
        if phenotype_path.exists():
            merged = processor.merge_with_phenotype(phenotype_path)
            print(f"Merged data shape: {merged.shape}")
    else:
        print(f"\nPipeline failed: {results.get('error', 'Unknown error')}")