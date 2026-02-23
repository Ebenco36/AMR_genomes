# Genome AMR Feature Extraction Pipeline

A robust, resumable pipeline for downloading bacterial genomes (pre‑assembled or from SRA reads), assembling them (if needed), and detecting antimicrobial resistance (AMR) genes using **AMRFinderPlus** or **ResFinder**. The final output is a binary feature matrix (genomes × AMR genes) ready for machine learning or comparative genomics.

---

## Features

- **Dual input support**: accepts either assembly accessions (e.g., GCF_00012345.1) or SRA run accessions (e.g., SRR1234567).
- **Automatic assembly**: if SRA reads are provided, runs **Shovill** (SPAdes wrapper) to produce a draft genome.
- **AMR gene detection**: integrates **AMRFinderPlus** or **ResFinder** with configurable identity/coverage thresholds.
- **Resumable processing**: tracks progress in a JSON status file – can be interrupted and restarted without redoing completed steps.
- **Concurrent downloads**: uses thread pools to download multiple genomes/SRA runs in parallel (I/O‑bound).
- **Configurable everything**: paths, tool names, retry logic, assembly options, AMR parameters – all via a dataclass.
- **Feature matrix generation**: parses AMR results into a binary presence/absence matrix (Parquet format).
- **Phenotype integration**: can merge the feature matrix with an existing phenotype table.

---

## Requirements

### System dependencies
The pipeline assumes the following tools are installed and available in your `PATH` (or in the active conda environment):

- **For pre‑assembled genomes** (choose one):
  - `ncbi-genome-download`
  - `ncbi-acc-download`
  - `datasets` (NCBI command-line tools)

- **For SRA downloads** (choose one):
  - `fastq-dump` (from SRA Toolkit)
  - `fasterq-dump` (from SRA Toolkit)

- **For assembly** (if using SRA):
  - `shovill` (which requires `spades`, `megahit`, `skesa`, etc. – Shovill handles dependencies)

- **For AMR detection** (choose one):
  - `amrfinder` (AMRFinderPlus)
  - `resfinder` (Python package)

All tools must be compatible and executable. It is highly recommended to install them in a **conda environment** (see below).

### Python packages
- Python ≥ 3.8
- `pandas`
- `numpy`
- `tqdm`
- `pyarrow` (for Parquet I/O)

Install with:
```bash
pip install pandas numpy tqdm pyarrow
```

---

## Installation

1. **Clone or copy** the script into your project (e.g., `genome_amr_pipeline.py`).

2. **Create a conda environment** with all required tools (example):
   ```bash
   conda create -n amr_pipeline python=3.10
   conda activate amr_pipeline
   conda install -c conda-forge -c bioconda ncbi-datasets-cli sra-tools shovill amrfinderplus resfinder pandas numpy tqdm pyarrow
   ```
   *Adjust channels and package names according to your system.*

3. **Verify** that each tool works:
   ```bash
   datasets --version
   fastq-dump --version
   shovill --help
   amrfinder --help
   ```

---

## Configuration

All settings are managed by the `GenomeDownloaderConfig` dataclass. Edit the parameters in the `__main__` section (or create your own instance) before running.

Key configuration options:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `genome_accessions_file` | CSV file with columns `Genome ID`, `best_assembly_accession`, `SRA Accession` (at least one accession per row) | `./data/processed/genome_accessions.csv` |
| `output_dir` | Where downloaded assemblies (FASTA) are stored | `./data/genomes` |
| `reads_dir` | Temporary directory for SRA FASTQ files | `./data/reads` |
| `assembly_dir` | Directory for assembled genomes (from SRA) | `./data/assemblies` |
| `amr_results_dir` | Output directory for AMR results (TSV files or subfolders) | `./data/amr_results` |
| `feature_matrix_path` | Final Parquet file with binary AMR gene matrix | `./data/processed/genome_features.parquet` |
| `status_file` | JSON file for resuming progress | `./data/processed/download_status.json` |
| `download_tool` | Tool for pre‑assembled genomes: `"datasets"`, `"ncbi-genome-download"`, or `"ncbi-acc-download"` | `"datasets"` |
| `sra_download_tool` | Tool for SRA: `"fastq-dump"` or `"fasterq-dump"` | `"fastq-dump"` |
| `assembler` | Only `"shovill"` is currently implemented | `"shovill"` |
| `amr_tool` | `"amrfinderplus"` or `"resfinder"` | `"amrfinderplus"` |
| `max_concurrent_downloads` | Number of parallel downloads | 4 |
| `max_concurrent_assemblies` | (Reserved for future use) | 2 |
| `max_concurrent_amr` | (Reserved for future use) | 2 |
| `amr_ident_min` | Minimum identity for AMR gene detection (AMRFinderPlus) | 0.9 |
| `amr_coverage_min` | Minimum coverage for AMR gene detection (AMRFinderPlus) | 0.5 |
| `amr_organism` | Organism for AMRFinderPlus (e.g., `"Escherichia"`) | `"Escherichia"` |
| `shovill_options` | Additional command‑line arguments for Shovill (e.g., `"--trim --cpus 1 --force"`) | `"--trim --cpus 1 --force"` |
| `timeout` | Timeout in seconds for download/AMR steps (SRA downloads may need longer) | 1200 |

**Note**: The configuration currently lacks an `assembly_format` attribute – if you use `ncbi-genome-download`, you may need to add it manually (e.g., `assembly_format: str = "fasta"`).

---

## Input File Format

The input CSV must contain at least the column `Genome ID`. Additionally, for each genome you must provide **either** a `best_assembly_accession` **or** an `SRA Accession` (or both). The pipeline will prioritise the assembly accession if present.

Example (`genome_accessions.csv`):

```csv
Genome ID,best_assembly_accession,SRA Accession
ECO001,GCF_00012345.1,
ECO002,,SRR1234567
ECO003,GCF_00067890.2,SRR7654321
```

- `Genome ID`: a unique identifier for your sample (used in filenames and directories).
- `best_assembly_accession`: NCBI assembly accession (e.g., `GCF_00012345.1`).
- `SRA Accession`: NCBI SRA run accession (e.g., `SRR1234567`).

---

## Usage

### Basic run
Modify the configuration in the `__main__` block (or create a separate script) and then execute:

```bash
python genome_amr_pipeline.py
```

The pipeline will:
1. Load the accessions file.
2. Process each genome (download, assemble if needed, run AMR detection).
3. Generate a feature matrix at `feature_matrix_path`.
4. Optionally merge with a phenotype file (if available).

### Limiting the number of genomes
Pass `max_genomes` to `run_full_pipeline()` for testing:
```python
results = processor.run_full_pipeline(max_genomes=5)
```

### Resuming after interruption
Simply run the same command again. The pipeline checks the status file (`download_status.json`) and skips already‑completed steps.

### Merging with phenotype data
If you have a phenotype Parquet file (with a `Genome ID` column), you can merge it with the feature matrix:
```python
merged = processor.merge_with_phenotype(Path("./data/processed/phenotype.parquet"))
```

---

## Outputs

- **Downloaded assemblies** (pre‑assembled): stored in `output_dir/<Genome ID>/` as `<accession>.fna` or `.fna.gz`.
- **SRA reads** (temporary): stored in `reads_dir/<Genome ID>/` as `*.fastq.gz`. These are **deleted after successful assembly** to save space.
- **Assembled genomes** (from SRA): stored in `assembly_dir/<Genome ID>/contigs.fa`.
- **AMR results**:
  - For AMRFinderPlus: one TSV file per genome in `amr_results_dir/<Genome ID>.tsv`.
  - For ResFinder: a subfolder `amr_results_dir/<Genome ID>/` containing `ResFinder_results_tab.txt`.
- **Feature matrix**: Parquet file with genomes as rows and AMR genes as columns (binary 0/1).
- **Status file**: JSON tracking which genomes have been processed.
- **Log file**: if configured, detailed logs are written to `log_file`.

---

## Important Notes / Caveats

- The pipeline **does not keep the original SRA files** – only FASTQ extracts, and those are deleted after assembly. If you need to retain reads, modify the code.
- Assembly is performed with **Shovill** using `--cpus 1` per process. Concurrency is managed by the thread pool; ensure total concurrent assemblies × 1 CPU does not exceed your available cores.
- The status file can become large if processing thousands of genomes (lists are stored). This is acceptable for moderate‑scale projects.
- Some tool command lines may need adjustments depending on versions. Test with a single genome first.
- The configuration currently lacks an `assembly_format` attribute – if you use `ncbi-genome-download`, you must add it to the dataclass (e.g., `assembly_format: str = "fasta"`).
- For `ncbi-genome-download`, the accession is stripped of its version (e.g., `GCF_00012345.1` → `GCF_00012345`). This may cause mismatches; consider using the full accession with `ncbi-acc-download` or `datasets` instead.

---

## Troubleshooting

- **`FileNotFoundError` for accessions file**: Ensure the path in `genome_accessions_file` is correct.
- **Tool not found**: If using a conda environment, the script automatically prepends `$CONDA_PREFIX/bin`. Otherwise, ensure the tools are in your `PATH`.
- **SRA download fails**: Increase `timeout` or reduce `max_concurrent_downloads`. Some SRA runs are large and may need more time.
- **Assembly fails**: Check the Shovill logs (printed to stderr). Common issues: insufficient memory, corrupted reads, or missing dependencies.
- **AMR detection fails**: Verify that the AMR database is installed and up‑to‑date (for AMRFinderPlus, run `amrfinder -u`).

---

## License

This script is provided as-is under the MIT License. Feel free to modify and use it in your own projects.

---

## Contributing

Issues and pull requests are welcome. If you encounter bugs or have suggestions for improvements, please open an issue on the repository.