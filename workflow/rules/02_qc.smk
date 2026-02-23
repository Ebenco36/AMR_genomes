# workflow/rules/02_qc.smk
"""
Assembly QC: N50, L50, GC%, contigs, total length.
MultiQC summary.
"""
import sys, os
sys.path.insert(0, os.getcwd())
import json
from snakemake.shell import shell
from snakemake.io import expand

# -------------------------------------------------------------------
def get_ecor72_qc_targets(wildcards):
    from workflow.scripts.utils import get_ecor72_accessions
    checkpoint_out = checkpoints.prepare_ecoli_ecor72.get().output.samples
    accessions = get_ecor72_accessions(checkpoint_out)
    return expand("results/qc/ecoli/{acc}/assembly_stats.json", acc=accessions)

# -------------------------------------------------------------------
rule assembly_stats:
    """Compute assembly statistics without Biopython (pure Python)."""
    input:
        fasta = "data/genomes/ecoli/assemblies/{accession}.fna"
    output:
        stats = "results/qc/ecoli/{accession}/assembly_stats.json"
    params:
        accession = "{accession}"
    run:
        outdir = os.path.dirname(output.stats)
        shell("mkdir -p {outdir}")
        
        # Index FASTA (creates .fai)
        shell("samtools faidx {input.fasta}")
        
        # Parse .fai
        fai = input.fasta + ".fai"
        lengths = []
        with open(fai) as f:
            for line in f:
                parts = line.strip().split()
                lengths.append(int(parts[1]))
        lengths = sorted(lengths, reverse=True)
        total_bp = sum(lengths)
        
        # Estimate GC from first 1Mb (pure Python)
        gc_count = 0
        bases = 0
        with open(input.fasta) as f:
            seq = ""
            for line in f:
                if line.startswith(">"):
                    if seq:
                        bases += len(seq)
                        gc_count += seq.upper().count('G') + seq.upper().count('C')
                        seq = ""
                else:
                    seq += line.strip()
                if bases > 1_000_000:
                    break
        gc_content = (gc_count / bases) * 100 if bases > 0 else 0
        
        # N50 / L50
        half = total_bp / 2
        cum = 0
        n50 = 0
        l50 = 0
        for i, l in enumerate(lengths):
            cum += l
            if cum >= half:
                n50 = l
                l50 = i + 1
                break
        
        stats_dict = {
            "accession": params.accession,
            "total_bp": total_bp,
            "contigs": len(lengths),
            "n50": n50,
            "l50": l50,
            "gc_percent": round(gc_content, 4),
        }
        with open(output.stats, "w") as f:
            json.dump(stats_dict, f)

# -------------------------------------------------------------------
rule multiqc_ecoli:
    input:
        get_ecor72_qc_targets
    output:
        report = "results/qc/ecoli/multiqc_report.html"
    run:
        shell("multiqc results/qc/ecoli -o results/qc/ecoli -n multiqc_report.html")

# -------------------------------------------------------------------
rule qc_ecor72:
    input:
        get_ecor72_qc_targets
    output:
        touch("results/qc/ecoli/ecor72_qc.done")