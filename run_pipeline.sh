#!/bin/bash
# Automatically activate the conda environment and run the processor

# Get the directory of this script
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"

# Activate conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$SCRIPT_DIR/.conda_env"

# Run the Python script
python -m src.summaries.GenomeAMRProcessor "$@"