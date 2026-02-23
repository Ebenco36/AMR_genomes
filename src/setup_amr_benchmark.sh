#!/usr/bin/env bash

# =============================================================================
#  AMR Benchmark Environment Setup Script (Local Conda Env)
#  =============================================================================
#  This script installs Miniconda (if needed) and creates a complete environment
#  in the current directory at ./.conda_env with Python 3.9.
#
#  Tools installed (all inside .conda_env):
#    - ncbi-genome-download (pip)
#    - ncbi-acc-download    (pip)
#    - NCBI Datasets CLI    (conda)
#    - AMRFinderPlus        (conda)
#    - ResFinder            (pip)
#    - ResFinder databases  (git clone into ~/.resfinder_db)
#    - SRA Tools            (conda)
#    - Shovill + dependencies (conda)
#    - Environment variables for ResFinder
#
#  Supported platforms: Linux, macOS, Windows (via WSL or Git Bash)
# =============================================================================

set -e
set -u

# ------------------------------  Colour output  ------------------------------
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

print_info()  { echo -e "${BLUE}[INFO]${NC} $1"; }
print_success(){ echo -e "${GREEN}[SUCCESS]${NC} $1"; }
print_warning(){ echo -e "${YELLOW}[WARNING]${NC} $1"; }
print_error()  { echo -e "${RED}[ERROR]${NC} $1"; }

# ------------------------------  Helper functions  ---------------------------
check_command() {
    if ! command -v "$1" &> /dev/null; then
        return 1
    fi
    return 0
}

detect_os() {
    if [[ "$OSTYPE" == "linux-gnu"* ]]; then
        echo "linux"
    elif [[ "$OSTYPE" == "darwin"* ]]; then
        echo "macos"
    elif [[ "$OSTYPE" == "cygwin" ]] || [[ "$OSTYPE" == "msys" ]] || [[ "$OSTYPE" == "win32" ]]; then
        echo "windows"
    else
        echo "unknown"
    fi
}

# ------------------------------  Main script  --------------------------------
main() {
    print_info "Starting AMR benchmark environment setup..."
    print_info "Environment will be created in: $(pwd)/.conda_env"

    OS=$(detect_os)
    print_info "Detected OS: $OS"

    # ----------  Prerequisites  ----------
    if [[ "$OS" == "windows" ]]; then
        print_warning "Windows detected. This script works best in WSL (Windows Subsystem for Linux) or Git Bash."
    fi

    if ! check_command "curl" && ! check_command "wget"; then
        print_error "Neither 'curl' nor 'wget' found. Please install one of them and re-run."
        exit 1
    fi

    if ! check_command "git"; then
        print_error "Git is not installed. Please install git (e.g., 'sudo apt install git' on Ubuntu, 'brew install git' on macOS)."
        exit 1
    fi

    # ----------  Install Miniconda if missing  ----------
    if ! check_command "conda"; then
        print_info "Conda not found. Installing Miniconda..."
        if [[ "$OS" == "linux" ]]; then
            INSTALLER_URL="https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh"
        elif [[ "$OS" == "macos" ]]; then
            if [[ $(uname -m) == "arm64" ]]; then
                INSTALLER_URL="https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh"
            else
                INSTALLER_URL="https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh"
            fi
        else
            INSTALLER_URL="https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh"
        fi

        INSTALLER="/tmp/miniconda_installer.sh"
        if check_command "curl"; then
            curl -L "$INSTALLER_URL" -o "$INSTALLER"
        else
            wget -O "$INSTALLER" "$INSTALLER_URL"
        fi

        bash "$INSTALLER" -b -p "$HOME/miniconda3"
        rm "$INSTALLER"

        eval "$("$HOME/miniconda3/bin/conda" shell.bash hook)"
        conda init
        print_success "Miniconda installed."
    else
        print_info "Conda already installed."
    fi

    # ----------  Create conda environment in project directory  ----------
    ENV_PATH="$(pwd)/.conda_env"
    PYTHON_VERSION="3.9"   # Use Python 3.9 for bioconda compatibility

    if [ -d "$ENV_PATH" ]; then
        print_warning "Conda environment at '$ENV_PATH' already exists. Updating packages..."
    else
        print_info "Creating conda environment at '$ENV_PATH' with Python $PYTHON_VERSION..."
        conda create -y -p "$ENV_PATH" python="$PYTHON_VERSION"
    fi

    # Activate the environment
    CONDA_BASE=$(conda info --base)
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$ENV_PATH"
    print_success "Conda environment activated: $ENV_PATH"

    # ----------  Configure conda channels  ----------
    conda config --add channels defaults
    conda config --add channels bioconda
    conda config --add channels conda-forge
    conda config --set channel_priority strict

    # ----------  Install pip packages  ----------
    print_info "Installing pip packages (ncbi-genome-download, ncbi-acc-download, resfinder)..."
    pip install --upgrade pip
    pip install ncbi-genome-download ncbi-acc-download resfinder pandas biopython openpyxl pyarrow scikit-learn matplotlib seaborn plotly jupyterlab joblib requests tqdm snakemake pytest

    # ----------  Install conda packages  ----------
    print_info "Installing conda packages (AMRFinderPlus, NCBI Datasets CLI, SRA tools, Shovill)..."
    conda install -y -c bioconda -c conda-forge ncbi-amrfinderplus
    conda install -y -c conda-forge ncbi-datasets-cli
    conda install -y -c bioconda sra-tools shovill seqtk trimmomatic

    # ----------  Update AMRFinderPlus database  ----------
    print_info "Updating AMRFinderPlus database..."
    amrfinder -U

    # ----------  Clone ResFinder databases  ----------
    print_info "Cloning ResFinder databases into ~/.resfinder_db ..."
    RESFINDER_DB_DIR="$HOME/.resfinder_db"
    mkdir -p "$RESFINDER_DB_DIR"

    if [ ! -d "$RESFINDER_DB_DIR/resfinder_db" ]; then
        git clone https://bitbucket.org/genomicepidemiology/resfinder_db.git "$RESFINDER_DB_DIR/resfinder_db"
    else
        print_warning "resfinder_db already exists, pulling updates..."
        git -C "$RESFINDER_DB_DIR/resfinder_db" pull
    fi

    if [ ! -d "$RESFINDER_DB_DIR/pointfinder_db" ]; then
        git clone https://bitbucket.org/genomicepidemiology/pointfinder_db.git "$RESFINDER_DB_DIR/pointfinder_db"
    else
        print_warning "pointfinder_db already exists, pulling updates..."
        git -C "$RESFINDER_DB_DIR/pointfinder_db" pull
    fi

    # ----------  Set environment variables for ResFinder  ----------
    print_info "Setting environment variables for ResFinder..."
    export CGE_RESFINDER_RESGENE_DB="$RESFINDER_DB_DIR/resfinder_db"
    export CGE_RESFINDER_RESPOINT_DB="$RESFINDER_DB_DIR/pointfinder_db"

    # Add to shell profile for future sessions
    SHELL_PROFILE=""
    if [[ "$SHELL" == *"zsh"* ]]; then
        SHELL_PROFILE="$HOME/.zshrc"
    elif [[ "$SHELL" == *"bash"* ]]; then
        if [[ -f "$HOME/.bashrc" ]]; then
            SHELL_PROFILE="$HOME/.bashrc"
        elif [[ -f "$HOME/.bash_profile" ]]; then
            SHELL_PROFILE="$HOME/.bash_profile"
        fi
    fi

    if [[ -n "$SHELL_PROFILE" ]]; then
        if ! grep -q "CGE_RESFINDER_RESGENE_DB" "$SHELL_PROFILE"; then
            echo "export CGE_RESFINDER_RESGENE_DB=\"$RESFINDER_DB_DIR/resfinder_db\"" >> "$SHELL_PROFILE"
            echo "export CGE_RESFINDER_RESPOINT_DB=\"$RESFINDER_DB_DIR/pointfinder_db\"" >> "$SHELL_PROFILE"
            print_success "Environment variables added to $SHELL_PROFILE"
        else
            print_warning "Environment variables already present in $SHELL_PROFILE"
        fi
    else
        print_warning "Could not detect shell profile. Please manually add:"
        echo "export CGE_RESFINDER_RESGENE_DB=\"$RESFINDER_DB_DIR/resfinder_db\""
        echo "export CGE_RESFINDER_RESPOINT_DB=\"$RESFINDER_DB_DIR/pointfinder_db\""
    fi

    # ----------  Final verification  ----------
    print_info "Verifying installations..."
    echo "----------------------------------------"
    echo "Python version:       $(python --version)"
    echo "ncbi-genome-download: $(ncbi-genome-download --version 2>&1 | head -n1)"
    echo "ncbi-acc-download:    $(ncbi-acc-download --version 2>&1 | head -n1)"
    echo "NCBI Datasets CLI:    $(datasets --version 2>&1 | head -n1)"
    echo "AMRFinderPlus:        $(amrfinder --version 2>&1 | head -n1)"
    echo "ResFinder:            $(python -m resfinder --version 2>&1 | head -n1)"
    echo "ResFinder DB gene:    $CGE_RESFINDER_RESGENE_DB"
    echo "ResFinder DB point:   $CGE_RESFINDER_RESPOINT_DB"
    echo "fastq-dump:           $(fastq-dump --version 2>&1 | head -n1)"
    echo "shovill:              $(shovill --version 2>&1 | head -n1)"
    echo "----------------------------------------"

    print_success "Setup complete!"
    print_info "To activate the environment in future sessions, run:"
    echo "   conda activate $(pwd)/.conda_env"
    echo ""
    print_info "Then run your Python script (e.g., GenomeAMRProcessor.py) – all tools will be available."
    echo ""
    print_info "If you just installed conda, you may need to restart your shell or run:"
    echo "   source ~/.bashrc   # or ~/.zshrc"

    conda deactivate
}

main