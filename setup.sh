#!/bin/bash

# Sets up the CAMP Single-Species Assembly module:
#   1. Locates or installs the base CAMP conda environment.
#   2. Locates or installs four auxiliary conda environments:
#        autocycler   – Autocycler consensus assembler
#        lr_assemblers – Flye, miniasm, minipolish, Raven, Canu, minimap2, samtools
#        unicycler    – Unicycler hybrid assembler
#        quast        – QUAST assembly QC
#   3. Asks for the path to the Autocycler assembler wrapper scripts
#        (flye.sh, miniasm.sh, raven.sh, canu.sh).
#   4. Creates workflow/ext/scripts/ and copies canu_ctg_coverage.sh there.
#   5. Writes configs/parameters.yaml with all resolved paths.
#   6. Writes configs/samples.csv with the correct column headers.


# --- Functions ---


show_welcome() {
    clear
    echo ""
    sleep 0.2
    echo " ____  _             _        ____                  _            "
    sleep 0.2
    echo "/ ___|(_)_ __   __ _| | ___  / ___| _ __   ___  ___(_) ___  ___ "
    sleep 0.2
    echo "\___ \| | '_ \ / _\` | |/ _ \ \___ \| '_ \ / _ \/ __| |/ _ \/ __|"
    sleep 0.2
    echo " ___) | | | | | (_| | |  __/  ___) | |_) |  __/ (__| |  __/\__ \\"
    sleep 0.2
    echo "|____/|_|_| |_|\__, |_|\___| |____/| .__/ \___|\___|_|\___||___/"
    sleep 0.2
    echo "                |___/               |_|                          "
    sleep 0.5
    echo ""
    echo "🌲🏕️  WELCOME TO CAMP SETUP! 🏕️🌲"
    echo "===================================================="
    echo ""
    echo "   🏕️  Configuring Conda Environments"
    echo "       for CAMP Single-Species Assembly"
    echo ""
    echo "   🔥 Let's get everything set up properly!"
    echo ""
    echo "===================================================="
    echo ""
}


# Locate or install the base CAMP environment
find_install_camp_env() {
    if conda env list 2>/dev/null | grep -q "$DEFAULT_CONDA_ENV_DIR/camp"; then
        echo "✅ The main CAMP environment is already installed in $DEFAULT_CONDA_ENV_DIR."
    else
        echo "🚀 Installing the main CAMP environment in $DEFAULT_CONDA_ENV_DIR/camp ..."
        conda create --prefix "$DEFAULT_CONDA_ENV_DIR/camp" \
            -c conda-forge -c bioconda \
            biopython blast bowtie2 bumpversion click click-default-group \
            cookiecutter jupyter matplotlib numpy pandas samtools \
            scikit-learn scipy seaborn snakemake umap-learn upsetplot
        echo "✅ The main CAMP environment has been installed successfully!"
    fi
}


# Locate or install a single-package conda environment
# Usage: find_install_conda_env <env_name> <channel_flags_and_packages>
find_install_conda_env() {
    local ENV_NAME="$1"
    shift
    local PACKAGES="$@"

    if conda env list 2>/dev/null | grep -q "$DEFAULT_CONDA_ENV_DIR/$ENV_NAME"; then
        echo "✅ The $ENV_NAME environment is already installed in $DEFAULT_CONDA_ENV_DIR."
    else
        echo "🚀 Installing $ENV_NAME in $DEFAULT_CONDA_ENV_DIR/$ENV_NAME ..."
        conda create --prefix "$DEFAULT_CONDA_ENV_DIR/$ENV_NAME" $PACKAGES
        echo "✅ $ENV_NAME installed successfully!"
    fi
}


# Ask for a directory path that must already exist
# Usage: ask_existing_dir <display_name> <hint>  →  sets ASKED_DIR
ask_existing_dir() {
    local NAME="$1"
    local HINT="$2"
    ASKED_DIR=""
    while true; do
        read -p "📂 Enter the path to your $NAME (e.g. $HINT): " ASKED_DIR
        if [[ -d "$ASKED_DIR" ]]; then
            echo "✅ $NAME set to: $ASKED_DIR"
            return
        else
            echo "⚠️  Directory not found: $ASKED_DIR. Please check and try again."
        fi
    done
}


# --- Initialise ---

show_welcome

MODULE_WORK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DEFAULT_CONDA_ENV_DIR="${DEFAULT_CONDA_ENV_DIR:-$(
    which -a conda | tail -1 \
        | awk -F'/' 'BEGIN{OFS="/"}{$(NF-1)=""; NF--; print}'
)envs}"


# --- Conda environments ---

find_install_camp_env

# autocycler  (pinned to <=0.4.0 for script compatibility)
find_install_conda_env autocycler \
    -c conda-forge -c bioconda "autocycler<=0.4.0"

# lr_assemblers  (Flye + miniasm + minipolish + Raven + Canu + minimap2 + samtools)
find_install_conda_env lr_assemblers \
    -c conda-forge -c bioconda \
    flye miniasm minipolish raven-assembler canu minimap2 samtools

# unicycler  (pulls in SPAdes, Bowtie2, Pilon automatically)
find_install_conda_env unicycler \
    -c conda-forge -c bioconda unicycler

# quast
find_install_conda_env quast \
    -c conda-forge -c bioconda quast

echo ""
echo "✅ All conda environments are in place!"
echo ""


# --- Autocycler wrapper scripts (v0.4.0) ---

AUTOCYCLER_TAG="v0.4.0"
EXT_PATH="$MODULE_WORK_DIR/workflow/ext"
AUTOCYCLER_SCRIPTS_DIR="$EXT_PATH/scripts"

echo "🛠️  Downloading Autocycler assembler wrapper scripts ($AUTOCYCLER_TAG) ..."

if [[ -f "$AUTOCYCLER_SCRIPTS_DIR/flye.sh" ]]; then
    echo "✅ Autocycler scripts already present at $AUTOCYCLER_SCRIPTS_DIR"
else
    mkdir -p "$AUTOCYCLER_SCRIPTS_DIR"
    TARBALL="$EXT_PATH/autocycler_${AUTOCYCLER_TAG}.tar.gz"
    wget \
        "https://github.com/rrwick/Autocycler/archive/refs/tags/${AUTOCYCLER_TAG}.tar.gz" \
        -O "$TARBALL"
    tar -xzf "$TARBALL" \
        --strip-components=2 \
        -C "$AUTOCYCLER_SCRIPTS_DIR" \
        --wildcards \
        "Autocycler-${AUTOCYCLER_TAG#v}/scripts/*.sh" \
        "Autocycler-${AUTOCYCLER_TAG#v}/scripts/canu_trim.py"
    rm -f "$TARBALL"
    chmod +x "$AUTOCYCLER_SCRIPTS_DIR"/*.sh "$AUTOCYCLER_SCRIPTS_DIR"/canu_trim.py
    echo "✅ Autocycler scripts installed at $AUTOCYCLER_SCRIPTS_DIR"
fi


# --- ext/scripts directory ---

SCRIPTS_PATH="$AUTOCYCLER_SCRIPTS_DIR"

COV_SCRIPT="$SCRIPTS_PATH/canu_ctg_coverage.sh"
if [[ ! -f "$COV_SCRIPT" ]]; then
    echo "⚠️  $COV_SCRIPT not found — the repo may be incomplete."
    exit 1
else
    chmod +x "$COV_SCRIPT"
    echo "✅ canu_ctg_coverage.sh found at $COV_SCRIPT"
fi


# --- Generate configs/parameters.yaml ---

PARAMS_FILE="$MODULE_WORK_DIR/configs/parameters.yaml"
echo ""
echo "🚀 Writing $PARAMS_FILE ..."

cat > "$PARAMS_FILE" <<EOL
#'''Parameters config.'''#

ext:                    '$EXT_PATH'
conda_prefix:           '$DEFAULT_CONDA_ENV_DIR'


# --- general --- #

# 'autocycler'  : long-read-only assembly via Autocycler
# 'unicycler'   : hybrid short+long read assembly via Unicycler
# 'both'        : run both pipelines on every sample
mode:                   'both'

min_read_len_kbp:       1           # Min Nanopore read length in kbp (e.g. 1 = 1000 bp)
min_final_ctg_size:     100000      # Min contig size kept in the final filtered assembly (bp)


# --- autocycler --- #

# Path to the directory containing the Autocycler assembler wrapper scripts
# (flye.sh, miniasm.sh, raven.sh, canu.sh).  Autocycler provides these at
# https://github.com/rrwick/Autocycler/tree/main/scripts
autocycler_scripts_dir: '$AUTOCYCLER_SCRIPTS_DIR'

# Comma-separated list of assemblers to use for subsampled assemblies.
# Supported values: flye, miniasm, raven, canu
assemblers:             'flye,miniasm,raven,canu'

max_base_cov:           250         # Upper coverage threshold for contig filtering
min_ctg_cov:            50          # Lower coverage threshold for contig filtering
min_ctg_size:           100000      # Min contig size for the large-contig filter (bp)
EOL

echo "✅ configs/parameters.yaml written."


# --- Generate configs/samples.csv ---

SAMPLES_FILE="$MODULE_WORK_DIR/configs/samples.csv"
echo ""
echo "🚀 Writing $SAMPLES_FILE ..."

cat > "$SAMPLES_FILE" <<EOL
sample_name,long_reads,illumina_fwd,illumina_rev,ref_fasta,long_read_asm
example_species,/path/to/long_reads.fastq.gz,/path/to/illumina_1.fastq.gz,/path/to/illumina_2.fastq.gz,/path/to/ref.fna,
EOL

echo "✅ configs/samples.csv written."


# --- Generate configs/resources.yaml ---

RESOURCES_FILE="$MODULE_WORK_DIR/configs/resources.yaml"
echo ""
echo "🚀 Writing $RESOURCES_FILE ..."

cat > "$RESOURCES_FILE" <<EOL
#'''Computational resource config.'''#


# --- read filtering --- #

filter_reads_threads:       4
filter_reads_mem_mb:        8000


# --- subsample parameter calculation --- #

subsample_params_threads:   1
subsample_params_mem_mb:    8000


# --- subsampling (autocycler subsample) --- #

subsample_threads:          8
subsample_mem_mb:           32000


# --- per-subsample assembly (flye / miniasm / raven / canu) --- #

assemble_threads:           32
assemble_mem_mb:            200000


# --- contig coverage extraction (canu: minimap2 + samtools) --- #

canu_coverage_threads:      16
canu_coverage_mem_mb:       64000


# --- autocycler compress / cluster / trim / resolve / combine --- #

autocycler_threads:         32
autocycler_mem_mb:          64000


# --- unicycler hybrid assembly --- #

unicycler_threads:          32
unicycler_mem_mb:           200000


# --- quast assembly comparison --- #

quast_threads:              8
quast_mem_mb:               16000
EOL

echo "✅ configs/resources.yaml written."


# --- Generate test_data/parameters.yaml ---

TEST_DATA_DIR="$MODULE_WORK_DIR/test_data"
mkdir -p "$TEST_DATA_DIR"
TEST_PARAMS_FILE="$TEST_DATA_DIR/parameters.yaml"
echo ""
echo "🚀 Writing $TEST_PARAMS_FILE ..."

cat > "$TEST_PARAMS_FILE" <<EOL
#'''Parameters config — test dataset.'''#

ext:                    '$EXT_PATH'
conda_prefix:           '$DEFAULT_CONDA_ENV_DIR'


# --- general --- #

mode:                   'both'

min_read_len_kbp:       1
min_final_ctg_size:     100000


# --- autocycler --- #

autocycler_scripts_dir: '$AUTOCYCLER_SCRIPTS_DIR'

assemblers:             'flye,miniasm,raven,canu'

max_base_cov:           250
min_ctg_cov:            50
min_ctg_size:           100000
EOL

echo "✅ test_data/parameters.yaml written."


# --- Generate test_data/resources.yaml ---

TEST_RESOURCES_FILE="$TEST_DATA_DIR/resources.yaml"
echo ""
echo "🚀 Writing $TEST_RESOURCES_FILE ..."

cat > "$TEST_RESOURCES_FILE" <<EOL
#'''Computational resource config — test dataset.'''#


# --- read filtering --- #

filter_reads_threads:       2
filter_reads_mem_mb:        4000


# --- subsample parameter calculation --- #

subsample_params_threads:   1
subsample_params_mem_mb:    4000


# --- subsampling (autocycler subsample) --- #

subsample_threads:          4
subsample_mem_mb:           8000


# --- per-subsample assembly (flye / miniasm / raven / canu) --- #

assemble_threads:           8
assemble_mem_mb:            32000


# --- contig coverage extraction (canu: minimap2 + samtools) --- #

canu_coverage_threads:      4
canu_coverage_mem_mb:       8000


# --- autocycler compress / cluster / trim / resolve / combine --- #

autocycler_threads:         8
autocycler_mem_mb:          16000


# --- unicycler hybrid assembly --- #

unicycler_threads:          8
unicycler_mem_mb:           32000


# --- quast assembly comparison --- #

quast_threads:              4
quast_mem_mb:               8000
EOL

echo "✅ test_data/resources.yaml written."


# --- Generate test_data/samples.csv ---

TEST_SAMPLES_FILE="$TEST_DATA_DIR/samples.csv"
echo ""
echo "🚀 Writing $TEST_SAMPLES_FILE ..."

cat > "$TEST_SAMPLES_FILE" <<EOL
sample_name,long_reads,illumina_fwd,illumina_rev,ref_fasta,long_read_asm
GCF_025151535,$TEST_DATA_DIR/GCF_025151535_long.fastq.gz,$TEST_DATA_DIR/GCF_025151535_1.fastq.gz,$TEST_DATA_DIR/GCF_025151535_2.fastq.gz,$TEST_DATA_DIR/GCF_025151535_ref.fna.gz,
EOL

echo "✅ test_data/samples.csv written."

echo ""
echo "🎯 Setup complete! You can now test the workflow using `python $MODULE_WORK_DIR/workflow/single-species-assembly.py test"
echo ""