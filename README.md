# CAMP Single-Species Assembly

[![Documentation Status](https://img.shields.io/readthedocs/camp_single-species-assembly)](https://camp-documentation.readthedocs.io/en/latest/single-species-assembly.html)
![Version](https://img.shields.io/badge/version-0.1.0-brightgreen)

## Overview

This module is designed to function as both a standalone single-species genome assembly pipeline and as a component of the larger CAMP metagenomics analysis pipeline. It is self-contained (versioned conda environments, interactive setup) and seamlessly compatible with other CAMP modules (standardised input/output config files).

The module supports three assembly modes:

- **`autocycler`** — long-read-only assembly. Nanopore reads are filtered, subsampled into *N* independent datasets, assembled independently by up to four assemblers (Flye, miniasm, Raven, Canu), and reconciled into a consensus assembly by [Autocycler](https://github.com/rrwick/Autocycler). The best single-assembler result is also reported.
- **`unicycler`** — hybrid short + long read assembly via [Unicycler](https://github.com/rrwick/Unicycler).
- **`both`** *(default)* — runs both pipelines on every sample and compares all three assemblies (Autocycler consensus, Unicycler hybrid, best single-assembler) with QUAST.

### Pipeline steps

| Step | Rule(s) | Description |
|------|---------|-------------|
| 1 | `filter_long_reads` | Discard Nanopore reads shorter than `min_read_len_kbp` kb |
| 2A | `compute_subsample_params` | Estimate genome coverage; compute subsampling depth and count |
| 2B | `subsample_reads` | Produce *N* subsampled FASTQ files via `autocycler subsample` |
| 3 | `assemble_gfa` / `assemble_canu` | Assemble each subsample with Flye, miniasm, Raven, and/or Canu |
| 4A–4C | `extract_*_coverage` | Extract per-contig coverage from GFA tags (Flye/miniasm/Raven) or by minimap2 re-mapping (Canu) |
| 4D | `filter_large_ctgs` | Retain only contigs ≥ `min_ctg_size` bp |
| 4E | `summarize_coverage` | Aggregate per-assembler coverage statistics |
| 4F | `select_best_assembly` | Score assemblies by a composite metric (size, contig count, coverage uniformity, average contig size); copy the winner |
| 5 | `subset_assembly` / `subset_flye_assembly` | Subset raw assemblies to large contigs |
| 6 | `autocycler_compress` | Build a unitig graph from all filtered assemblies |
| 7 | `autocycler_cluster` | Cluster unitigs by similarity |
| 8 | `autocycler_trim` | Trim each cluster |
| 9 | `autocycler_resolve` | Resolve each cluster into a linear sequence |
| 10 | `autocycler_combine` | Combine resolved clusters into a final assembly |
| 11 | `unicycler_assembly` | Hybrid assembly (unicycler / both mode) |
| 12 | `quast` | Compare Autocycler, Unicycler, and best-single assemblies with QUAST |
| 13 | `make_config` | Write `final_reports/samples.csv` for downstream modules |

## Installation

### Install `conda`

If you don't already have `conda`, install [Miniforge](https://github.com/conda-forge/miniforge):

```bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh
conda init
source ~/.bashrc   # or source ~/.zshrc
```

### Set up the module

1. Clone the repository:
```bash
git clone https://github.com/Meta-CAMP/camp_single-species-assembly
cd camp_single-species-assembly
```

2. Run the interactive setup script. This installs all required conda environments, downloads the Autocycler assembler wrapper scripts (v0.4.0), and writes `configs/parameters.yaml`, `configs/resources.yaml`, `configs/samples.csv`, `test_data/parameters.yaml`, `test_data/resources.yaml`, and `test_data/samples.csv` with paths resolved to your system.
```bash
bash setup.sh
```

If `conda activate` is not recognised during setup, initialise conda first:
```bash
conda init
source ~/.bashrc   # or source ~/.zshrc
```

The following conda environments are installed by `setup.sh`:

| Environment | Contents |
|-------------|----------|
| `camp` | Core CAMP dependencies (Python, pandas, snakemake, etc.) |
| `autocycler` | Autocycler ≤ 0.4.0 |
| `lr_assemblers` | Flye, miniasm, minipolish, Raven, Canu, minimap2, samtools |
| `unicycler` | Unicycler (pulls in SPAdes, Bowtie2, Pilon) |
| `quast` | QUAST |

3. Copy `canu_ctg_coverage.sh` into `workflow/ext/scripts/` (this script is required for the Canu coverage extraction step and is not distributed with the module):
```bash
cp /path/to/canu_ctg_coverage.sh workflow/ext/scripts/
```

4. Verify the installation by running the included test dataset:
```bash
conda activate camp
python workflow/single-species-assembly.py test
```

## Using the Module

### Inputs

Provide a `samples.csv` with the following columns (see `configs/samples.csv` for a template):

| Column | Required | Description |
|--------|----------|-------------|
| `sample_name` | Always | Unique sample identifier |
| `long_reads` | Always | Path to Nanopore reads (`.fastq.gz`) |
| `illumina_fwd` | `unicycler` / `both` mode | Path to Illumina R1 (`.fastq.gz`) |
| `illumina_rev` | `unicycler` / `both` mode | Path to Illumina R2 (`.fastq.gz`) |
| `ref_fasta` | `autocycler` / `both` mode | Path to reference genome (`.fna` or `.fna.gz`) used for coverage estimation |
| `long_read_asm` | Optional | Path to a pre-existing long-read assembly for Unicycler; if absent and `mode = both`, the better of the Autocycler or best-single assembly is selected automatically |

### Outputs

All outputs are written under the specified working directory (`-d`):

```
<work_dir>/
├── single-species-assembly/
│   ├── 1_subsamples/           # Subsampled Nanopore FASTQ files
│   ├── 2_assemblies/           # Per-assembler assemblies, coverage CSVs, and scores
│   │   └── <sample>/
│   │       ├── best_assembly.fasta
│   │       └── assessment/
│   │           ├── overall.summary.csv
│   │           └── assembly_scores.csv
│   ├── 2_unicycler/            # Unicycler hybrid assemblies
│   ├── 3_autocycler/           # Autocycler consensus assemblies
│   └── final_reports/
│       ├── samples.csv         # Output config for downstream CAMP modules
│       └── quast/<sample>/     # QUAST comparison reports (report.tsv, report.html)
└── logs/
```

The `assembly_scores.csv` reports the four component scores and composite score used to select the best single-assembler result:

| Score | Description |
|-------|-------------|
| `S_size` | Assembly size relative to reference (peaks at 1.0 at reference size; 0 outside 75–120%) |
| `S_ctgs` | Contig count penalty (= 1 / num_contigs) |
| `S_cov` | Coverage uniformity (= 1 / (1 + CV), where CV = std / mean coverage) |
| `S_avg` | Mean contig size relative to reference (capped at 1.0) |
| `composite_score` | Geometric mean of the four components |

### Configuring the workflow

Edit `configs/parameters.yaml` to set the assembly mode and thresholds:

```yaml
mode:                   'both'       # 'autocycler', 'unicycler', or 'both'
min_read_len_kbp:       1            # Min Nanopore read length (kbp)
min_final_ctg_size:     100000       # Min contig size in final assembly (bp)
assemblers:             'flye,miniasm,raven,canu'
max_base_cov:           250          # Upper coverage threshold for contig filtering
min_ctg_cov:            50           # Lower coverage threshold for contig filtering
min_ctg_size:           100000       # Min contig size for large-contig filter (bp)
```

Edit `configs/resources.yaml` to adjust thread and memory allocations per rule.

### Running the workflow

#### Command line

```bash
conda activate camp
python /path/to/camp_single-species-assembly/workflow/single-species-assembly.py \
    -d /path/to/work/dir \
    -s /path/to/samples.csv \
    [-p /path/to/parameters.yaml] \
    [-r /path/to/resources.yaml] \
    [-c <cores>]
```

The default number of cores is 1 (sufficient for test data); use 16+ for real datasets.

#### Slurm cluster

```bash
sbatch -J jobname -o jobname.log << "EOF"
#!/bin/bash
conda activate camp
python /path/to/camp_single-species-assembly/workflow/single-species-assembly.py \
    --slurm \
    -d /path/to/work/dir \
    -s /path/to/samples.csv \
    [-p /path/to/parameters.yaml] \
    [-r /path/to/resources.yaml] \
    [-c <max_parallel_jobs>]
EOF
```

In Slurm mode, `-c` is the maximum number of simultaneously submitted `sbatch` jobs, not a core count. Each job requests the threads specified in `resources.yaml`.

### Visualising results

A Jupyter notebook (`Dataviz.ipynb`) is provided to plot:

1. **Assembly comparison** — grouped bar charts of key QUAST metrics (number of contigs, total length, N50, largest contig) for each assembly type per sample.
2. **Composite scores** — bar chart of the composite selection score for every assembler × subsample combination, coloured by assembler.
3. **Score components** — breakdown of S_size, S_ctgs, S_cov, and S_avg for the winning assembly of each sample.

Open the notebook and fill in the `work_dir`, `samples`, and `mode` variables in the **Customize here** cell, then run all cells.

### Cleaning up intermediate files

After verifying `final_reports/`, intermediate files (subsamples, per-assembler assemblies) can be removed:

```bash
conda activate camp
python /path/to/camp_single-species-assembly/workflow/single-species-assembly.py cleanup \
    -d /path/to/work/dir \
    -s /path/to/samples.csv
```

### Printing remaining commands (dry run)

```bash
conda activate camp
python /path/to/camp_single-species-assembly/workflow/single-species-assembly.py --dry_run \
    -d /path/to/work/dir \
    -s /path/to/samples.csv
```

## Module structure

```
camp_single-species-assembly/
├── configs/
│   ├── parameters.yaml           # Workflow parameters (written by setup.sh)
│   ├── resources.yaml            # Computational resource allocations (written by setup.sh)
│   └── samples.csv               # Sample sheet template (written by setup.sh)
├── test_data/
│   ├── GCF_025151535_long.fastq.gz      # Simulated Nanopore reads (30X, Segatella sp.)
│   ├── GCF_025151535_1.fastq.gz         # Simulated Illumina R1 (20X)
│   ├── GCF_025151535_2.fastq.gz         # Simulated Illumina R2 (20X)
│   ├── GCF_025151535_ref.fna.gz         # Reference genome
│   ├── parameters.yaml                  # Test parameters (written by setup.sh)
│   ├── resources.yaml                   # Reduced test resources (written by setup.sh)
│   └── samples.csv                      # Test sample sheet (written by setup.sh)
├── workflow/
│   ├── Snakefile
│   ├── single-species-assembly.py       # Click CLI wrapper
│   ├── utils.py                         # Utility functions
│   ├── __init__.py
│   └── ext/
│       ├── autocycler_scripts/          # Autocycler wrapper scripts (downloaded by setup.sh)
│       └── scripts/
│           └── canu_ctg_coverage.sh     # Canu coverage extraction script (user-supplied)
├── Dataviz.ipynb
└── setup.sh
```

## Credits

- Created with [Cookiecutter](https://github.com/cookiecutter/cookiecutter) as part of the [CAMP framework](https://github.com/Meta-CAMP).
- Free software: MIT License
- Documentation: https://camp-documentation.readthedocs.io/en/latest/single-species-assembly.html
