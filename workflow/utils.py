'''Utilities for the CAMP Single-Species Assembly module.'''


# --- Workflow setup --- #


import gzip
import math
import os
from os import makedirs, symlink
from os.path import abspath, exists, join
import pandas as pd
import shutil
import yaml


def get_conda_prefix(yaml_file):
    """Load conda_prefix from parameters.yaml."""
    with open(yaml_file, 'r') as f:
        config = yaml.safe_load(f)
    return config.get('conda_prefix', 'Not Found')


def ingest_samples(samples, tmp, mode='both'):
    """Symlink input files into the tmp directory and return the sample-name list.

    samples.csv columns
    -------------------
    sample_name  : index
    long_reads   : Long reads (always required)
    illumina_fwd : Short reads R1  (required for unicycler / both)
    illumina_rev : Short reads R2  (required for unicycler / both)
    ref_fasta    : Reference FASTA (required for autocycler / both; accessed
                   via lambda in the Snakefile, NOT symlinked here)
    long_read_asm: Pre-existing long-read assembly for Unicycler (optional)
    """
    df = pd.read_csv(samples, header=0, index_col=0)
    s = list(df.index)
    for sname, row in zip(s, df.itertuples()):
        # Long reads – always required
        _maybe_symlink(str(row.long_reads), join(tmp, sname + '_long.fastq.gz'))

        # Unicycler-path inputs
        if mode in ('unicycler', 'both'):
            if hasattr(row, 'illumina_fwd') and _is_valid(row.illumina_fwd):
                _maybe_symlink(str(row.illumina_fwd), join(tmp, sname + '_1.fastq.gz'))
            if hasattr(row, 'illumina_rev') and _is_valid(row.illumina_rev):
                _maybe_symlink(str(row.illumina_rev), join(tmp, sname + '_2.fastq.gz'))
    return s


def _is_valid(value):
    """Return True if value is a non-null, non-empty string."""
    if value is None:
        return False
    try:
        return not pd.isna(value) and str(value).strip() != ''
    except (TypeError, ValueError):
        return bool(value)


def _maybe_symlink(src, dst):
    """Create a symlink dst → src if dst does not already exist."""
    if not exists(dst):
        symlink(abspath(src), dst)


def check_make(d):
    if not exists(d):
        makedirs(d)


class Workflow_Dirs:
    '''Management of the working directory tree.'''
    OUT = ''
    TMP = ''
    LOG = ''

    def __init__(self, work_dir, module):
        self.OUT = join(work_dir, 'single-species-assembly')
        self.TMP = join(work_dir, 'tmp')
        self.LOG = join(work_dir, 'logs')

        check_make(self.OUT)
        out_dirs = [
            '1_subsamples',
            '2_assemblies',
            '2_unicycler',
            '3_autocycler',
            'final_reports',
        ]
        for d in out_dirs:
            check_make(join(self.OUT, d))

        check_make(self.TMP)

        check_make(self.LOG)
        log_dirs = ['autocycler', 'assemblies', 'unicycler', 'quast']
        for d in log_dirs:
            check_make(join(self.LOG, d))


# --- Autocycler subsampling helpers --- #


def compute_genome_size(ref_fa):
    """Return the total number of non-header bases in a FASTA file (plain or gzipped)."""
    size = 0
    opener = gzip.open if str(ref_fa).endswith('.gz') else open
    with opener(ref_fa, 'rt') as fh:
        for line in fh:
            if not line.startswith('>'):
                size += len(line.strip())
    return size


def count_fastq_bases(fastq_gz):
    """Return the total number of bases in a (possibly gzipped) FASTQ file."""
    total = 0
    opener = gzip.open if _is_gzipped(fastq_gz) else open
    with opener(fastq_gz, 'rt') as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                total += len(line.strip())
    return total


def _is_gzipped(path):
    with open(path, 'rb') as fh:
        return fh.read(2) == b'\x1f\x8b'


def _calc_min_depth_eq(m, x, y):
    """Equation solved for the minimum per-subsample depth (from calc_min_depth.py)."""
    return (m * math.log2(4 * x / m)) / 2 - y


def compute_subsample_params(ref_cov):
    """Compute subsampling parameters from the total reference coverage.

    Replicates the logic in autoautocycler.sh steps 2A–2B.

    Parameters
    ----------
    ref_cov : float
        Coverage of the filtered long-read dataset over the reference genome.

    Returns
    -------
    target_depth : float
        Target per-subsample coverage depth.
    num_subsamples : int
        Number of subsampled datasets to create.
    min_base_cov : int
        Minimum per-read-depth passed to ``autocycler subsample``.
    """
    # Determine target subset depth
    if ref_cov >= 400:
        target_depth = ref_cov / 3
    elif ref_cov >= 360:
        target_depth = ref_cov / 2
    elif ref_cov >= 280:
        target_depth = 200.0
    elif ref_cov >= 240:
        target_depth = 170.0
    elif ref_cov >= 200:
        target_depth = 140.0
    else:
        target_depth = ref_cov

    # Solve for minimum base coverage using scipy (mirrors calc_min_depth.py)
    try:
        from scipy.optimize import fsolve
        import numpy as np

        def _eq(m, x, y):
            return (m * np.log2(4 * x / m)) / 2 - y

        m_solution = fsolve(_eq, 60, args=(ref_cov, target_depth))[0]
        min_base_cov = max(1, int(m_solution))
    except ImportError:
        # Fallback: use a simple proportion if scipy is unavailable
        min_base_cov = max(1, int(target_depth * 0.8))

    num_subsamples = max(1, math.ceil(ref_cov / target_depth))
    return target_depth, num_subsamples, min_base_cov


# --- CLI helpers --- #


def cleanup_files(work_dir, df):
    smps = list(df.index)
    module_dir = join(work_dir, 'single-species-assembly')
    for d in ['1_subsamples', '2_assemblies']:
        for s in smps:
            sample_dir = join(module_dir, d, s)
            if os.path.isdir(sample_dir):
                shutil.rmtree(sample_dir)


def print_cmds(f):
    fi = [l for l in f.split('\n') if l != '']
    write = False
    with open('commands.sh', 'w') as f_out:
        for l in fi:
            if 'rule' in l:
                f_out.write('# ' + l.strip().replace('rule ', '').replace(':', '') + '\n')
            if 'wildcards' in l:
                f_out.write('# ' + l.strip().replace('wildcards: ', '') + '\n')
            if 'resources' in l:
                write = True
                l = ''
            if '[' in l:
                write = False
            if write:
                f_out.write(l.strip() + '\n')
            if 'rule make_config' in l:
                break
