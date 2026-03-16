#!/bin/bash
# canu_ctg_coverage.sh
# Map Nanopore reads to a Canu assembly with minimap2; compute per-contig mean
# depth with samtools; output a filtered, size-sorted CSV.
#
# Usage:
#   canu_ctg_coverage.sh <assembly.fasta> <reads.fastq[.gz]> <out_dir> \
#                        <min_cov> <max_cov> <circular_flag> <threads>
#
# Arguments:
#   assembly.fasta   Canu assembly FASTA
#   reads.fastq[.gz] Nanopore reads used to assemble (plain or gzipped FASTQ)
#   out_dir          Directory to write output files
#   min_cov          Minimum mean contig depth (exclusive)
#   max_cov          Maximum mean contig depth (exclusive)
#   circular_flag    Reserved (unused); pass 0
#   threads          Number of threads for minimap2 / samtools
#
# Output:
#   <out_dir>/<basename>.final.csv
#   Columns: contig_name,mean_depth,contig_length
#   Filtered to min_cov < mean_depth < max_cov, sorted by contig_length descending

set -euo pipefail

FASTA="$1"
READS="$2"
OUT_DIR="$3"
MIN_COV="$4"
MAX_COV="$5"
# $6 = circular flag — reserved, unused
THREADS="$7"

BASE=$(basename "$FASTA" .fasta)
OUT_CSV="${OUT_DIR}/${BASE}.final.csv"
TMP_BAM="${OUT_DIR}/${BASE}.tmp.bam"

mkdir -p "$OUT_DIR"

# Map reads to assembly (ONT preset), sort, and index
minimap2 -ax map-ont -t "$THREADS" "$FASTA" "$READS" 2>/dev/null \
    | samtools sort -@ "$THREADS" -o "$TMP_BAM"
samtools index "$TMP_BAM"

# samtools coverage columns (1-based):
#   1=rname  2=startpos  3=endpos  4=numreads  5=covbases
#   6=coverage(%)  7=meandepth  8=meanbaseq  9=meanmapq
#
# endpos == contig length for a full-contig mapping
samtools coverage "$TMP_BAM" \
    | awk -v min_cov="$MIN_COV" -v max_cov="$MAX_COV" \
        'NR > 1 {
            cov = $7 + 0;
            if (cov > min_cov && cov < max_cov)
                print $1 "," cov "," $3
        }' \
    | sort -t',' -k3 -rn \
    > "$OUT_CSV"

rm -f "$TMP_BAM" "${TMP_BAM}.bai"
