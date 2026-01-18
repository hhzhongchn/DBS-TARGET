#!/usr/bin/env bash
set -euo pipefail

############################################
# Insert size metrics using Picard
############################################

BAM=$1
OUTDIR=$2
PREFIX=$3

if [ "$#" -lt 3 ]; then
    echo "Usage:"
    echo "  bash 06_insert_size_metrics.sh <input.bam> <outdir> <prefix>"
    exit 1
fi

mkdir -p "${OUTDIR}"

picard CollectInsertSizeMetrics \
    I="${BAM}" \
    O="${OUTDIR}/${PREFIX}.insert_size_metrics.txt" \
    H="${OUTDIR}/${PREFIX}.insert_size_histogram.pdf"
