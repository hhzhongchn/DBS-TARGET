#!/usr/bin/env bash
set -euo pipefail

############################################
# Variant calling using VarDict
############################################

BAM=$1
REFERENCE=$2
TARGET_BED=$3
OUTDIR=$4
SAMPLE_ID=$5
THREADS=${6:-8}

if [ "$#" -lt 5 ]; then
    echo "Usage:"
    echo "  bash 04_variant_calling_vardict.sh <input.bam> <reference.fa> <targets.bed> <outdir> <sample_id> [threads]"
    exit 1
fi

mkdir -p "${OUTDIR}"

VCF_OUT="${OUTDIR}/${SAMPLE_ID}.vardict.vcf"

############################################
# VarDict variant calling
############################################
VarDict \
    -G "${REFERENCE}" \
    -f 0.001 \
    -N "${SAMPLE_ID}" \
    -b "${BAM}" \
    "${TARGET_BED}" \
| teststrandbias.R \
| var2vcf_valid.pl \
    -N "${SAMPLE_ID}" \
    -E \
    > "${VCF_OUT}"
