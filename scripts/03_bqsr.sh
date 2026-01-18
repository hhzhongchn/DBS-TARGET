#!/usr/bin/env bash
set -euo pipefail

############################################
# Base Quality Score Recalibration (BQSR)
# 1. BaseRecalibrator
# 2. ApplyBQSR
############################################

IN_BAM=$1
REFERENCE=$2
KNOWN_SITES=$3        # comma-separated VCFs
OUTDIR=$4
SAMPLE_ID=$5

if [ "$#" -lt 5 ]; then
    echo "Usage:"
    echo "  bash 03_bqsr.sh <input.bam> <reference.fa> <known_sites.vcf[,vcf]> <outdir> <sample_id>"
    exit 1
fi

mkdir -p "${OUTDIR}"

RECAL_TABLE="${OUTDIR}/${SAMPLE_ID}.recal.table"
BQSR_BAM="${OUTDIR}/${SAMPLE_ID}.bqsr.bam"

############################################
# 1. BaseRecalibrator
############################################
gatk BaseRecalibrator \
    -R "${REFERENCE}" \
    $(for vcf in ${KNOWN_SITES//,/ }; do echo "--known-sites ${vcf}"; done) \
    -I "${IN_BAM}" \
    -O "${RECAL_TABLE}"

############################################
# 2. ApplyBQSR
############################################
gatk ApplyBQSR \
    -R "${REFERENCE}" \
    -I "${IN_BAM}" \
    --bqsr-recal-file "${RECAL_TABLE}" \
    -O "${BQSR_BAM}"

samtools index "${BQSR_BAM}"
