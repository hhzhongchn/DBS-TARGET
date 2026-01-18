#!/usr/bin/env bash
set -euo pipefail

############################################
# FASTQ quality control
# 1. FastQC on raw reads
# 2. fastp trimming and filtering
# 3. FastQC on cleaned reads
############################################

RAW_FQ1=$1
RAW_FQ2=$2
OUTDIR=$3
THREADS=${4:-8}

if [ "$#" -lt 3 ]; then
    echo "Usage:"
    echo "  bash 01_fastq_qc.sh <raw_1.fq.gz> <raw_2.fq.gz> <outdir> [threads]"
    exit 1
fi

mkdir -p "${OUTDIR}/fastqc_raw" "${OUTDIR}/fastp" "${OUTDIR}/fastqc_clean"

############################################
# 1. FastQC on raw reads
############################################
fastqc \
    -t "${THREADS}" \
    -o "${OUTDIR}/fastqc_raw" \
    "${RAW_FQ1}" \
    "${RAW_FQ2}"

############################################
# 2. fastp
############################################
fastp \
    -i "${RAW_FQ1}" \
    -I "${RAW_FQ2}" \
    -o "${OUTDIR}/fastp/clean_1.fq.gz" \
    -O "${OUTDIR}/fastp/clean_2.fq.gz" \
    --json "${OUTDIR}/fastp/fastp.json" \
    --html "${OUTDIR}/fastp/fastp.html" \
    -w "${THREADS}"

############################################
# 3. FastQC on clean reads
############################################
fastqc \
    -t "${THREADS}" \
    -o "${OUTDIR}/fastqc_clean" \
    "${OUTDIR}/fastp/clean_1.fq.gz" \
    "${OUTDIR}/fastp/clean_2.fq.gz"
