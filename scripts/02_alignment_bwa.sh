#!/usr/bin/env bash
set -euo pipefail

############################################
# Read alignment using BWA-MEM
# 1. BWA-MEM alignment
# 2. BAM sorting
# 3. BAM indexing
############################################

CLEAN_FQ1=$1
CLEAN_FQ2=$2
REFERENCE=$3
OUTDIR=$4
SAMPLE_ID=$5
THREADS=${6:-16}

if [ "$#" -lt 5 ]; then
    echo "Usage:"
    echo "  bash 02_alignment_bwa.sh <clean_1.fq.gz> <clean_2.fq.gz> <reference.fa> <outdir> <sample_id> [threads]"
    exit 1
fi

mkdir -p "${OUTDIR}"

############################################
# 1. BWA-MEM alignment
############################################
bwa mem \
    -t "${THREADS}" \
    -M \
    -R "@RG\tID:${SAMPLE_ID}\tSM:${SAMPLE_ID}\tPL:ILLUMINA" \
    "${REFERENCE}" \
    "${CLEAN_FQ1}" \
    "${CLEAN_FQ2}" \
| samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}.sorted.bam"

############################################
# 2. BAM indexing
############################################
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}.sorted.bam"
