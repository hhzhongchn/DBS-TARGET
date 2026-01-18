#!/usr/bin/env bash
set -euo pipefail

############################################
# Variant annotation using ANNOVAR
############################################

VCF=$1
ANNOVAR_DB=$2
OUTDIR=$3
SAMPLE_ID=$4
BUILDVER=${5:-hg19}

if [ "$#" -lt 4 ]; then
    echo "Usage:"
    echo "  bash 05_variant_annotation_annovar.sh <input.vcf> <annovar_db_dir> <outdir> <sample_id> [buildver]"
    exit 1
fi

mkdir -p "${OUTDIR}"

AVINPUT="${OUTDIR}/${SAMPLE_ID}.avinput"

############################################
# 1. Convert VCF to ANNOVAR input
############################################
convert2annovar.pl \
    -format vcf4 \
    --allallele \
    --includeinfo \
    "${VCF}" \
    > "${AVINPUT}"

############################################
# 2. Gene-based annotation
############################################
table_annovar.pl \
    "${AVINPUT}" \
    "${ANNOVAR_DB}" \
    -buildver "${BUILDVER}" \
    -out "${OUTDIR}/${SAMPLE_ID}" \
    -remove \
    -protocol refGene \
    -operation g \
    -nastring . \
    -polish
