#!/usr/bin/env bash
# =============================================================================
# Phase 4a (per part): Build ONE part of the custom mm39 cisTarget DB
# =============================================================================
# Designed as an SGE array task. CURRENT_PART = $SGE_TASK_ID; TOTAL_PARTS is
# fixed below. Each part writes its own partial feather file:
#   ${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.part_NNNN_of_MMMM.motifs_vs_regions.scores.feather
# A failed/killed part can be resubmitted independently without re-doing the
# motifs handled by other parts.
#
# Idempotent: skips if this part's output already exists.
# =============================================================================
set -euo pipefail

# ---- Configuration ----
WORK_DIR="${GRN_WORK_DIR:-/path/to/work}"
REF_DIR="${WORK_DIR}/ref"
CISTARGET_DB_DIR="${WORK_DIR}/cistarget_db"

GENOME_FASTA="${REF_DIR}/mm39.fa"
CHROMSIZES="${REF_DIR}/mm39.chrom.sizes"
CONSENSUS_BED="${WORK_DIR}/peak_calling/consensus_macs_corces_501bp.bed"

DATABASE_PREFIX="mm39_custom_consensus_501bp"
TOTAL_PARTS=20
BG_PADDING=1000
N_CPU="${NSLOTS:-32}"

MOTIF2TF_FILE="${CISTARGET_DB_DIR}/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"

# Part index from SGE array task ID; fall back to first positional arg
if [ -n "${SGE_TASK_ID:-}" ] && [ "${SGE_TASK_ID}" != "undefined" ]; then
    CURRENT_PART="${SGE_TASK_ID}"
else
    CURRENT_PART="${1:-1}"
fi

PART_TAG=$(printf 'part_%04d_of_%04d' "${CURRENT_PART}" "${TOTAL_PARTS}")
PART_OUTPUT="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.${PART_TAG}.motifs_vs_regions.scores.feather"

echo "=== Build part ${CURRENT_PART}/${TOTAL_PARTS} | N_CPU=${N_CPU} ==="

# ---- Idempotent skip ----
if [ -f "${PART_OUTPUT}" ]; then
    echo "Output already exists: ${PART_OUTPUT}"
    echo "Skipping part ${CURRENT_PART}."
    exit 0
fi

# ---- Step 4a deps (idempotent; usually no-op after first run) ----
mkdir -p "${CISTARGET_DB_DIR}"
cd "${CISTARGET_DB_DIR}"

if [ ! -d "create_cisTarget_databases" ]; then
    git clone https://github.com/aertslab/create_cisTarget_databases.git
fi
SCRIPT_DIR="${CISTARGET_DB_DIR}/create_cisTarget_databases"

if [ ! -f "${CISTARGET_DB_DIR}/cbust" ]; then
    wget -O "${CISTARGET_DB_DIR}/cbust" \
        https://resources.aertslab.org/cistarget/programs/cbust
    chmod a+x "${CISTARGET_DB_DIR}/cbust"
fi
export PATH="${CISTARGET_DB_DIR}:${PATH}"

MOTIF_DIR="${CISTARGET_DB_DIR}/motifs"
mkdir -p "${MOTIF_DIR}"
if [ ! -d "${MOTIF_DIR}/v10nr_clust_public/singletons" ]; then
    wget -O "${MOTIF_DIR}/v10nr_clust_public.zip" \
        https://resources.aertslab.org/cistarget/motif_collections/v10nr_clust_public/v10nr_clust_public.zip
    cd "${MOTIF_DIR}" && unzip -q v10nr_clust_public.zip && cd "${CISTARGET_DB_DIR}"
fi
CBDIR="${MOTIF_DIR}/v10nr_clust_public/singletons"

mkdir -p "$(dirname "${MOTIF2TF_FILE}")"
if [ ! -f "${MOTIF2TF_FILE}" ]; then
    wget -O "${MOTIF2TF_FILE}" \
        https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
fi

FASTA_OUT="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.fa"
if [ ! -f "${FASTA_OUT}" ]; then
    "${SCRIPT_DIR}/create_fasta_with_padded_bg_from_bed.sh" \
        "${GENOME_FASTA}" "${CHROMSIZES}" "${CONSENSUS_BED}" \
        "${FASTA_OUT}" ${BG_PADDING} yes
fi

MOTIF_LIST="${CISTARGET_DB_DIR}/motif_list.txt"
if [ ! -f "${MOTIF_LIST}" ]; then
    ls "${CBDIR}" > "${MOTIF_LIST}"
fi

# ---- Step 4b: run THIS part ----
echo "=== Running --partial ${CURRENT_PART} ${TOTAL_PARTS} ==="
PYTHONUNBUFFERED=1 python -u "${SCRIPT_DIR}/create_cistarget_motif_databases.py" \
    -f "${FASTA_OUT}" \
    -M "${CBDIR}" \
    -m "${MOTIF_LIST}" \
    -o "${CISTARGET_DB_DIR}/${DATABASE_PREFIX}" \
    --bgpadding ${BG_PADDING} \
    -t ${N_CPU} \
    --partial ${CURRENT_PART} ${TOTAL_PARTS}

ls -lh "${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.${PART_TAG}"*.feather
echo "=== Part ${CURRENT_PART}/${TOTAL_PARTS} complete ==="

