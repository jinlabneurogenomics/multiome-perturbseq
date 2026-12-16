#!/usr/bin/env bash
# =============================================================================
# Phase 4a (combine): Merge all partial cisTarget DBs into final scores +
# rankings feather files.
# =============================================================================
# Prerequisites: all ${TOTAL_PARTS} partial feather files from build_db_part.sh
# must exist. Bails with a clear error listing any missing parts.
#
# Steps:
#   1. Combine partials → ${DATABASE_PREFIX}.regions_vs_motifs.scores.feather
#   2. Convert scores → ${DATABASE_PREFIX}.regions_vs_motifs.rankings.feather
# =============================================================================
set -euo pipefail

WORK_DIR="${GRN_WORK_DIR:-/path/to/work}"
CISTARGET_DB_DIR="${WORK_DIR}/cistarget_db"
DATABASE_PREFIX="mm39_custom_consensus_501bp"
TOTAL_PARTS=20
SCRIPT_DIR="${CISTARGET_DB_DIR}/create_cisTarget_databases"

# ---- Verify all parts present ----
echo "Verifying all ${TOTAL_PARTS} parts present..."
MISSING=()
for i in $(seq 1 ${TOTAL_PARTS}); do
    PART_TAG=$(printf 'part_%04d_of_%04d' "${i}" "${TOTAL_PARTS}")
    PART_FILE="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.${PART_TAG}.motifs_vs_regions.scores.feather"
    if [ ! -f "${PART_FILE}" ]; then
        MISSING+=("${i}")
        echo "  MISSING: part ${i}"
    fi
done
if [ "${#MISSING[@]}" -ne 0 ]; then
    echo "" >&2
    echo "ERROR: ${#MISSING[@]} parts missing." >&2
    echo "Resubmit the array job for those parts:" >&2
    JOINED=$(IFS=, ; echo "${MISSING[*]}")
    echo "  rerun build_db_part.sh for those parts" >&2
    exit 1
fi
echo "All ${TOTAL_PARTS} parts present."

# ---- Step 1: Combine partial scores DBs ----
# This script writes BOTH orientations in one shot:
#   <prefix>.motifs_vs_regions.scores.feather  (intermediate, used as input to rankings step)
#   <prefix>.regions_vs_motifs.scores.feather  (SCENIC+ needs this as dem_db_fname)
# -o is a directory, not a prefix.
COMBINED_SCORES_MV="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.motifs_vs_regions.scores.feather"
COMBINED_SCORES_RV="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.regions_vs_motifs.scores.feather"
if [ ! -f "${COMBINED_SCORES_MV}" ] || [ ! -f "${COMBINED_SCORES_RV}" ]; then
    echo "=== Combining partial scores DBs ==="
    PYTHONUNBUFFERED=1 python -u \
        "${SCRIPT_DIR}/combine_partial_motifs_or_tracks_vs_regions_or_genes_scores_cistarget_dbs.py" \
        -i "${CISTARGET_DB_DIR}/${DATABASE_PREFIX}" \
        -o "${CISTARGET_DB_DIR}"
else
    echo "Combined scores already exist."
fi

# ---- Step 2: Create rankings from motifs_vs_regions scores ----
# The rankings script takes only -i (no -o); output filename auto-derived from input.
# Internally it transposes, so the written file is regions_vs_motifs.rankings.feather
# (SCENIC+ needs this as ctx_db_fname).
RANKINGS_FILE="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.regions_vs_motifs.rankings.feather"
if [ ! -f "${RANKINGS_FILE}" ]; then
    echo "=== Creating rankings DB from motifs_vs_regions scores ==="
    PYTHONUNBUFFERED=1 python -u \
        "${SCRIPT_DIR}/convert_motifs_or_tracks_vs_regions_or_genes_scores_to_rankings_cistarget_dbs.py" \
        -i "${COMBINED_SCORES_MV}"
else
    echo "Rankings already exist: ${RANKINGS_FILE}"
fi

echo ""
ls -lh "${CISTARGET_DB_DIR}/${DATABASE_PREFIX}".regions_vs_motifs.*.feather
echo "=== Phase 4a (combine) complete ==="
echo "Next: run_scenicplus.sh"

