#!/usr/bin/env bash
# =============================================================================
# Phase 4b: Run SCENIC+ Snakemake pipeline (assumes cisTarget DB already built)
# =============================================================================
# Steps:
#   4c — scenicplus init_snakemake (scaffolds the pipeline)
#   4d — Edit config.yaml to point at pycisTopic outputs + custom DB
#   4e — Run snakemake (the long pole: GBMs + motif enrichment + AUCell)
#
# Prerequisite: build_db_part.sh and combine_db.sh must have completed successfully
# (the rankings/scores feather files at cistarget_db/${DATABASE_PREFIX}.*).
# =============================================================================
set -euo pipefail

# ---- Configuration ----
WORK_DIR="${GRN_WORK_DIR:-/path/to/work}"
PYCISTOPIC_OUT="${WORK_DIR}/pycistopic_out"

CISTARGET_DB_DIR="${WORK_DIR}/cistarget_db"
DATABASE_PREFIX="mm39_custom_consensus_501bp"
MOTIF2TF_FILE="${CISTARGET_DB_DIR}/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"

PIPELINE_DIR="${WORK_DIR}/scplus_pipeline"
OUTS_DIR="${WORK_DIR}/scplus_output/outs"
TMP_DIR="${WORK_DIR}/scplus_output/tmp"

N_CPU=12

# ---- Prerequisites ----
RANKINGS_FILE="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.regions_vs_motifs.rankings.feather"
SCORES_FILE="${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.regions_vs_motifs.scores.feather"
for f in "${RANKINGS_FILE}" "${SCORES_FILE}" "${MOTIF2TF_FILE}" \
         "${PYCISTOPIC_OUT}/cistopic_obj.pkl" "${PYCISTOPIC_OUT}/adata.h5ad" \
         "${PYCISTOPIC_OUT}/region_sets"; do
    if [ ! -e "${f}" ]; then
        echo "ERROR: Prerequisite missing: ${f}" >&2
        echo "Run build_db_part.sh and combine_db.sh first (or check Phase 3 outputs)." >&2
        exit 1
    fi
done

# =============================================================================
# Step 4c: Init Snakemake
# =============================================================================
echo "=== Step 4c: Init SCENIC+ Snakemake ==="
mkdir -p "${OUTS_DIR}" "${TMP_DIR}"

if [ ! -d "${PIPELINE_DIR}/Snakemake" ]; then
    scenicplus init_snakemake --out_dir "${PIPELINE_DIR}"
fi

if [ ! -f "${PIPELINE_DIR}/Snakemake/config/config.yaml" ]; then
    echo ""
    echo "ERROR: scenicplus init_snakemake produced no config.yaml/Snakefile." >&2
    echo "This is the 1.0a2 packaging bug. Port xinhe's direct-CLI orchestrator." >&2
    exit 1
fi

# =============================================================================
# Step 4d: Edit config.yaml
# =============================================================================
echo "=== Step 4d: Configure SCENIC+ pipeline ==="
CONFIG_FILE="${PIPELINE_DIR}/Snakemake/config/config.yaml"

python3 << PYEOF
import yaml, os
cfg_file = "${CONFIG_FILE}"
outs = "${OUTS_DIR}"
with open(cfg_file) as f:
    config = yaml.safe_load(f)

config["input_data"] = {
    "cisTopic_obj_fname":         "${PYCISTOPIC_OUT}/cistopic_obj.pkl",
    "GEX_anndata_fname":          "${PYCISTOPIC_OUT}/adata.h5ad",
    "region_set_folder":          "${PYCISTOPIC_OUT}/region_sets",
    "ctx_db_fname":               "${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.regions_vs_motifs.rankings.feather",
    "dem_db_fname":               "${CISTARGET_DB_DIR}/${DATABASE_PREFIX}.regions_vs_motifs.scores.feather",
    "path_to_motif_annotations":  "${MOTIF2TF_FILE}",
}

if isinstance(config.get("output_data"), dict):
    for k, v in list(config["output_data"].items()):
        if isinstance(v, str) and v:
            config["output_data"][k] = os.path.join(outs, os.path.basename(v))
else:
    config["output_data"] = {
        "combined_GEX_ACC_mudata":      os.path.join(outs, "ACC_GEX.h5mu"),
        "dem_result_fname":             os.path.join(outs, "dem_results.hdf5"),
        "ctx_result_fname":             os.path.join(outs, "ctx_results.hdf5"),
        "output_fname_dem_html":        os.path.join(outs, "dem_results.html"),
        "output_fname_ctx_html":        os.path.join(outs, "ctx_results.html"),
        "cistromes_direct":             os.path.join(outs, "cistromes_direct.h5ad"),
        "cistromes_extended":           os.path.join(outs, "cistromes_extended.h5ad"),
        "tf_names":                     os.path.join(outs, "tf_names.txt"),
        "genome_annotation":            os.path.join(outs, "genome_annotation.tsv"),
        "chromsizes":                   os.path.join(outs, "chromsizes.tsv"),
        "search_space":                 os.path.join(outs, "search_space.tsv"),
        "tf_to_gene_adjacencies":       os.path.join(outs, "tf_to_gene_adjacencies.tsv"),
        "region_to_gene_adjacencies":   os.path.join(outs, "region_to_gene_adjacencies.tsv"),
        "eRegulons_direct":             os.path.join(outs, "eRegulons_direct.tsv"),
        "eRegulons_extended":           os.path.join(outs, "eRegulons_extended.tsv"),
        "AUCell_direct":                os.path.join(outs, "AUCell_direct.h5mu"),
        "AUCell_extended":              os.path.join(outs, "AUCell_extended.h5mu"),
        "scplus_mdata":                 os.path.join(outs, "scplusmdata.h5mu"),
    }

config.setdefault("params_general", {}).update({
    "temp_dir": "${TMP_DIR}",
    "n_cpu":    ${N_CPU},
    "seed":     666,
})
config.setdefault("params_data_preparation", {}).update({
    # cistopic_obj cell names have been pre-stripped of the ___<sample.tag>
    # suffix upstream, so bare RNA barcodes already match
    # ATAC names directly. The lambda below is a no-op on bare barcodes
    # (equivalent to the default identity) — kept for explicitness.
    "bc_transform_func": "\"lambda x: x.split('___')[0]\"",
    "is_multiome":       True,
    "key_to_group_by":   "",
    "species":           "mmusculus",
    "biomart_host":      "http://ensembl.org/",
})
config.setdefault("params_motif_enrichment", {}).update({
    "species":            "mus_musculus",
    "annotation_version": "v10nr_clust",
})

with open(cfg_file, "w") as f:
    yaml.dump(config, f, default_flow_style=False, sort_keys=False)
print("config.yaml updated:", cfg_file)
PYEOF

# =============================================================================
# Step 4e: Run Snakemake
# =============================================================================
echo "=== Step 4e: Run SCENIC+ Snakemake ==="
cd "${PIPELINE_DIR}/Snakemake"
snakemake --cores ${N_CPU} --latency-wait 60

echo ""
echo "=== Phase 4b complete ==="
echo "Final output: ${OUTS_DIR}/scplusmdata.h5mu"

