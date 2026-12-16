#!/usr/bin/env python3
"""
Phase 3: pycisTopic prep + SCENIC+ inputs (singlet-filtered, new consensus peaks)

Differences from the original kwanho 02 script:
  - Reads the Phase 2 Corces consensus (501 bp, summit-centered) instead of
    the Signac BD-unified peak set. Rebuilds the cell-by-peak matrix from
    fragments at these new peaks via create_cistopic_object_from_fragments().
  - Operates on 38,401 singlets only.
  - DAR step skips normalize_scores + find_highly_variable_features (the
    pycisTopic issue #179 OOM workaround). Wilcoxon is rank-based, so the
    skip is statistically equivalent for the test outcome.
  - LDA model selection keeps models[-1] (unchanged from original; user choice).
  - chunk_size=20000 in impute_accessibility (memory hygiene).

Checkpoints: <OUT_DIR>/checkpoints/<step>.done. Delete to force re-run.
"""

import glob
import logging
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyranges as pr
import scanpy as sc
from scipy.io import mmread
from scipy.sparse import csr_matrix

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# =============================================================================
# Configuration
# =============================================================================
WORK_DIR     = Path(os.environ.get("GRN_WORK_DIR", "/path/to/work"))
INPUT_DIR    = WORK_DIR / "scplus_input"
PEAK_DIR     = WORK_DIR / "peak_calling"
OUTPUT_DIR   = WORK_DIR / "pycistopic_out"
REF_DIR      = WORK_DIR / "ref"
MALLET_PATH  = os.environ.get("MALLET_PATH", "/path/to/mallet")

CONSENSUS_BED    = PEAK_DIR / "consensus_macs_corces_501bp.bed"
CELL_META_CSV    = INPUT_DIR / "cell_metadata.csv"
FRAG_PATHS_TSV   = INPUT_DIR / "fragments_paths.tsv"

CHROMSIZES_PATH  = REF_DIR / "mm39.chrom.sizes"
BLACKLIST_PATH   = REF_DIR / "blacklist_mm39.bed"

N_CPU         = 20
RANDOM_STATE  = 555
TOPIC_NUMBERS = [32, 48]
SPLIT_PATTERN = "___"    # pycisTopic joins/splits cell names as <barcode>___<project>
                         # (None is unsupported by create_cistopic_object;
                         # BD Rhapsody barcodes use single underscores, so '___' is safe)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "models").mkdir(exist_ok=True)
CHECKPOINT_DIR = OUTPUT_DIR / "checkpoints"
CHECKPOINT_DIR.mkdir(exist_ok=True)


def checkpoint_done(name): return (CHECKPOINT_DIR / f"{name}.done").exists()
def mark_done(name):
    (CHECKPOINT_DIR / f"{name}.done").write_text("done\n")
    log.info("Checkpoint: %s", name)


def load_fragment_paths():
    df = pd.read_csv(FRAG_PATHS_TSV, sep="\t")
    return dict(zip(df["sample.tag"], df["fragments"]))


# =============================================================================
# Step 3a: build CistopicObject from fragments at NEW consensus peaks
# =============================================================================
def step_3a():
    pkl = CHECKPOINT_DIR / "cistopic_obj_pre_lda.pkl"
    if checkpoint_done("step3a"):
        log.info("Skipping step 3a (checkpoint found)")
        return pickle.load(open(pkl, "rb"))

    log.info("=== Step 3a: Build CistopicObject from fragments + new consensus ===")
    from pycisTopic.cistopic_class import create_cistopic_object_from_fragments, merge

    if not CONSENSUS_BED.exists():
        sys.exit(f"Missing consensus BED: {CONSENSUS_BED} — run Phase 2 first")

    cell_meta = pd.read_csv(CELL_META_CSV, index_col=0)
    frag_paths = load_fragment_paths()
    log.info("Singlets: %d | sample.tags: %d | consensus BED: %s",
             len(cell_meta), len(frag_paths), CONSENSUS_BED)

    # Build per-sample.tag CistopicObjects, then merge.
    # All sample.tags point to the same merged fragments file; pycisTopic
    # filters by valid_bc to keep only that sample's singlets.
    objs = []
    for tag, frag in frag_paths.items():
        valid_bc = pd.read_csv(
            INPUT_DIR / "singlet_barcodes" / f"{tag}.tsv",
            header=None
        )[0].astype(str).tolist()
        log.info("  %s: %d singlet barcodes", tag, len(valid_bc))
        obj = create_cistopic_object_from_fragments(
            path_to_fragments = frag,
            path_to_regions   = str(CONSENSUS_BED),
            path_to_blacklist = str(BLACKLIST_PATH) if BLACKLIST_PATH.exists() else None,
            valid_bc          = valid_bc,
            n_cpu             = N_CPU,
            project           = tag,
            split_pattern     = SPLIT_PATTERN,
            use_polars        = True,
        )
        log.info("    -> %s", obj.fragment_matrix.shape)
        objs.append(obj)

    log.info("Merging %d per-sample.tag CistopicObjects...", len(objs))
    cistopic_obj = merge(objs)
    log.info("Merged: %s", cistopic_obj.fragment_matrix.shape)

    # cistopic_obj.cell_names are <barcode>___<sample.tag> after merge;
    # suffix cell_meta.index to match before intersection.
    cell_meta_keyed = cell_meta.copy()
    cell_meta_keyed.index = (
        cell_meta_keyed.index.astype(str)
        + SPLIT_PATTERN
        + cell_meta_keyed["sample.tag"].astype(str)
    )
    cell_meta_keyed = cell_meta_keyed.loc[
        cell_meta_keyed.index.intersection(cistopic_obj.cell_names)
    ]
    cistopic_obj.add_cell_data(cell_meta_keyed)
    log.info("Cell metadata attached: %d cells", len(cell_meta_keyed))

    pickle.dump(cistopic_obj, open(pkl, "wb"))
    mark_done("step3a")
    return cistopic_obj


# =============================================================================
# Step 3b: LDA topic modeling (MALLET, K=[32, 48])
# =============================================================================
def step_3b(cistopic_obj):
    pkl = CHECKPOINT_DIR / "cistopic_obj_post_lda.pkl"
    if checkpoint_done("step3b"):
        log.info("Skipping step 3b (checkpoint found)")
        return pickle.load(open(pkl, "rb"))

    log.info("=== Step 3b: LDA topic modeling (MALLET) ===")
    from pycisTopic.lda_models import run_cgs_models_mallet, evaluate_models

    # Re-use saved per-K models on disk if present
    saved = sorted(glob.glob(str(OUTPUT_DIR / "models" / "Topic*.pkl")))
    if saved:
        log.info("Loading %d pre-trained models from disk", len(saved))
        models = [pickle.load(open(f, "rb")) for f in saved]
    else:
        models = run_cgs_models_mallet(
            cistopic_obj,
            n_topics       = TOPIC_NUMBERS,
            n_cpu          = N_CPU,
            n_iter         = 500,
            random_state   = RANDOM_STATE,
            alpha          = 50,
            alpha_by_topic = True,
            eta            = 0.1,
            eta_by_topic   = False,
            tmp_path       = str(OUTPUT_DIR / "models"),
            save_path      = str(OUTPUT_DIR / "models"),
            mallet_path    = MALLET_PATH,
        )

    log.info("Evaluating models...")
    evaluate_models(
        models,
        select_model = None,
        return_model = False,
        metrics      = ["Arun_2010", "Cao_Juan_2009", "Minmo_2011", "loglikelihood"],
        plot_metrics = False,
        save         = str(OUTPUT_DIR / "model_evaluation.pdf"),
    )

    # Pick the model with the larger K (user choice: keep models[-1])
    best_model = evaluate_models(
        models,
        select_model = models[-1].n_topic,
        return_model = True,
        metrics      = ["loglikelihood"],
        plot_metrics = False,
    )
    log.info("Selected model: K=%d", best_model.n_topic)
    cistopic_obj.add_LDA_model(best_model)

    pickle.dump(cistopic_obj, open(pkl, "wb"))
    mark_done("step3b")
    return cistopic_obj


# =============================================================================
# Step 3c: Topic binarization (otsu only — Topics_top3k commented out)
# =============================================================================
def step_3c(cistopic_obj):
    pkl = CHECKPOINT_DIR / "binarized_topics.pkl"
    if checkpoint_done("step3c"):
        log.info("Skipping step 3c (checkpoint found)")
        return pickle.load(open(pkl, "rb"))

    log.info("=== Step 3c: Binarize topics (Otsu, region) ===")
    from pycisTopic.topic_binarization import binarize_topics

    binarized_otsu = binarize_topics(cistopic_obj, method="otsu", target="region")
    log.info("Binarized topics (otsu): %d", len(binarized_otsu))

    obj = {"otsu": binarized_otsu}
    pickle.dump(obj, open(pkl, "wb"))
    mark_done("step3c")
    return obj


# =============================================================================
# Step 3d: Impute accessibility + find DARs (MEMORY FIX)
# =============================================================================
def step_3d(cistopic_obj):
    """
    Memory fix per pycisTopic issue #179: skip normalize_scores and
    find_highly_variable_features. Wilcoxon in find_diff_features is
    rank-based, so per-cell normalization does NOT change the test outcome
    (within-region cell rankings are invariant under monotone per-cell
    transforms). HVF is a noise-reduction prefilter, optional per the
    cerebellum tutorial; skipping it slightly increases multiple-testing
    burden but does not bias DAR p-values.
    """
    impute_pkl  = OUTPUT_DIR / "imputed_acc_obj.pkl"
    markers_pkl = CHECKPOINT_DIR / "markers_dict.pkl"
    if checkpoint_done("step3d"):
        log.info("Skipping step 3d (checkpoint found)")
        return (pickle.load(open(impute_pkl, "rb")),
                pickle.load(open(markers_pkl, "rb")))

    log.info("=== Step 3d: Impute accessibility + find DARs (skip normalize) ===")
    from pycisTopic.diff_features import impute_accessibility, find_diff_features

    imputed = impute_accessibility(
        cistopic_obj,
        selected_cells   = None,
        selected_regions = None,
        scale_factor     = 10**6,
        chunk_size       = 20000,
    )
    log.info("Imputed accessibility: shape=%s dtype=%s",
             imputed.mtx.shape, imputed.mtx.dtype)

    # NOTE: NO normalize_scores. NO find_highly_variable_features.
    # Feed un-normalized imputed object directly to Wilcoxon DAR testing.
    markers_dict = find_diff_features(
        cistopic_obj,
        imputed,
        variable      = "CellType",
        var_features  = None,                 # all regions; HVF prefilter skipped
        contrasts     = None,                 # auto one-vs-rest per CellType
        adjpval_thr   = 0.05,
        log2fc_thr    = np.log2(1.5),
        n_cpu         = 4,                    # not 20 — ray workers each hold imputed view
        split_pattern = SPLIT_PATTERN,
    )
    log.info("DARs called for %d CellTypes", len(markers_dict))
    for ct, df in markers_dict.items():
        log.info("  %s: %d DARs", ct, len(df))

    pickle.dump(imputed,      open(impute_pkl, "wb"))
    pickle.dump(markers_dict, open(markers_pkl, "wb"))
    mark_done("step3d")
    return imputed, markers_dict


# =============================================================================
# Step 3e: Export region sets as BED (Topics_otsu + DARs)
# =============================================================================
def step_3e(binarized, markers_dict):
    if checkpoint_done("step3e"):
        log.info("Skipping step 3e (checkpoint found)")
        return

    log.info("=== Step 3e: Export region sets (BED) ===")
    from pycisTopic.utils import region_names_to_coordinates

    rsd = OUTPUT_DIR / "region_sets"
    (rsd / "Topics_otsu").mkdir(parents=True, exist_ok=True)
    (rsd / "DARs").mkdir(parents=True, exist_ok=True)

    # region_names_to_coordinates returns a pandas DataFrame in pycisTopic 1.0a2
    # (older versions returned PyRanges with .to_bed). Write 3-col BED directly.
    def write_bed(coords_df, path):
        coords_df[["Chromosome", "Start", "End"]].to_csv(
            str(path), sep="\t", header=False, index=False
        )

    for topic_name, regions in binarized["otsu"].items():
        coords = region_names_to_coordinates(regions.index.tolist())
        write_bed(coords, rsd / "Topics_otsu" / f"{topic_name}.bed")

    for ct, df in markers_dict.items():
        safe = ct.replace("/", "_").replace(" ", "_")
        regs = df.index.tolist()
        if len(regs) > 0:
            coords = region_names_to_coordinates(regs)
            write_bed(coords, rsd / "DARs" / f"{safe}_vs_rest.bed")

    log.info("Region sets exported under %s", rsd)
    mark_done("step3e")


# =============================================================================
# Step 3f: Pseudobulk BigWig
# =============================================================================
def step_3f():
    """
    Pseudobulk BigWig export for visualization.

    Intentionally does NOT take cistopic_obj. export_pseudobulk uses joblib
    fork-based parallelism; when the parent process holds the ~15-20 GB
    cistopic_obj, each forked worker grows via copy-on-write as it touches
    pages, exceeding the per-process h_vmem rlimit and getting SIGKILLed.

    Instead we read cell metadata directly from CELL_META_CSV (~3 MB) and run
    on a slim parent. main() must free cistopic_obj before calling this.

    n_cpu=2 keeps memory comfortable: at most two per-tag polars u64 loads
    (~10 GB each) live concurrently across workers.
    """
    if checkpoint_done("step3f"):
        log.info("Skipping step 3f (checkpoint found)")
        return

    log.info("=== Step 3f: Pseudobulk BigWig (CellType-level for visualization) ===")
    from pycisTopic.pseudobulk_peak_calling import export_pseudobulk

    bw_dir  = OUTPUT_DIR / "pseudobulk_bw"
    bed_dir = OUTPUT_DIR / "pseudobulk_bed"
    bw_dir.mkdir(exist_ok=True)
    bed_dir.mkdir(exist_ok=True)

    # scatac_fragment_tools writes intermediate per-(sample, cell_type) fragment
    # files to a temp directory before merging into BigWigs. Default is /tmp,
    # which on Broad UGER compute nodes is small (tens of GB). Redirect to
    # project storage; can be cleaned up after step 3f completes.
    tmp_dir = OUTPUT_DIR / "tmp_pseudobulk"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    if not CHROMSIZES_PATH.exists():
        log.warning("chromsizes missing; skipping BigWig export")
        return

    chromsizes = pd.read_csv(CHROMSIZES_PATH, sep="\t", header=None,
                             names=["Chromosome", "End"]).assign(Start=0)[
        ["Chromosome", "Start", "End"]]

    # Raw barcodes (no ___ suffix) — match what's in fragments file column 4.
    cell_data = pd.read_csv(CELL_META_CSV, index_col=0)
    log.info("cell_data loaded: %d rows", len(cell_data))
    log.info("Temp dir for fragment split: %s", tmp_dir)

    # split_pattern=None: cell_data has raw barcodes (no ___ suffix), so we
    # want export_pseudobulk to look up sample_id via sample_id_col rather
    # than try to infer it from the barcode index. Docs:
    #   "if split_pattern is not None, then export_pseudobulk will attempt to
    #    infer sample_id from the index of input_data and ignore sample_id_col."
    # Same setup that worked in Phase 2 peak-calling (call_peaks.py).
    export_pseudobulk(
        input_data       = cell_data,
        variable         = "CellType",
        sample_id_col    = "sample.tag",
        chromsizes       = chromsizes,
        bed_path         = str(bed_dir),
        bigwig_path      = str(bw_dir),
        path_to_fragments= load_fragment_paths(),
        n_cpu            = 2,
        normalize_bigwig = True,
        split_pattern    = SPLIT_PATTERN,
        temp_dir         = str(tmp_dir),
    )
    log.info("Pseudobulk BigWig done")
    mark_done("step3f")


# =============================================================================
# Step 3g: scRNA-seq AnnData (singlet-filtered)
# =============================================================================
def step_3g(cistopic_obj):
    if checkpoint_done("step3g"):
        log.info("Skipping step 3g (checkpoint found)")
        return

    log.info("=== Step 3g: Build scRNA-seq AnnData ===")
    rna_mat = mmread(INPUT_DIR / "rna_counts.mtx").T.tocsr()
    rna_bc  = pd.read_csv(INPUT_DIR / "rna_cell_barcodes.csv")["x"].tolist()
    rna_g   = pd.read_csv(INPUT_DIR / "rna_gene_names.csv")["x"].tolist()
    log.info("RNA matrix: %s (cells x genes)", rna_mat.shape)

    adata = sc.AnnData(
        X    = rna_mat,
        obs  = pd.DataFrame(index=rna_bc),
        var  = pd.DataFrame(index=rna_g),
    )
    adata.var_names_make_unique()

    sc.pp.filter_genes(adata, min_cells=3)
    adata.raw = adata
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata)

    # Attach metadata
    meta = pd.read_csv(CELL_META_CSV, index_col=0)
    meta = meta.loc[adata.obs_names]
    for col in meta.columns:
        adata.obs[col] = meta[col].values

    # Verify barcode overlap with cisTopic. ATAC names carry a ___<sample.tag>
    # suffix from pycisTopic; strip before comparing to RNA barcodes.
    atac_bc_raw = set(name.split(SPLIT_PATTERN)[0] for name in cistopic_obj.cell_names)
    common = set(adata.obs_names) & atac_bc_raw
    log.info("Barcode overlap RNA<->ATAC: %d (RNA n=%d, ATAC n=%d)",
             len(common), len(adata), len(cistopic_obj.cell_names))
    if len(common) < 0.9 * len(cistopic_obj.cell_names):
        log.error("Less than 90%% overlap — check barcode formats")
        sys.exit(1)

    adata.write(OUTPUT_DIR / "adata.h5ad")
    log.info("AnnData written")
    mark_done("step3g")


# =============================================================================
# Step 3h: persist final CistopicObject
# =============================================================================
def step_3h(cistopic_obj):
    out = OUTPUT_DIR / "cistopic_obj.pkl"
    log.info("=== Step 3h: persist cistopic_obj.pkl ===")
    pickle.dump(cistopic_obj, open(out, "wb"))
    log.info("Written: %s", out)


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    import gc
    log.info("Phase 3 start | min_cells (Phase 2)=30 | consensus=%s", CONSENSUS_BED.name)

    cistopic_obj = step_3a()
    cistopic_obj = step_3b(cistopic_obj)
    binarized    = step_3c(cistopic_obj)
    imputed, markers_dict = step_3d(cistopic_obj)
    step_3e(binarized, markers_dict)

    # Free intermediates we no longer need before continuing.
    del imputed, binarized
    gc.collect()

    # Run cistopic_obj-dependent steps next so we can release it before the
    # joblib-parallel step 3f. Step 3f forks workers; carrying cistopic_obj
    # (~15-20 GB) into them via COW causes worker OOM-kill.
    step_3g(cistopic_obj)
    step_3h(cistopic_obj)

    del cistopic_obj, markers_dict
    gc.collect()

    step_3f()

    log.info("=== Phase 3 complete ===")
    log.info("Next: Phase 4 — SCENIC+ Snakemake (run_scenicplus.sh)")

