#!/usr/bin/env python3
"""
Phase 2: Peak calling — per-(CellType, sample.tag) MACS pseudobulks +
Corces iterative-overlap consensus at 501 bp fixed-width.

Pipeline:
  A. export_pseudobulk()   -> per-(CellType, sample.tag) BED files
  B. peak_calling()        -> per-pseudobulk MACS narrowPeaks
  C. get_consensus_peaks() -> Corces iterative-overlap consensus at 501 bp

Method (Corces et al., Nature 2018 / ArchR / SCENIC+ canonical):
  - MACS narrowPeaks called per pseudobulk are extended ±peak_half_width from
    each summit, ranked by score, and greedily collapsed by iterative-overlap.
  - Output: non-overlapping 501 bp summit-centered windows suitable for
    cisTarget motif scoring and fragment-level requantification.

Locked params (Phase 0):
  - min_cells_per_pseudobulk = 30
  - peak_half_width          = 250 (-> 501 bp peaks)
  - split_pattern            = None (BD Rhapsody barcodes have no '___' suffix)

Checkpoints in <OUT_DIR>/checkpoints/<phase>.done make the script re-runnable.
Delete a .done file to force re-execution of that phase.
"""

import os
import logging
import pickle
import subprocess
import sys
from pathlib import Path

import pandas as pd

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# =============================================================================
# Configuration
# =============================================================================
WORK_DIR    = Path(os.environ.get("GRN_WORK_DIR", "/path/to/work"))
INPUT_DIR   = WORK_DIR / "scplus_input"
OUT_DIR     = WORK_DIR / "peak_calling"
REF_DIR     = WORK_DIR / "ref"

CHROMSIZES_PATH = REF_DIR / "mm39.chrom.sizes"
BLACKLIST_PATH  = REF_DIR / "blacklist_mm39.bed"
CELL_META_CSV   = INPUT_DIR / "cell_metadata.csv"
FRAG_PATHS_TSV  = INPUT_DIR / "fragments_paths.tsv"

# Real macs2 2.2.9.1 installed via pip into the scenicplus env.
MACS_PATH = os.environ.get("MACS_PATH", "/path/to/macs2")

# Locked params
MIN_CELLS_PER_PSEUDOBULK = 30
PEAK_HALF_WIDTH          = 250    # -> 501 bp peaks
SPLIT_PATTERN            = None   # BD Rhapsody barcodes
N_CPU                    = 20

# Output subdirs
PSEUDOBULK_BED_DIR = OUT_DIR / "pseudobulk_bed"
PSEUDOBULK_BW_DIR  = OUT_DIR / "pseudobulk_bw"
MACS_OUT_DIR       = OUT_DIR / "macs_peaks"
CHECKPOINT_DIR     = OUT_DIR / "checkpoints"

# Final consensus (canonical SCENIC+ Corces output)
FINAL_CONSENSUS_BED = OUT_DIR / "consensus_macs_corces_501bp.bed"

for d in (OUT_DIR, PSEUDOBULK_BED_DIR, PSEUDOBULK_BW_DIR, MACS_OUT_DIR, CHECKPOINT_DIR):
    d.mkdir(parents=True, exist_ok=True)


def checkpoint_done(name: str) -> bool:
    return (CHECKPOINT_DIR / f"{name}.done").exists()


def mark_done(name: str) -> None:
    (CHECKPOINT_DIR / f"{name}.done").write_text("done\n")
    log.info("Checkpoint: %s done", name)


def load_chromsizes() -> pd.DataFrame:
    df = pd.read_csv(CHROMSIZES_PATH, sep="\t", header=None,
                     names=["Chromosome", "End"])
    df["Start"] = 0
    return df[["Chromosome", "Start", "End"]]


# =============================================================================
# Phase A: export_pseudobulk per (CellType, sample.tag)
# =============================================================================
def phase_a_export_pseudobulk():
    if checkpoint_done("A_pseudobulk"):
        log.info("Skipping Phase A (checkpoint found)")
        return

    log.info("=== Phase A: export_pseudobulk ===")
    from pycisTopic.pseudobulk_peak_calling import export_pseudobulk

    cell_meta = pd.read_csv(CELL_META_CSV, index_col=0)
    log.info("Cells (singlets): %d", len(cell_meta))

    # Drop pseudobulks below min_cells before export
    pb_counts = cell_meta.groupby(["CellType", "sample.tag"]).size()
    keep_pb = pb_counts[pb_counts >= MIN_CELLS_PER_PSEUDOBULK]
    log.info("Pseudobulks at min_cells=%d: %d / %d kept",
             MIN_CELLS_PER_PSEUDOBULK, len(keep_pb), len(pb_counts))

    keep_pairs = set(keep_pb.index.tolist())
    keep_mask = cell_meta.apply(
        lambda r: (r["CellType"], r["sample.tag"]) in keep_pairs, axis=1)
    cell_meta_kept = cell_meta[keep_mask]
    log.info("Cells in surviving pseudobulks: %d / %d",
             len(cell_meta_kept), len(cell_meta))

    frag_df = pd.read_csv(FRAG_PATHS_TSV, sep="\t")
    fragments_dict = dict(zip(frag_df["sample.tag"], frag_df["fragments"]))
    log.info("Fragment path map: %d entries (all -> merged file)",
             len(fragments_dict))

    chromsizes = load_chromsizes()
    log.info("chromsizes: %d chromosomes", len(chromsizes))

    bw_paths, bed_paths = export_pseudobulk(
        input_data       = cell_meta_kept,
        variable         = "CellType",
        sample_id_col    = "sample.tag",
        chromsizes       = chromsizes,
        bed_path         = str(PSEUDOBULK_BED_DIR),
        bigwig_path      = str(PSEUDOBULK_BW_DIR),
        path_to_fragments= fragments_dict,
        n_cpu            = N_CPU,
        normalize_bigwig = True,
        split_pattern    = SPLIT_PATTERN,
    )

    with open(CHECKPOINT_DIR / "A_bed_paths.pkl", "wb") as fh:
        pickle.dump({"bed_paths": bed_paths, "bw_paths": bw_paths}, fh)

    log.info("Pseudobulk BEDs: %d", len(bed_paths))
    mark_done("A_pseudobulk")


# =============================================================================
# Phase B: MACS per pseudobulk
# =============================================================================
def phase_b_macs():
    if checkpoint_done("B_macs"):
        log.info("Skipping Phase B (checkpoint found)")
        return

    log.info("=== Phase B: MACS peak calling per pseudobulk ===")
    from pycisTopic.pseudobulk_peak_calling import peak_calling

    with open(CHECKPOINT_DIR / "A_bed_paths.pkl", "rb") as fh:
        cached = pickle.load(fh)
    bed_paths = cached["bed_paths"]

    if not Path(MACS_PATH).exists():
        log.error("MACS binary not found at %s", MACS_PATH)
        sys.exit(1)
    macs_version = subprocess.run(
        [MACS_PATH, "--version"], capture_output=True, text=True
    ).stderr.strip() or subprocess.run(
        [MACS_PATH, "--version"], capture_output=True, text=True
    ).stdout.strip()
    log.info("MACS binary: %s (%s)", MACS_PATH, macs_version)

    narrow_peaks_dict = peak_calling(
        macs_path        = MACS_PATH,
        bed_paths        = bed_paths,
        outdir           = str(MACS_OUT_DIR),
        genome_size      = "mm",
        n_cpu            = N_CPU,
        input_format     = "BEDPE",
        shift            = -75,
        ext_size         = 150,
        keep_dup         = "all",
        q_value          = 0.05,
        nolambda         = True,
        skip_empty_peaks = True,
    )

    with open(CHECKPOINT_DIR / "B_narrow_peaks_dict.pkl", "wb") as fh:
        pickle.dump(narrow_peaks_dict, fh)

    log.info("MACS done: %d pseudobulks called peaks", len(narrow_peaks_dict))
    mark_done("B_macs")


# =============================================================================
# Phase C: Corces iterative-overlap consensus at 501 bp (FINAL)
# =============================================================================
def phase_c_consensus():
    if checkpoint_done("C_macs_consensus"):
        log.info("Skipping Phase C (checkpoint found)")
        return

    log.info("=== Phase C: Corces iterative-overlap consensus (501 bp) ===")
    from pycisTopic.iterative_peak_calling import get_consensus_peaks

    with open(CHECKPOINT_DIR / "B_narrow_peaks_dict.pkl", "rb") as fh:
        narrow_peaks_dict = pickle.load(fh)

    chromsizes = load_chromsizes()

    consensus_pr = get_consensus_peaks(
        narrow_peaks_dict = narrow_peaks_dict,
        peak_half_width   = PEAK_HALF_WIDTH,
        chromsizes        = chromsizes,
        path_to_blacklist = str(BLACKLIST_PATH) if BLACKLIST_PATH.exists() else None,
    )
    log.info("Consensus: %d peaks (501 bp)", len(consensus_pr))

    consensus_pr.to_bed(str(FINAL_CONSENSUS_BED), keep=False)
    mark_done("C_macs_consensus")


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    log.info("Phase 2 starting | min_cells=%d | half_width=%d",
             MIN_CELLS_PER_PSEUDOBULK, PEAK_HALF_WIDTH)

    phase_a_export_pseudobulk()
    phase_b_macs()
    phase_c_consensus()

    log.info("=== Phase 2 complete ===")
    log.info("Final consensus: %s", FINAL_CONSENSUS_BED)

