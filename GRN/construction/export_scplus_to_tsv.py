#!/usr/bin/env python3
"""
export SCENIC+ outputs (eRegulons, AUCell) to R-readable TSVs.

Inputs:
  scplus_output/outs/eRegulon_direct.tsv
  scplus_output/outs/eRegulons_extended.tsv
  scplus_output/outs/AUCell_direct.h5mu
  scplus_output/outs/AUCell_extended.h5mu

Outputs (all under results/tsv/):
  eregulons.tsv                  (one row per eRegulon; both modes combined)
  aucell_direct_gene.tsv         (cells x direct gene-AUC)
  aucell_direct_region.tsv       (cells x direct region-AUC)
  aucell_extended_gene.tsv       (cells x extended gene-AUC)
  aucell_extended_region.tsv     (cells x extended region-AUC)

The R script reads these for eRegulon-level visualization and perturbation differential.
"""

import os
import logging
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# SCENIC+'s AUCell h5mu adds a "_(Ng)" or "_(Nr)" suffix to var_names indicating
# the eRegulon's target-gene or target-region count (e.g. "Mef2c_direct_+/+_(46g)").
# Strip it so AUCell column names align with the base eRegulon_name used in
# eregulons.tsv and downstream R joins.
NGN_SUFFIX_RE = re.compile(r"_\(\d+[gr]\)$")

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# =============================================================================
# Configuration
# =============================================================================
WORK_DIR        = Path(os.environ.get("GRN_WORK_DIR", "/path/to/work"))
SCPLUS_OUT      = WORK_DIR / "scplus_output" / "outs"
RESULTS_TSV_DIR = WORK_DIR / "results" / "tsv"
RESULTS_TSV_DIR.mkdir(parents=True, exist_ok=True)

EREGULON_DIRECT_TSV   = SCPLUS_OUT / "eRegulon_direct.tsv"
EREGULON_EXTENDED_TSV = SCPLUS_OUT / "eRegulons_extended.tsv"
AUCELL_DIRECT_H5MU    = SCPLUS_OUT / "AUCell_direct.h5mu"
AUCELL_EXTENDED_H5MU  = SCPLUS_OUT / "AUCell_extended.h5mu"


# =============================================================================
# eRegulon summary
# =============================================================================
def build_eregulon_summary(eregulons_tsv: Path, mode_label: str) -> pd.DataFrame:
    """Aggregate per-triplet eRegulon TSV into one row per eRegulon."""
    log.info("Reading %s", eregulons_tsv)
    df = pd.read_csv(eregulons_tsv, sep="\t")

    expected_cols = {"Region", "Gene", "TF", "eRegulon_name",
                     "importance_R2G", "rho_R2G",
                     "importance_TF2G", "rho_TF2G", "triplet_rank"}
    missing = expected_cols - set(df.columns)
    if missing:
        log.warning("Missing expected columns in %s: %s", eregulons_tsv, missing)

    agg = df.groupby("eRegulon_name").agg(
        TF                   = ("TF", "first"),
        n_target_genes       = ("Gene", "nunique"),
        n_target_regions     = ("Region", "nunique"),
        n_triplets           = ("Gene", "count"),
        mean_importance_R2G  = ("importance_R2G", "mean"),
        mean_rho_R2G         = ("rho_R2G", "mean"),
        mean_importance_TF2G = ("importance_TF2G", "mean"),
        mean_rho_TF2G        = ("rho_TF2G", "mean"),
        median_triplet_rank  = ("triplet_rank", "median"),
    ).reset_index()
    agg["mode"] = mode_label

    # Parse name: <TF>_<mode>_<sign_r2g>/<sign_tf2g> e.g. "Mef2c_direct_+/+"
    parts = agg["eRegulon_name"].str.extract(
        r"^(?P<tf_name>.+?)_(?P<eregulon_mode>direct|extended)_(?P<sign_r2g>[+\-])/(?P<sign_tf2g>[+\-])$"
    )
    agg["sign_r2g"]  = parts["sign_r2g"]
    agg["sign_tf2g"] = parts["sign_tf2g"]

    log.info("  %s: %d eRegulons", mode_label, len(agg))
    return agg


# =============================================================================
# AUCell h5mu loaders
# =============================================================================
def inspect_h5mu(path: Path):
    """Print high-level structure of an h5mu file."""
    import mudata as mu
    log.info("Inspecting %s", path)
    md = mu.read_h5mu(path)
    log.info("  modalities: %s", list(md.mod.keys()))
    for mod_name, ad in md.mod.items():
        log.info("    [%s] shape=%s  obs_keys=%s  var_keys=%s",
                 mod_name, ad.shape, list(ad.obs.columns)[:5], list(ad.var.columns)[:5])
    return md


def find_aucell_modalities(md):
    """
    Inspect an h5mu and find the gene-based and region-based AUCell modalities.
    scenicplus's AUCell h5mu names them just "Gene_based" / "Region_based"
    in 1.0a2; older or forked versions may use longer names like
    "direct_e_regulon_AUCs_gene_based". Match on "gene"/"region" alone.
    """
    gene_mod, region_mod = None, None
    for name in md.mod:
        low = name.lower()
        if "gene" in low:
            gene_mod = name
        elif "region" in low:
            region_mod = name
    return gene_mod, region_mod


def export_aucell(md, mod_name: str, out_path: Path):
    """
    Dump cells x eRegulons matrix from one AUCell modality of an h5mu.
    Output TSV: first column 'cell_name', then one float column per eRegulon.
    """
    if mod_name is None:
        log.warning("No matching modality for %s — skipping", out_path.name)
        return

    ad = md.mod[mod_name]
    log.info("Exporting %s : shape=%s -> %s", mod_name, ad.shape, out_path)

    X = ad.X
    if hasattr(X, "toarray"):
        X = X.toarray()
    X = np.asarray(X, dtype=np.float32)

    # Strip "_(Ng)" / "_(Nr)" suffix from eRegulon names.
    var_names = [NGN_SUFFIX_RE.sub("", v) for v in ad.var_names]
    df = pd.DataFrame(X, index=list(ad.obs_names), columns=var_names)
    df.index.name = "cell_name"
    df = df.reset_index()

    df.to_csv(out_path, sep="\t", index=False, float_format="%.6g")
    log.info("  wrote %s (%d cells x %d eRegulons)", out_path, len(df), df.shape[1] - 1)


# =============================================================================
# Main
# =============================================================================
def main():
    # 1. eRegulon summary (combined direct + extended)
    rows = []
    if EREGULON_DIRECT_TSV.exists():
        rows.append(build_eregulon_summary(EREGULON_DIRECT_TSV, "direct"))
    else:
        log.warning("Missing %s", EREGULON_DIRECT_TSV)
    if EREGULON_EXTENDED_TSV.exists():
        rows.append(build_eregulon_summary(EREGULON_EXTENDED_TSV, "extended"))
    else:
        log.warning("Missing %s", EREGULON_EXTENDED_TSV)

    if rows:
        summary = pd.concat(rows, ignore_index=True)
        out = RESULTS_TSV_DIR / "eregulons.tsv"
        summary.to_csv(out, sep="\t", index=False, float_format="%.6g")
        log.info("Wrote %s (%d total eRegulons)", out, len(summary))

    # 2. AUCell matrices
    for label, h5mu_path in [("direct",   AUCELL_DIRECT_H5MU),
                              ("extended", AUCELL_EXTENDED_H5MU)]:
        if not h5mu_path.exists():
            log.warning("Missing %s", h5mu_path)
            continue
        md = inspect_h5mu(h5mu_path)
        gene_mod, region_mod = find_aucell_modalities(md)
        log.info("[%s] gene_mod=%s  region_mod=%s", label, gene_mod, region_mod)

        export_aucell(md, gene_mod,
                      RESULTS_TSV_DIR / f"aucell_{label}_gene.tsv")
        export_aucell(md, region_mod,
                      RESULTS_TSV_DIR / f"aucell_{label}_region.tsv")

    log.info("Done.")


if __name__ == "__main__":
    main()

