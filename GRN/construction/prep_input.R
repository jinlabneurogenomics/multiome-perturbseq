#!/usr/bin/env Rscript
# =============================================================================
# Phase 1: Export Seurat data for SCENIC+ pipeline (singlet-filtered)
# =============================================================================
# Filters the Seurat object to singlets (assign_broad == "Singlet"; n=38,401),
# then exports everything Phase 2 (peak calling) and Phase 3 (pycisTopic +
# AnnData prep) need.
#
# Note: we do NOT export the ATAC count matrix at the old Signac peaks. Phase 3
# rebuilds the cell-by-peak matrix from fragments at the NEW consensus peaks
# (produced by Phase 2).
#
# Output directory: {WORK_DIR}/scplus_input/.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(qs)
  library(GenomicRanges)
})

# ---- Configuration ----
SEURAT_PATH <- Sys.getenv("GRN_SEURAT", "/path/to/seur_multiome_final_harmony.qs")
WORK_DIR    <- Sys.getenv("GRN_WORK_DIR", "/path/to/work")
OUT_DIR     <- file.path(WORK_DIR, "scplus_input")

BARCODE_DIR <- file.path(OUT_DIR, "singlet_barcodes")
dir.create(BARCODE_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# Load + singlet filter
# =============================================================================
cat("=== Phase 1: Export Seurat data (singlet-filtered) ===\n")
cat("Loading:", SEURAT_PATH, "\n")
seur <- qread(SEURAT_PATH)

cat("Before filter: ", ncol(seur), "cells\n")
keep <- seur$assign_broad == "Singlet"
seur <- seur[, keep]
n_singlet <- ncol(seur)
cat("After singlet filter:", n_singlet, "cells\n")

# Drop unused factor levels
for (col in c("CellType", "sample.tag", "sample", "assign", "assign_broad")) {
  if (is.factor(seur@meta.data[[col]])) {
    seur@meta.data[[col]] <- droplevels(seur@meta.data[[col]])
  }
}

# =============================================================================
# Output 1: per-sample.tag singlet barcode lists
# =============================================================================
# Used by Phase 2 (export_pseudobulk + per-(CellType, sample.tag) MACS3).
cat("\n--- Writing per-sample.tag barcode lists ---\n")
sample_tags <- sort(unique(as.character(seur$sample.tag)))
for (tag in sample_tags) {
  bc <- colnames(seur)[seur$sample.tag == tag]
  writeLines(bc, file.path(BARCODE_DIR, paste0(tag, ".tsv")))
  cat(sprintf("  %-20s -> %d singlets\n", tag, length(bc)))
}

# =============================================================================
# Output 2: fragments_paths.tsv
# =============================================================================
# Maps each sample.tag to the merged fragment file. pycisTopic's
# export_pseudobulk() accepts {sample.tag -> path} dicts; it will filter
# fragments by barcode per pseudobulk.
cat("\n--- Writing fragments_paths.tsv ---\n")
frags <- Fragments(seur[["peaks"]])
stopifnot(length(frags) == 1L)         # confirmed in Phase 0
frag_path <- frags[[1]]@path
stopifnot(file.exists(frag_path))
stopifnot(file.exists(paste0(frag_path, ".tbi")))

frag_df <- data.frame(
  sample.tag = sample_tags,
  fragments  = frag_path,
  stringsAsFactors = FALSE
)
write.table(
  frag_df, file.path(OUT_DIR, "fragments_paths.tsv"),
  sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE
)
cat("  ", frag_path, " (merged file, shared across all 15 sample.tags)\n")

# =============================================================================
# Output 3: cell metadata (singlets only)
# =============================================================================
cat("\n--- Writing cell metadata ---\n")
meta <- seur@meta.data[, c("CellType", "sample.tag", "sample",
                            "assign", "assign_broad"), drop = FALSE]
# Preserve cell barcodes as the rowname column
write.csv(meta, file.path(OUT_DIR, "cell_metadata.csv"),
          row.names = TRUE, quote = FALSE)
cat("  Rows:", nrow(meta), " columns:", paste(colnames(meta), collapse = ", "), "\n")

# =============================================================================
# Output 4: Signac BD-unified peaks (3-col BED)
# =============================================================================
# Used by Phase 2 to (a) refit to 501 bp via peak midpoint anchor (no summit
# info available — verified in Phase 0), and (b) check provenance overlap
# against MACS consensus to keep Signac-supported peaks.
cat("\n--- Writing Signac peaks BED ---\n")
peaks_gr <- granges(seur[["peaks"]])
peak_df <- data.frame(
  chr   = as.character(seqnames(peaks_gr)),
  start = start(peaks_gr) - 1L,   # 0-based BED
  end   = end(peaks_gr)
)
write.table(
  peak_df, file.path(OUT_DIR, "signac_bd_unified_peaks.bed"),
  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
)
cat("  Peaks:", nrow(peak_df), "(variable width; will refit to 501 bp on midpoint in Phase 2)\n")

# =============================================================================
# Output 5: RNA raw counts (singlet-filtered)
# =============================================================================
# Used by Phase 3 to build the scRNA-seq AnnData. adata.raw retains these counts.
cat("\n--- Writing RNA counts ---\n")
rna_counts <- GetAssayData(seur, assay = "RNA", layer = "counts")
cat("  Shape: ", nrow(rna_counts), "genes x", ncol(rna_counts), "cells\n")

writeMM(rna_counts, file = file.path(OUT_DIR, "rna_counts.mtx"))
write.csv(
  data.frame(x = colnames(rna_counts)),
  file = file.path(OUT_DIR, "rna_cell_barcodes.csv"),
  row.names = FALSE, quote = FALSE
)
write.csv(
  data.frame(x = rownames(rna_counts)),
  file = file.path(OUT_DIR, "rna_gene_names.csv"),
  row.names = FALSE, quote = FALSE
)

# =============================================================================
# Output 6: WNN-UMAP embeddings (for downstream visualization)
# =============================================================================
cat("\n--- Writing WNN-UMAP embeddings ---\n")
if ("wnn.umap" %in% names(seur@reductions)) {
  umap_coords <- Embeddings(seur, reduction = "wnn.umap")
  write.csv(umap_coords, file.path(OUT_DIR, "wnn_umap_embeddings.csv"), quote = FALSE)
  cat("  Shape:", nrow(umap_coords), "cells x", ncol(umap_coords), "dims\n")
} else {
  warning("wnn.umap reduction not found; skipping UMAP export")
}

# =============================================================================
# Summary
# =============================================================================
cat("\n=== Phase 1 complete ===\n")
cat("Output directory:", OUT_DIR, "\n")
cat("Files written:\n")
files <- list.files(OUT_DIR, recursive = TRUE, full.names = FALSE)
for (f in sort(files)) {
  fp <- file.path(OUT_DIR, f)
  sz <- file.size(fp)
  cat(sprintf("  %-45s %10s bytes\n", f, format(sz, big.mark = ",")))
}

cat("\nNext: Phase 2 -- peak calling (call_peaks.py)\n")

