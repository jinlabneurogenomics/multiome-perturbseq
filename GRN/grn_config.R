# Shared paths and analysis constants for the downstream GRN workflow.
# Inputs are the constructed SCENIC+ outputs and the experiment annotations.

suppressPackageStartupMessages({
  library(data.table)
})

CODE_DIR <- Sys.getenv("GRN_CODE_DIR", unset = getwd())
OUT_DIR <- Sys.getenv("GRN_REVIEW_OUTDIR", unset = CODE_DIR)
RESULTS_DIR <- file.path(OUT_DIR, "results_final")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

SCENIC_DIR <- Sys.getenv("GRN_SCENIC_DIR", unset = "/path/to/scenicplus_output")
DATA_DIR <- Sys.getenv("GRN_DATA_DIR", unset = "/path/to/data")

# Constructed-GRN handoff.
F_EREG_DIRECT <- file.path(SCENIC_DIR, "scplus_output/outs/eRegulon_direct.tsv")
F_AUC_GENE <- file.path(SCENIC_DIR, "results/tsv/aucell_direct_gene.tsv")
F_AUC_REGION <- file.path(SCENIC_DIR, "results/tsv/aucell_direct_region.tsv")
F_RNA_ADATA <- file.path(SCENIC_DIR, "pycistopic_out/adata.h5ad")

# Experiment annotations and differential results.
F_METADATA <- file.path(DATA_DIR, "cell_metadata.csv")
F_DE <- file.path(DATA_DIR, "results.DE.EdgeR.tsv")
F_DA <- file.path(DATA_DIR, "results.DA.EdgeR.tsv")
F_TSS <- file.path(DATA_DIR, "mm39_tss_protein_coding.bed")

DECLARED_INPUTS <- c(F_EREG_DIRECT, F_AUC_GENE, F_AUC_REGION, F_RNA_ADATA,
                     F_METADATA, F_DE, F_DA, F_TSS)
missing_inputs <- DECLARED_INPUTS[!file.exists(DECLARED_INPUTS)]
if (length(missing_inputs)) {
  stop("Missing declared input(s):\n", paste(missing_inputs, collapse = "\n"))
}

CELLTYPES_EFFECT <- c("L4-5.IT", "L5.IT", "L5.ET", "L6.IT", "L6.CT", "Pvalb", "Sst")
CELLTYPES_BASELINE <- c("L2-3.IT", "L4-5.IT", "L5.IT", "L5.ET", "L5.NP", "L6.IT",
                        "L6.CT", "L6b", "Car3", "Pvalb", "Sst", "Vip")
CELLTYPES_HEATMAP <- c("L4-5.IT", "L5.ET", "L5.IT", "L6.CT", "L6.IT", "Pvalb", "Sst")
CONTROL_GUIDES <- c("NT1-g2", "NT2-g2", "ST1-g2", "ST2-g2")
NEGATIVE_CONTROL_GUIDES <- c("NT1-g2", "ST1-g2", "ST2-g2")
FEATURED_GUIDES <- c("Mef2c-g2", "Crebbp-g2", "Bcl11a-g2")
REFERENCE_GUIDE <- "NT2-g2"
FOCAL_GUIDE <- "Mef2c-g2"
FOCAL_CONDITION <- "conditionMef2c_g2"
FOCAL_CELLTYPE <- "L6.IT"
FOCAL_EREGULON <- "Mef2c_direct_+/+"

RHO_THRESHOLD <- 0.05
MIN_CELLS <- 5L
MIN_PAIRED_ANIMALS <- 5L
MIN_PAIRED_COHORTS <- 3L
FDR_CUT <- 0.05

out_path <- function(filename) file.path(RESULTS_DIR, filename)

write_tsv <- function(x, filename) {
  path <- out_path(filename)
  fwrite(x, path, sep = "\t", quote = FALSE)
  message("wrote ", path, " (", nrow(x), " rows)")
  invisible(path)
}
