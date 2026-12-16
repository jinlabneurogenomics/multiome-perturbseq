#!/usr/bin/env Rscript
# Control-only baseline eRegulon activity for the 66 direct +/+ programmes.

source(file.path(Sys.getenv("GRN_CODE_DIR", unset = "."), "grn_config.R"))

manifest <- fread(out_path("result_eregulon_manifest.tsv"))
activators <- manifest[activator_primary == TRUE]
eregulons <- activators$eRegulon_name
stopifnot(length(eregulons) > 0L)

meta <- fread(F_METADATA)
setnames(meta, c("barcode", "CellType", "cohort", "animal", "guide"))
meta <- meta[CellType %in% CELLTYPES_BASELINE]
meta[, is_control := guide %in% CONTROL_GUIDES]
stopifnot(meta[is_control == TRUE, .N] > 0L)

read_baseline <- function(path, modality_name) {
  auc <- fread(path)
  setnames(auc, 1L, "barcode")
  absent <- setdiff(eregulons, names(auc))
  if (length(absent)) stop("AUC missing activators: ", paste(absent, collapse = ", "))
  long <- melt(auc[, c("barcode", eregulons), with = FALSE],
               id.vars = "barcode", variable.name = "eRegulon",
               value.name = "auc", variable.factor = FALSE)
  long <- long[meta[is_control == TRUE], on = "barcode", nomatch = NULL]
  long[, modality := modality_name]
  long[]
}

baseline_long <- rbindlist(list(
  read_baseline(F_AUC_GENE, "gene"),
  read_baseline(F_AUC_REGION, "region")
), use.names = TRUE)

# Controls are pooled within animal and cell type; animals with fewer than five
# control cells in that cell type do not contribute to the cell-type mean.
per_animal <- baseline_long[, .(mean_auc = mean(auc), n_cells = .N),
  by = .(modality, eRegulon, CellType, cohort, animal)]
per_animal[, eligible := n_cells >= MIN_CELLS]

per_celltype <- per_animal[eligible == TRUE, .(
  mean_auc = mean(mean_auc),
  sd_animal_auc = sd(mean_auc),
  n_animals = .N,
  n_cohorts = uniqueN(cohort),
  total_control_cells = sum(n_cells)
), by = .(modality, eRegulon, CellType)]

complete_grid <- CJ(modality = c("gene", "region"), eRegulon = eregulons,
                    CellType = CELLTYPES_BASELINE, unique = TRUE)
per_celltype <- merge(complete_grid, per_celltype,
                      by = c("modality", "eRegulon", "CellType"), all.x = TRUE)
if (per_celltype[, anyNA(mean_auc)]) {
  stop("Incomplete 66 x 12 x 2 baseline grid")
}
# Row z-score across cell types; this is the value shown in the baseline heatmaps.
per_celltype[, row_z := {
  s <- sd(mean_auc)
  if (is.finite(s) && s > 0) (mean_auc - mean(mean_auc)) / s else 0
}, by = .(modality, eRegulon)]
per_celltype <- merge(per_celltype, activators[, .(eRegulon = eRegulon_name, TF)],
                      by = "eRegulon", all.x = TRUE)
per_celltype[, celltype_position := match(CellType, CELLTYPES_BASELINE)]
setorder(per_celltype, modality, eRegulon, celltype_position)
per_celltype[, celltype_position := NULL]

composition <- activators[, .(
  eRegulon = eRegulon_name, TF, n_target_genes, n_target_regions, n_triplets
)]
setorder(composition, n_target_genes)

qc <- data.table(
  check = c("control_cells", "activator_eRegulons", "baseline_rows",
            "modalities", "celltypes", "minimum_contributing_animals"),
  value = as.character(c(
    meta[is_control == TRUE, .N], length(eregulons), nrow(per_celltype),
    uniqueN(per_celltype$modality), uniqueN(per_celltype$CellType),
    min(per_celltype$n_animals)
  )),
  expected = c(">0", ">0",
               as.character(length(eregulons) * length(CELLTYPES_BASELINE) * 2L),
               "2", as.character(length(CELLTYPES_BASELINE)), ">=1")
)

write_tsv(per_animal, "result_baseline_auc_per_animal.tsv")
write_tsv(per_celltype, "result_baseline_auc_per_celltype.tsv")
write_tsv(composition, "result_grn_composition.tsv")
write_tsv(qc, "result_baseline_qc.tsv")
