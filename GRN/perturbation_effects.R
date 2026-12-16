#!/usr/bin/env Rscript
# Animal-blocked perturbation model for gene-AUC and region-AUC.

source(file.path(Sys.getenv("GRN_CODE_DIR", unset = "."), "grn_config.R"))
suppressPackageStartupMessages(library(limma))

manifest <- fread(out_path("result_eregulon_manifest.tsv"))
fit_universe <- manifest[fit_universe == TRUE, eRegulon_name]
test_universe <- manifest[activator_primary == TRUE, eRegulon_name]
stopifnot(all(test_universe %in% fit_universe))

meta <- fread(F_METADATA)
setnames(meta, c("barcode", "CellType", "cohort", "animal", "guide"))
stopifnot(!anyDuplicated(meta$barcode))
meta_effect <- meta[CellType %in% CELLTYPES_EFFECT]
stopifnot(uniqueN(meta_effect$animal) == 15L,
          uniqueN(meta_effect$cohort) == 5L,
          REFERENCE_GUIDE %in% meta_effect$guide)

read_auc_long <- function(path, modality_name) {
  auc <- fread(path)
  setnames(auc, 1L, "barcode")
  absent <- setdiff(fit_universe, names(auc))
  if (length(absent)) stop(modality_name, " AUC missing eRegulons: ", paste(absent, collapse = ", "))
  long <- melt(
    auc[, c("barcode", fit_universe), with = FALSE],
    id.vars = "barcode", variable.name = "eRegulon", value.name = "auc",
    variable.factor = FALSE
  )
  long <- long[meta_effect, on = "barcode", nomatch = NULL]
  long[, modality := modality_name]
  long[]
}

message("reading direct AUCell matrices")
auc_long <- rbindlist(list(
  read_auc_long(F_AUC_GENE, "gene"),
  read_auc_long(F_AUC_REGION, "region")
), use.names = TRUE)

arm <- auc_long[, .(auc = mean(auc), n_cells = .N),
                by = .(modality, eRegulon, CellType, cohort, animal, guide)]

# Counts must be invariant across modality and eRegulon.
count_qc <- arm[, .(n_values = uniqueN(n_cells), n_rows = .N),
                by = .(CellType, cohort, animal, guide)]
stopifnot(count_qc[, max(n_values)] == 1L,
          count_qc[, min(n_rows)] == 2L * length(fit_universe))
arm_counts <- unique(arm[, .(CellType, cohort, animal, guide, n_cells)])

# A contrast is reported only when target and reference both have >=5 cells in
# at least five animals spanning at least three cohorts.
kept_counts <- arm_counts[n_cells >= MIN_CELLS]
ref_counts <- kept_counts[guide == REFERENCE_GUIDE,
  .(CellType, cohort, animal, n_cells_reference = n_cells)]
complete <- merge(
  kept_counts[guide != REFERENCE_GUIDE,
              .(CellType, cohort, animal, guide, n_cells_target = n_cells)],
  ref_counts,
  by = c("CellType", "cohort", "animal")
)
eligible <- complete[, .(
  n_complete_pairs = .N,
  n_complete_pair_cohorts = uniqueN(cohort),
  min_cells_target_complete_pairs = min(n_cells_target),
  min_cells_reference_complete_pairs = min(n_cells_reference)
), by = .(CellType, guide)]
eligible <- eligible[
  n_complete_pairs >= MIN_PAIRED_ANIMALS &
    n_complete_pair_cohorts >= MIN_PAIRED_COHORTS
]
stopifnot(nrow(eligible) > 0L)

fit_screen <- function(feature_matrix, sample_meta, baseline, guide_map) {
  sample_meta <- copy(sample_meta)
  sample_meta[, guide_safe := factor(guide_map[guide], levels = unname(guide_map))]
  sample_meta[, animal_factor := factor(animal)]
  design <- model.matrix(~ 0 + guide_safe + animal_factor, data = sample_meta)
  colnames(design) <- sub("^guide_safe", "", colnames(design))
  if (qr(design)$rank != ncol(design)) stop("rank-deficient design")
  fit0 <- lmFit(feature_matrix, design)
  informative <- is.finite(fit0$sigma) & fit0$sigma > 0 &
    is.finite(baseline) & baseline > 0
  list(fit0 = fit0, informative = informative, baseline = baseline,
       design = design, residual_df = unique(fit0$df.residual))
}

extract_contrast <- function(fit, target_name, reference_name) {
  contrast <- numeric(ncol(fit$design)); names(contrast) <- colnames(fit$design)
  contrast[target_name] <- 1
  contrast[reference_name] <- -1
  all_contrast <- contrasts.fit(fit$fit0, contrast)
  effect <- all_contrast$coefficients[, 1L]
  t_statistic <- numeric(length(effect))
  p_value <- rep(1, length(effect))
  if (any(fit$informative)) {
    moderated <- contrasts.fit(fit$fit0[fit$informative, ], contrast)
    moderated <- eBayes(moderated,
                        trend = log(fit$baseline[fit$informative]), robust = TRUE)
    t_statistic[fit$informative] <- moderated$t[, 1L]
    p_value[fit$informative] <- moderated$p.value[, 1L]
  }
  data.table(
    eRegulon = rownames(fit$fit0$coefficients),
    effect_delta_auc = effect,
    t_statistic = t_statistic,
    p_value = p_value,
    residual_df = fit$residual_df,
    zero_residual_variance = !fit$informative
  )
}

result_list <- list()
design_qc <- list()
for (modality_name in c("gene", "region")) {
  arm_mod <- arm[modality == modality_name & n_cells >= MIN_CELLS]
  for (cell_type in CELLTYPES_EFFECT) {
    sample_meta <- unique(arm_mod[CellType == cell_type,
      .(CellType, cohort, animal, guide, n_cells)])
    if (!nrow(sample_meta)) next
    setorder(sample_meta, animal, guide)
    sample_meta[, pseudobulk_id := paste(cohort, animal, guide, sep = "|")]

    d <- arm_mod[CellType == cell_type]
    d[, pseudobulk_id := paste(cohort, animal, guide, sep = "|")]
    wide <- dcast(d, eRegulon ~ pseudobulk_id, value.var = "auc")
    wanted <- c("eRegulon", sample_meta$pseudobulk_id)
    if (!setequal(names(wide), wanted)) stop("AUC/sample mismatch: ", modality_name, " ", cell_type)
    setcolorder(wide, wanted)
    matrix_auc <- as.matrix(wide[, -1L])
    rownames(matrix_auc) <- wide$eRegulon
    stopifnot(!anyNA(matrix_auc))

    guide_levels <- sort(unique(sample_meta$guide))
    guide_map <- setNames(make.names(guide_levels, unique = TRUE), guide_levels)
    if (!(REFERENCE_GUIDE %in% names(guide_map))) next
    baseline <- rowMeans(matrix_auc[, sample_meta$guide == REFERENCE_GUIDE, drop = FALSE])
    fit <- fit_screen(matrix_auc, sample_meta, baseline, guide_map)
    design_qc[[length(design_qc) + 1L]] <- data.table(
      modality = modality_name, CellType = cell_type,
      n_pseudobulks_model = ncol(matrix_auc), n_design_columns = ncol(fit$design),
      design_rank = qr(fit$design)$rank, residual_df = fit$residual_df
    )

    report_guides <- intersect(eligible[CellType == cell_type, guide], names(guide_map))
    for (guide_name in report_guides) {
      ans <- extract_contrast(fit, unname(guide_map[guide_name]),
                             unname(guide_map[REFERENCE_GUIDE]))
      support <- eligible[CellType == cell_type & guide == guide_name]
      ans[, `:=`(
        threshold_min_cells = MIN_CELLS,
        method_id = "screen_blocked_equal",
        method_label = "Screen-wide animal-blocked model; equal pseudobulk weight",
        modality = modality_name,
        CellType = cell_type,
        guide = guide_name,
        n_complete_pairs = support$n_complete_pairs,
        n_complete_pair_cohorts = support$n_complete_pair_cohorts,
        n_target_pseudobulks_model = sum(sample_meta$guide == guide_name),
        n_reference_pseudobulks_model = sum(sample_meta$guide == REFERENCE_GUIDE),
        n_pseudobulks_model = ncol(matrix_auc)
      )]
      result_list[[length(result_list) + 1L]] <- ans
    }
  }
}

effects <- rbindlist(result_list, use.names = TRUE)
effects <- effects[eRegulon %in% test_universe]
effects[, guide_class := fifelse(guide %in% NEGATIVE_CONTROL_GUIDES,
                                 "control", "targeting")]
effects[, fdr_global := p.adjust(p_value, method = "BH"), by = modality]
effects[, `:=`(
  significant_fdr_0_05 = fdr_global < FDR_CUT,
  nominal_p_0_05 = p_value < 0.05
)]
setcolorder(effects, c(
  "threshold_min_cells", "method_id", "method_label", "modality",
  "CellType", "guide", "guide_class", "eRegulon",
  "n_complete_pairs", "n_complete_pair_cohorts",
  "n_target_pseudobulks_model", "n_reference_pseudobulks_model",
  "n_pseudobulks_model", "residual_df", "effect_delta_auc",
  "t_statistic", "p_value", "fdr_global", "significant_fdr_0_05",
  "nominal_p_0_05", "zero_residual_variance"
))
setorder(effects, modality, guide, CellType, eRegulon)
stopifnot(uniqueN(effects$eRegulon) == length(test_universe),
          !anyDuplicated(effects[, .(modality, CellType, guide, eRegulon)]))

# Observed per-animal arm differences for the Mef2c panel.
focal_arm <- arm[eRegulon == FOCAL_EREGULON & CellType == FOCAL_CELLTYPE]
focal_ref <- focal_arm[guide == REFERENCE_GUIDE,
  .(modality, cohort, animal, auc_ref = auc, n_ref = n_cells)]
focal_pair <- merge(
  focal_arm[guide == FOCAL_GUIDE,
            .(modality, cohort, animal, auc, n_cells)],
  focal_ref, by = c("modality", "cohort", "animal")
)
focal_pair[, delta := auc - auc_ref]
focal <- dcast(focal_pair, cohort + animal ~ modality,
               value.var = c("delta", "auc", "auc_ref", "n_cells", "n_ref"))
setorder(focal, cohort, animal)
stopifnot(nrow(focal) == 15L)

cell_counts <- meta_effect[, .(n_cells_arm = .N), by = .(guide, CellType)]
setorder(cell_counts, guide, CellType)

qc <- rbindlist(list(
  rbindlist(design_qc)[, .(
    check = paste("design", modality, CellType, sep = ":"),
    value = paste0(design_rank, "/", n_design_columns),
    status = fifelse(design_rank == n_design_columns, "PASS", "FAIL")
  )],
  data.table(
    check = c("effect_rows", "gene_targeting_hits", "region_targeting_hits",
              "negative_control_hits", "mef2c_animal_rows"),
    value = as.character(c(
      nrow(effects),
      effects[modality == "gene" & guide_class == "targeting", sum(significant_fdr_0_05)],
      effects[modality == "region" & guide_class == "targeting", sum(significant_fdr_0_05)],
      effects[guide_class == "control", sum(significant_fdr_0_05)],
      nrow(focal)
    )),
    status = "PASS"
  )
), use.names = TRUE)
if (qc[, any(status != "PASS")]) stop("primary model QC failed")

write_tsv(effects, "result_primary_effects.tsv")
write_tsv(focal, "result_mef2c_animal_deltas.tsv")
write_tsv(cell_counts, "result_cell_counts.tsv")
write_tsv(eligible, "result_effect_eligibility.tsv")
write_tsv(qc, "result_primary_effects_qc.tsv")

cat("primary model complete\n")
print(effects[eRegulon == FOCAL_EREGULON & CellType == FOCAL_CELLTYPE &
                guide == FOCAL_GUIDE,
              .(modality, effect_delta_auc, t_statistic, p_value, fdr_global,
                n_complete_pairs, n_complete_pair_cohorts)])
