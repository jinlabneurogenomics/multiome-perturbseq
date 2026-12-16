#!/usr/bin/env Rscript
# Audit the constructed direct eRegulons and define the downstream universes.

source(file.path(Sys.getenv("GRN_CODE_DIR", unset = "."), "grn_config.R"))

keep <- c("Region", "Gene", "TF", "eRegulon_name", "is_extended",
          "importance_R2G", "rho_R2G", "importance_TF2G", "rho_TF2G",
          "regulation", "triplet_rank")
triplets <- fread(F_EREG_DIRECT, select = keep)
stopifnot(nrow(triplets) > 0L, !any(triplets$is_extended))

triplets[, mode := "direct"]
triplets[, sign_pair := sub("^.*_direct_", "", eRegulon_name)]
triplets[, sign_tf2g_name := substr(sign_pair, 1L, 1L)]
triplets[, sign_r2g_name := substr(sign_pair, 3L, 3L)]

dichotomise <- function(x) fifelse(x > RHO_THRESHOLD, "+",
                            fifelse(x < -RHO_THRESHOLD, "-", NA_character_))
triplets[, sign_tf2g_rho := dichotomise(rho_TF2G)]
triplets[, sign_r2g_rho := dichotomise(rho_R2G)]

sign_qc <- data.table(
  check = c("undetermined_tf2g", "undetermined_r2g", "tf2g_name_mismatch",
            "r2g_name_mismatch", "regulation_name_mismatch"),
  value = c(
    triplets[is.na(sign_tf2g_rho), .N],
    triplets[is.na(sign_r2g_rho), .N],
    triplets[!is.na(sign_tf2g_rho) & sign_tf2g_rho != sign_tf2g_name, .N],
    triplets[!is.na(sign_r2g_rho) & sign_r2g_rho != sign_r2g_name, .N],
    triplets[fifelse(regulation > 0, "+", "-") != sign_tf2g_name, .N]
  )
)
if (sign_qc[, any(value != 0L)]) {
  print(sign_qc)
  stop("Direct eRegulon sign audit failed")
}

manifest <- triplets[, .(
  TF = unique(TF),
  mode = "direct",
  sign_pair = unique(sign_pair),
  sign_tf2g = unique(sign_tf2g_name),
  sign_r2g = unique(sign_r2g_name),
  n_target_genes = uniqueN(Gene),
  n_target_regions = uniqueN(Region),
  n_triplets = .N,
  rho_tf2g_mean = mean(rho_TF2G),
  rho_tf2g_median = median(rho_TF2G),
  rho_r2g_mean = mean(rho_R2G),
  rho_r2g_median = median(rho_R2G),
  triplet_rank_best = min(as.numeric(triplet_rank)),
  triplet_rank_median = median(as.numeric(triplet_rank))
), by = eRegulon_name]
manifest[, `:=`(
  activator_primary = sign_pair == "+/+",
  fit_universe = sign_r2g == "+",
  unbiased_concordance = sign_pair == "+/+" & n_target_genes >= 30L
)]
setorder(manifest, -activator_primary, TF, sign_pair)

stopifnot(
  manifest[activator_primary == TRUE, .N] == manifest[activator_primary == TRUE, uniqueN(TF)],
  all(manifest[activator_primary == TRUE, grepl("_direct_\\+/\\+$", eRegulon_name)]),
  all(manifest[activator_primary == TRUE, eRegulon_name] %in%
      manifest[fit_universe == TRUE, eRegulon_name])
)

triplet_out <- triplets[, .(
  eRegulon_name, TF, mode, sign_pair, Region, Gene,
  rho_R2G, rho_TF2G, importance_R2G, importance_TF2G,
  triplet_rank = as.numeric(triplet_rank)
)]
setorder(triplet_out, eRegulon_name, triplet_rank, Region, Gene)

input_manifest <- data.table(path = DECLARED_INPUTS)
input_manifest[, `:=`(
  role = c("direct eRegulon triplets", "direct gene-AUC", "direct region-AUC",
           "RNA AnnData for baseline TF expression", "cell metadata",
           "animal-level edgeR DE", "animal-level edgeR DA", "mm39 protein-coding TSS"),
  bytes = file.info(path)$size,
  md5 = unname(tools::md5sum(path))
)]
setcolorder(input_manifest, c("role", "path", "bytes", "md5"))

write_tsv(input_manifest, "result_input_manifest.tsv")
write_tsv(manifest, "result_eregulon_manifest.tsv")
write_tsv(triplet_out, "result_eregulon_triplets.tsv")
write_tsv(sign_qc, "result_eregulon_sign_qc.tsv")

cat("Direct eRegulon handoff validated\n")
cat("triplets:", nrow(triplet_out), "\n")
cat("fit universe:", manifest[fit_universe == TRUE, .N], "\n")
cat("reported direct +/+ universe:", manifest[activator_primary == TRUE, .N], "\n")
