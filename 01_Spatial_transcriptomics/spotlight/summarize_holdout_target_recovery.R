root <- "external_data/KPY_FIG4A_R2_WORK_20261029T161619Z"
source(file.path(root, "05_code", "R2_spotlight_helpers.R"), local = TRUE)
log_path <- file.path(root, "06_logs", "06_holdout_target_recovery.log")
sink(log_path, split = TRUE)
cat("Summarize existing patient-held-out pseudo-mixture recovery; no model refit.\n")
infile <- file.path(root, "03_results", "PATIENT_HELDOUT_VALIDATION.tsv.gz")
d <- data.table::fread(infile, sep = "\t", na.strings = c("NA", ""), data.table = FALSE)
required <- c("pseudo_spot_id", "patient_id", "model", "mix_type", "reference_class", "true_fraction", "estimated_fraction")
if (!all(required %in% names(d))) stop("Missing validation fields: ", paste(setdiff(required, names(d)), collapse = ", "))
fine_targets <- c("High-upKpy malignant", "Low-upKpy malignant", "Middle-upKpy malignant",
             "SPP1+ TREM2+ TAM", "LAMP3+ CCR7+ mature DC", "COL11A1+ CTHRC1+ CAF",
             "Normal epithelial", "Malignancy-unassigned epithelial")
coarse_targets <- c("Epithelial", "Myeloid", "T/NK/ILC", "B/Plasma", "Fibroblast/CAF", "Endothelial", "Pericyte/SMC", "Mast")
d <- d[(d$model == "coarse" & d$reference_class %in% coarse_targets) |
       (d$model %in% c("fine", "fine_no314") & d$reference_class %in% fine_targets), , drop = FALSE]
metric <- function(x, label, group_vars = character()) {
  split_key <- if (length(group_vars)) interaction(x[, group_vars, drop = FALSE], drop = TRUE, lex.order = TRUE) else factor(rep("ALL", nrow(x)))
  out <- lapply(split(x, split_key), function(z) {
    ok <- is.finite(z$true_fraction) & is.finite(z$estimated_fraction)
    z <- z[ok, , drop = FALSE]
    data.frame(
      subset = label,
      n_pseudo_spots = length(unique(z$pseudo_spot_id)),
      n_rows = nrow(z),
      n_patients = length(unique(z$patient_id)),
      patient_id = if (length(unique(z$patient_id)) == 1L) unique(z$patient_id) else NA_character_,
      model = unique(z$model)[1], reference_class = unique(z$reference_class)[1],
      mix_type = if (length(unique(z$mix_type)) == 1L) unique(z$mix_type) else "MULTIPLE",
      true_mean = mean(z$true_fraction), estimate_mean = mean(z$estimated_fraction),
      pearson_r = if (nrow(z) > 2L && stats::sd(z$true_fraction) > 0 && stats::sd(z$estimated_fraction) > 0) stats::cor(z$true_fraction, z$estimated_fraction) else NA_real_,
      spearman_rho = if (nrow(z) > 2L && stats::sd(z$true_fraction) > 0 && stats::sd(z$estimated_fraction) > 0) suppressWarnings(stats::cor(z$true_fraction, z$estimated_fraction, method = "spearman")) else NA_real_,
      mae = mean(abs(z$estimated_fraction - z$true_fraction)),
      rmse = sqrt(mean((z$estimated_fraction - z$true_fraction)^2)),
      bias = mean(z$estimated_fraction - z$true_fraction),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

summary_rows <- list()
for (model in c("coarse", "fine", "fine_no314")) for (cl in if (model == "coarse") coarse_targets else fine_targets) {
  x <- d[d$model == model & d$reference_class == cl, , drop = FALSE]
  if (!nrow(x)) next
  summary_rows[[length(summary_rows) + 1L]] <- metric(x, "ALL_MIXTURES")[, c("subset", "n_pseudo_spots", "n_rows", "n_patients", "model", "reference_class", "mix_type", "true_mean", "estimate_mean", "pearson_r", "spearman_rho", "mae", "rmse", "bias")]
  for (nm in c("POSITIVE_ONLY", "PURE_ONLY", "PAIR_OR_GENERAL_POSITIVE")) {
    y <- if (nm == "POSITIVE_ONLY") x[x$true_fraction > 0, , drop = FALSE] else if (nm == "PURE_ONLY") x[x$mix_type == "pure" & x$true_fraction > 0, , drop = FALSE] else x[x$true_fraction > 0 & x$mix_type != "pure", , drop = FALSE]
    if (nrow(y)) summary_rows[[length(summary_rows) + 1L]] <- metric(y, nm)[, c("subset", "n_pseudo_spots", "n_rows", "n_patients", "model", "reference_class", "mix_type", "true_mean", "estimate_mean", "pearson_r", "spearman_rho", "mae", "rmse", "bias")]
  }
}
summary <- do.call(rbind, summary_rows)
utils::write.table(summary, file.path(root, "03_results", "PATIENT_HELDOUT_TARGET_RECOVERY_SUMMARY.tsv"),
                   sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = "NA")
patient_rows <- list()
for (model in c("coarse", "fine", "fine_no314")) for (cl in if (model == "coarse") coarse_targets else fine_targets) for (pid in unique(d$patient_id)) {
  x <- d[d$model == model & d$reference_class == cl & d$patient_id == pid & d$true_fraction > 0 & d$mix_type != "pure", , drop = FALSE]
  if (!nrow(x)) next
  row <- metric(x, "PATIENT_POSITIVE_ONLY")
  row$subset <- "PATIENT_POSITIVE_ONLY"
  patient_rows[[length(patient_rows) + 1L]] <- row
}
patient <- do.call(rbind, patient_rows)
utils::write.table(patient, file.path(root, "03_results", "PATIENT_HELDOUT_TARGET_RECOVERY_BY_PATIENT.tsv"),
                   sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = "NA")
cat("\nTarget-positive validation summaries (fine model):\n")
print(summary[summary$model == "fine" & summary$subset %in% c("POSITIVE_ONLY", "PURE_ONLY"),
              c("reference_class", "subset", "n_pseudo_spots", "n_patients", "true_mean", "estimate_mean", "pearson_r", "mae", "bias")], row.names = FALSE)
cat("\nPer-patient positive recovery:\n")
print(patient[patient$model == "fine" & patient$reference_class %in% c("High-upKpy malignant", "Low-upKpy malignant", "SPP1+ TREM2+ TAM", "LAMP3+ CCR7+ mature DC", "COL11A1+ CTHRC1+ CAF"),
              c("patient_id", "reference_class", "n_pseudo_spots", "true_mean", "estimate_mean", "pearson_r", "mae", "bias")], row.names = FALSE)
cat("\nTarget-positive validation summaries (coarse model):\n")
print(summary[summary$model == "coarse" & summary$subset %in% c("POSITIVE_ONLY", "PURE_ONLY"),
              c("reference_class", "subset", "n_pseudo_spots", "n_patients", "true_mean", "estimate_mean", "pearson_r", "mae", "bias")], row.names = FALSE)
cat("Finished UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
sink()
