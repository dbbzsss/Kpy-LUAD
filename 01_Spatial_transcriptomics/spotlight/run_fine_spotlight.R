root <- "external_data/KPY_FIG4A_R2_WORK_20261029T161619Z"
source(file.path(root, "05_code", "R2_spotlight_helpers.R"), local = TRUE)
source(file.path(root, "05_code", "R2_spatial_helpers.R"), local = TRUE)
sink(file.path(root, "06_logs", "04_run_fine_spotlight.log"), split = TRUE)
cat("KPY-FIG4A R2 fine spatial deconvolution\nUTC start: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
bundle <- readRDS(file.path(root, "02_models", "fine_spotlight_model.rds"))
model <- bundle$fit
full_classes <- bundle$classes
if (length(full_classes) != 24L || !setequal(rownames(model$topic), full_classes)) stop("Fine model does not contain all 24 mutually exclusive target/background reference classes.")
reported <- c("High-upKpy malignant", "Low-upKpy malignant", "Other epithelial",
  "SPP1+ TREM2+ TAM", "Other macrophages", "Monocytes", "LAMP3+ CCR7+ mature DC", "Other DC",
  "T cells", "NK / ILC", "B / Plasma", "COL11A1+ CTHRC1+ CAF", "Other fibroblasts", "Endothelial", "Pericyte / SMC")
mapping <- data.frame(
  reported_15_class = reported,
  full_model_class_1 = c("High-upKpy malignant", "Low-upKpy malignant", "Normal epithelial", "SPP1+ TREM2+ TAM", "Other macrophages", "Monocytes", "LAMP3+ CCR7+ mature DC", "Other DC", "T cells", "NK / ILC", "B / Plasma", "COL11A1+ CTHRC1+ CAF", "Other fibroblasts", "Endothelial", "Pericyte / SMC"),
  full_model_class_2 = c(NA, NA, "Malignancy-unassigned epithelial", NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA),
  full_model_class_3 = c(NA, NA, "Unresolved epithelial", NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA),
  aggregation_rule = c(rep("One-to-one frozen model category", 2), "Post-hoc sum of Normal, malignancy-unassigned, and unresolved epithelial; separate full-model columns retained", rep("One-to-one frozen model category", 12)),
  stringsAsFactors = FALSE)
r2_write_tsv(mapping, file.path(root, "01_inputs", "FINE_15_REPORTING_AGGREGATION.tsv"))
inp <- r2_read_spatial_inputs()
full_rows <- vector("list", nrow(inp$mapping))
report_rows <- vector("list", nrow(inp$mapping))
qc_rows <- vector("list", nrow(inp$mapping))
for (i in seq_len(nrow(inp$mapping))) {
  m <- inp$mapping[i, , drop = FALSE]
  sec <- r2_read_one_section(as.character(m$gsm), as.character(m$patient_id),
    as.integer(m$in_tissue_spots), m, inp$genes, inp$feature_map, inp$covariates)
  pred <- r2_deconvolve(sec$counts, model, threads = 8L)
  if (!setequal(colnames(pred$mat), full_classes)) stop("Fine result class set differs from full 24-class frozen model for ", m$gsm)
  pred$mat <- pred$mat[, full_classes, drop = FALSE]
  zero <- sec$spots$zero_count_spot
  prop <- r2_check_proportions(pred$mat, zero_rows = zero)
  if (nrow(prop) != nrow(sec$spots)) stop("Fine spot row mismatch for ", m$gsm)
  full_rows[[i]] <- cbind(sec$spots, as.data.frame(prop, check.names = FALSE))
  report <- data.frame(
    `High-upKpy malignant` = prop[, "High-upKpy malignant"],
    `Low-upKpy malignant` = prop[, "Low-upKpy malignant"],
    `Other epithelial` = rowSums(prop[, c("Normal epithelial", "Malignancy-unassigned epithelial", "Unresolved epithelial"), drop = FALSE]),
    `SPP1+ TREM2+ TAM` = prop[, "SPP1+ TREM2+ TAM"],
    `Other macrophages` = prop[, "Other macrophages"], `Monocytes` = prop[, "Monocytes"],
    `LAMP3+ CCR7+ mature DC` = prop[, "LAMP3+ CCR7+ mature DC"], `Other DC` = prop[, "Other DC"],
    `T cells` = prop[, "T cells"], `NK / ILC` = prop[, "NK / ILC"], `B / Plasma` = prop[, "B / Plasma"],
    `COL11A1+ CTHRC1+ CAF` = prop[, "COL11A1+ CTHRC1+ CAF"], `Other fibroblasts` = prop[, "Other fibroblasts"],
    `Endothelial` = prop[, "Endothelial"], `Pericyte / SMC` = prop[, "Pericyte / SMC"],
    check.names = FALSE)
  report_rows[[i]] <- cbind(sec$spots, report)
  residual <- pred$residual
  if (length(residual) != nrow(sec$spots)) residual <- rep(NA_real_, nrow(sec$spots))
  valid <- !zero
  sum_error <- max(abs(rowSums(prop[valid, , drop = FALSE]) - 1))
  qc_rows[[i]] <- data.frame(section_id = m$gsm, patient_id = m$patient_id,
    spots_total = nrow(sec$spots), assigned_spots = sum(valid), zero_count_spots = sum(zero),
    n_nonfinite_assigned = sum(!is.finite(prop[valid, , drop = FALSE])),
    n_negative = sum(prop[valid, , drop = FALSE] < -1e-8, na.rm = TRUE),
    max_abs_sum_to_one_error = sum_error,
    mean_normalized_residual_sum_squares = if (any(is.finite(residual[valid]))) mean(residual[valid], na.rm = TRUE) else NA_real_,
    p95_normalized_residual_sum_squares = if (any(is.finite(residual[valid]))) as.numeric(stats::quantile(residual[valid], .95, names = FALSE, na.rm = TRUE)) else NA_real_,
    stringsAsFactors = FALSE)
  cat("DECONVOLVED ", m$gsm, " spots=", nrow(sec$spots), " zero=", sum(zero),
      " full_classes=", length(full_classes), " sum_error=", format(sum_error, scientific = TRUE), "\n", sep = "")
  rm(sec, pred, prop, report)
  gc(verbose = FALSE)
}
full <- do.call(rbind, full_rows)
reported_table <- do.call(rbind, report_rows)
if (nrow(full) != 41570L || anyDuplicated(full$spot_id) || !identical(full$spot_id, reported_table$spot_id)) stop("Fine output is not aligned to all 41,570 frozen spots.")
zero <- full$zero_count_spot
full_sum <- rowSums(full[, full_classes, drop = FALSE])
if (any(abs(full_sum[!zero] - 1) > 1e-6) || any(!is.na(full_sum[zero]))) stop("Fine full-model proportions fail sum-to-one/zero-input audit.")
r2_write_gz_tsv(reported_table, file.path(root, "03_results", "FIG4A_L2_FIFTEEN_CELL_PROPORTIONS.tsv.gz"))
r2_write_gz_tsv(full, file.path(root, "03_results", "FIG4A_L2_FULL_MODEL_PROPORTIONS.tsv.gz"))
r2_write_tsv(do.call(rbind, qc_rows), file.path(root, "03_results", "FINE_SECTION_QC.tsv"))
r2_write_tsv(data.frame(model = "fine_15_report_plus_background", total_spots = nrow(full),
  assigned_spots = sum(!zero), zero_count_spots = sum(zero), reference_cells = nrow(r2_read_gz_tsv(file.path(root, "01_inputs", "FINE_REFERENCE_CELL_ROSTER.tsv.gz"))),
  n_reported_classes = length(reported), n_full_model_classes = length(full_classes), n_genes = length(bundle$genes),
  other_epithelial_is_posthoc_aggregation = TRUE,
  stringsAsFactors = FALSE), file.path(root, "03_results", "FINE_MODEL_SUMMARY.tsv"))
cat("\nFinished UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
sink()
