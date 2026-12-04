root <- "external_data/KPY_FIG4A_R2_WORK_20261029T161619Z"
source(file.path(root, "05_code", "R2_spotlight_helpers.R"), local = TRUE)
source(file.path(root, "05_code", "R2_spatial_helpers.R"), local = TRUE)
sink(file.path(root, "06_logs", "03_run_coarse_spotlight.log"), split = TRUE)
cat("KPY-FIG4A R2 coarse spatial deconvolution\nUTC start: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
bundle <- readRDS(file.path(root, "02_models", "coarse_spotlight_model.rds"))
model <- bundle$fit
expected <- c("Epithelial", "Myeloid", "T/NK/ILC", "B/Plasma", "Fibroblast/CAF", "Endothelial", "Pericyte/SMC", "Mast")
if (!setequal(rownames(model$topic), expected)) stop("Frozen 8-lineage model profile categories differ from contract.")
inp <- r2_read_spatial_inputs()
rows <- vector("list", nrow(inp$mapping))
qc_rows <- vector("list", nrow(inp$mapping))
for (i in seq_len(nrow(inp$mapping))) {
  m <- inp$mapping[i, , drop = FALSE]
  sec <- r2_read_one_section(as.character(m$gsm), as.character(m$patient_id),
    as.integer(m$in_tissue_spots), m, inp$genes, inp$feature_map, inp$covariates)
  pred <- r2_deconvolve(sec$counts, model, threads = 8L)
  if (!setequal(colnames(pred$mat), expected)) stop("Coarse result class set differs from eight frozen L1 categories for ", m$gsm)
  pred$mat <- pred$mat[, expected, drop = FALSE]
  zero <- sec$spots$zero_count_spot
  prop <- r2_check_proportions(pred$mat, zero_rows = zero)
  if (nrow(prop) != nrow(sec$spots)) stop("Coarse spot row mismatch for ", m$gsm)
  rows[[i]] <- cbind(sec$spots, as.data.frame(prop, check.names = FALSE))
  residual <- pred$residual
  if (length(residual) != nrow(sec$spots)) residual <- rep(NA_real_, nrow(sec$spots))
  valid <- !zero
  prop_sum <- rowSums(prop[valid, , drop = FALSE])
  top <- colnames(prop)[which.max(colMeans(prop[valid, , drop = FALSE]))]
  qc_rows[[i]] <- data.frame(section_id = m$gsm, patient_id = m$patient_id,
    spots_total = nrow(sec$spots), assigned_spots = sum(valid), zero_count_spots = sum(zero),
    n_nonfinite_assigned = sum(!is.finite(prop[valid, , drop = FALSE])),
    n_negative = sum(prop[valid, , drop = FALSE] < -1e-8, na.rm = TRUE),
    max_abs_sum_to_one_error = max(abs(prop_sum - 1)),
    mean_normalized_residual_sum_squares = if (any(is.finite(residual[valid]))) mean(residual[valid], na.rm = TRUE) else NA_real_,
    p95_normalized_residual_sum_squares = if (any(is.finite(residual[valid]))) as.numeric(stats::quantile(residual[valid], .95, names = FALSE, na.rm = TRUE)) else NA_real_,
    highest_section_mean_lineage = top, stringsAsFactors = FALSE)
  cat("DECONVOLVED ", m$gsm, " spots=", nrow(sec$spots), " zero=", sum(zero),
      " sum_error=", format(max(abs(prop_sum - 1)), scientific = TRUE), "\n", sep = "")
  rm(sec, pred, prop)
  gc(verbose = FALSE)
}
coarse <- do.call(rbind, rows)
if (nrow(coarse) != 41570L || anyDuplicated(coarse$spot_id)) stop("Coarse output is not one row per 41,570 frozen spots.")
class_sum <- rowSums(coarse[, expected, drop = FALSE], na.rm = FALSE)
zero <- coarse$zero_count_spot
if (any(abs(class_sum[!zero] - 1) > 1e-6) || any(!is.na(class_sum[zero]))) stop("Coarse final class proportions fail sum-to-one/zero-input audit.")
r2_write_gz_tsv(coarse, file.path(root, "03_results", "FIG4A_L1_EIGHT_CELL_PROPORTIONS.tsv.gz"))
r2_write_tsv(do.call(rbind, qc_rows), file.path(root, "03_results", "COARSE_SECTION_QC.tsv"))
residuals <- do.call(rbind, lapply(rows, function(x) data.frame(section_id = x$section_id,
  spot_id = x$spot_id, zero_count_spot = x$zero_count_spot)))
r2_write_tsv(data.frame(model = "coarse_8_L1", total_spots = nrow(coarse),
  assigned_spots = sum(!zero), zero_count_spots = sum(zero), reference_cells = nrow(r2_read_gz_tsv(file.path(root, "01_inputs", "COARSE_REFERENCE_CELL_ROSTER.tsv.gz"))),
  n_classes = length(expected), n_genes = length(bundle$genes), stringsAsFactors = FALSE),
  file.path(root, "03_results", "COARSE_MODEL_SUMMARY.tsv"))
cat("\nFinished UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
sink()
