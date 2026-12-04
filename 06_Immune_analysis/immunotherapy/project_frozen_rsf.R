.libPaths(c("external_data/KPY_FIG4_D2_20261103T031620Z", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(randomForestSRC)
})

root <- "external_data/KPY_FIG5_D2_IMMUNOTHERAPY_RESPONSE_COHORTS_20261104T034517Z"
model_root <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
coverage_root <- file.path(root, "03_FEATURE_COVERAGE")
projection_root <- file.path(root, "04_RSF_PROJECTION")
review_root <- file.path(root, "08_REVIEW")
dir.create(projection_root, recursive = TRUE, showWarnings = FALSE)
dir.create(review_root, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) fread(path, sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = c("", "NA"))
write_tsv <- function(x, path) fwrite(x, path, sep = "\t", na = "", quote = FALSE)

model_path <- file.path(model_root, "04_MODELS/RSF/RSF_selected_final_model.rds")
map_path <- file.path(model_root, "02_FROZEN_DATA/KPY314_TO_COMMON222_MAPPING.tsv")
manifest_path <- file.path(model_root, "04_MODELS/MODEL_MANIFEST.tsv")
preproc_path <- file.path(model_root, "04_MODELS/MODEL_PREPROCESSING_MANIFEST.tsv")
stopifnot(file.exists(model_path), file.exists(map_path), file.exists(manifest_path), file.exists(preproc_path))
model_map <- read_tsv(map_path)
genes <- as.character(model_map$gene_symbol[toupper(as.character(model_map$model_input_222)) == "TRUE"])
if (length(genes) != 222L || anyDuplicated(genes)) stop("Frozen feature contract must contain 222 unique genes")
manifest <- read_tsv(manifest_path)
mr <- manifest[manifest$algorithm == "RSF" & manifest$selected_final_model == TRUE, , drop = FALSE]
if (nrow(mr) != 1L || mr$selected_config != "RSF_NODESIZE15" || as.integer(mr$n_input_genes) != 222L) stop("Frozen RSF manifest mismatch")
orientation <- as.numeric(mr$risk_orientation_sign)
if (length(orientation) != 1L || orientation != 1) stop("Unexpected frozen RSF risk orientation")
fit <- readRDS(model_path)
if (!is.list(fit) || !inherits(fit$model, "rfsrc")) stop("Frozen RSF wrapper or embedded rfsrc model is not readable")
if (!is.null(fit$genes) && !identical(as.character(fit$genes), genes)) stop("Model wrapper gene order differs from frozen 222-gene map")

predict_rsf <- function(z, cohort) {
  if (!identical(colnames(z), genes)) stop(cohort, ": feature order differs from frozen 222")
  if (ncol(z) != 222L || any(!is.finite(z))) stop(cohort, ": model input is incomplete or non-finite")
  colnames(z) <- paste0("X", sprintf("%03d", seq_along(genes)))
  pred <- as.numeric(predict(fit$model, newdata = as.data.frame(z, check.names = FALSE))$predicted)
  if (length(pred) != nrow(z) || any(!is.finite(pred))) stop(cohort, ": RSF prediction output failed QC")
  orientation * pred
}

# PRJEB23709: only the 73 unique pretreatment patients have a complete, response-mapped matrix.
prj_input_path <- file.path(projection_root, "PRJEB23709_KPY222_MODEL_INPUT.tsv")
if (!file.exists(prj_input_path)) stop("PRJEB23709 complete frozen 222-feature model input is missing")
prj <- read_tsv(prj_input_path)
meta_cols <- c("patient_id", "sample_id", "treatment", "sample_timing", "response_original", "response_group")
if (!all(c(meta_cols, genes) %in% names(prj))) stop("PRJEB model input lacks metadata or frozen features")
if (!identical(names(prj)[match(genes, names(prj))], genes)) stop("PRJEB model features are not in exact frozen order")
if (nrow(prj) != 73L || anyDuplicated(prj$patient_id) || any(prj$sample_timing != "pre-treatment")) stop("PRJEB model roster must be 73 unique pretreatment patients")
if (any(!prj$response_group %in% c("R", "NR"))) stop("PRJEB response labels are unresolved")
prj_z <- as.matrix(prj[, genes, drop = FALSE])
storage.mode(prj_z) <- "double"
prj_score <- predict_rsf(prj_z, "PRJEB23709")
prj_pred <- data.frame(
  cohort = "PRJEB23709", patient_id = prj$patient_id, sample_id = prj$sample_id,
  histology = "metastatic melanoma", treatment = prj$treatment, sample_timing = prj$sample_timing,
  response_original = prj$response_original, response_group = prj$response_group,
  RSF_risk_score = prj_score, feature_coverage = "222/222", prediction_status = "PROJECTED_FROZEN_RSF",
  stringsAsFactors = FALSE
)
write_tsv(prj_pred, file.path(projection_root, "PRJEB23709_RSF_PREDICTIONS.tsv.gz"))

# GSE126044: keep the clinical roster, but never project a reduced-feature model.
gse_meta <- read_tsv(file.path(root, "02_PUBLIC_DATA/GSE126044/SAMPLE_METADATA.tsv"))
gse_cov <- read_tsv(file.path(coverage_root, "GSE126044_KPY222_COVERAGE.tsv"))
gse_missing <- as.character(gse_cov$gene_symbol[!gse_cov$detected])
if (nrow(gse_meta) != 16L || length(gse_missing) == 0L) stop("GSE126044 roster or feature-gate status is unexpected")
gse_pred <- data.frame(
  cohort = "GSE126044", patient_id = gse_meta$patient_id, sample_id = gse_meta$sample_id,
  histology = gse_meta$histology, treatment = gse_meta$treatment, sample_timing = gse_meta$sample_timing,
  response_original = gse_meta$response_original, response_group = gse_meta$response_group,
  RSF_risk_score = NA_real_, feature_coverage = sprintf("%d/222", sum(gse_cov$detected)),
  prediction_status = "BLOCKED_INCOMPLETE_222_FEATURE_COVERAGE", stringsAsFactors = FALSE
)
write_tsv(gse_pred, file.path(projection_root, "GSE126044_RSF_PREDICTIONS.tsv.gz"))
all_pred <- rbind(gse_pred, prj_pred)
write_tsv(all_pred, file.path(projection_root, "IMMUNOTHERAPY_ALL_PATIENT_PREDICTIONS.tsv.gz"))

model_qc <- data.frame(
  cohort = c("GSE126044", "PRJEB23709"),
  n_patients = c(nrow(gse_pred), nrow(prj_pred)),
  model_features_required = 222L,
  model_features_available = c(sum(gse_cov$detected), 222L),
  zero_variance_features = c(sum(gse_cov$zero_variance, na.rm = TRUE), 0L),
  model_sha256 = as.character(mr$model_sha256),
  selected_config = as.character(mr$selected_config),
  risk_orientation_sign = orientation,
  projection_status = c("BLOCKED_INCOMPLETE_222_FEATURE_COVERAGE", "PROJECTED_FROZEN_RSF"),
  stringsAsFactors = FALSE
)
write_tsv(model_qc, file.path(projection_root, "RISK_SCORE_QC.tsv"))
write_tsv(data.frame(cohort = "PRJEB23709", n = nrow(prj_pred), n_finite = sum(is.finite(prj_pred$RSF_risk_score)),
                     mean = mean(prj_pred$RSF_risk_score), sd = sd(prj_pred$RSF_risk_score),
                     min = min(prj_pred$RSF_risk_score), max = max(prj_pred$RSF_risk_score),
                     model_sha256 = as.character(mr$model_sha256), stringsAsFactors = FALSE),
          file.path(projection_root, "PRJEB23709_SCORE_DISTRIBUTION_QC.tsv"))
message("Frozen RSF projection completed for PRJEB23709: 73/73 baseline patients; GSE126044 blocked at ",
        sum(gse_cov$detected), "/222 features (missing: ", paste(gse_missing, collapse = ", "), ")")
