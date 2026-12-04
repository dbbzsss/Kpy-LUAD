.libPaths(c("external_data/KPY_FIG4_D2_20261103T031620Z", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(randomForestSRC)
  library(survival)
})
Surv <- survival::Surv

root <- "external_data/KPY_FIG5_D2_IMMUNOTHERAPY_RESPONSE_COHORTS_20261104T034517Z"
model_root <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
out <- file.path(root, "09_218_FEATURE_COMPATIBILITY")
fig_dir <- file.path(out, "FIGURE5C_218_FEATURE_MODEL")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) fread(path, sep = "\t", data.table = FALSE, check.names = FALSE,
                                 na.strings = c("", "NA"))
write_tsv <- function(x, path) fwrite(x, path, sep = "\t", na = "", quote = FALSE)
sha256 <- function(path) {
  out <- system2("powershell", c("-NoProfile", "-Command",
                    shQuote(paste0("(Get-FileHash -LiteralPath '", normalizePath(path, winslash = "\\"), "' -Algorithm SHA256).Hash"))),
                 stdout = TRUE, stderr = TRUE)
  if (length(out) != 1L || nchar(out) != 64L) return(NA_character_)
  tolower(out)
}

map_path <- file.path(model_root, "02_FROZEN_DATA/KPY314_TO_COMMON222_MAPPING.tsv")
tcga_path <- file.path(model_root, "02_FROZEN_DATA/TEN_COHORT_MODEL_READY_MATRIX.tsv.gz")
original_model_path <- file.path(model_root, "04_MODELS/RSF/RSF_selected_final_model.rds")
gse_log_path <- file.path(root, "04_RSF_PROJECTION/GSE126044_KPY222_LOGCPM.tsv")
gse_meta_path <- file.path(root, "02_PUBLIC_DATA/GSE126044/SAMPLE_METADATA.tsv")
prj_log_path <- file.path(root, "04_RSF_PROJECTION/PRJEB23709_KPY222_LOGCPM.tsv")
prj_input_path <- file.path(root, "04_RSF_PROJECTION/PRJEB23709_KPY222_MODEL_INPUT.tsv")
coverage_path <- file.path(root, "03_FEATURE_COVERAGE/GSE126044_KPY222_COVERAGE.tsv")
split_usage_path <- file.path(root, "03_FEATURE_COVERAGE/GSE126044_MISSING_FEATURE_SPLIT_USAGE.tsv")
stopifnot(file.exists(map_path), file.exists(tcga_path), file.exists(original_model_path),
          file.exists(gse_log_path), file.exists(gse_meta_path), file.exists(prj_log_path),
          file.exists(prj_input_path), file.exists(coverage_path), file.exists(split_usage_path))

map <- read_tsv(map_path)
genes222 <- as.character(map$gene_symbol[toupper(as.character(map$model_input_222)) == "TRUE"])
if (length(genes222) != 222L || anyDuplicated(genes222)) stop("Frozen 222-gene definition failed")
coverage <- read_tsv(coverage_path)
available218 <- genes222[genes222 %in% as.character(coverage$gene_symbol[coverage$detected])]
missing4 <- setdiff(genes222, available218)
if (length(available218) != 218L || length(missing4) != 4L) stop("Expected exactly 218 observed and 4 unavailable GSE model features")
split_usage <- read_tsv(split_usage_path)
if (!setequal(as.character(split_usage$gene_symbol), missing4) ||
    !all(split_usage$used_in_any_tree %in% TRUE)) stop("Missing-feature tree-use audit is incomplete or changed")

# The feature gate is based only on assay coverage, never response labels.
write_tsv(data.frame(model_input_rank_222 = match(available218, genes222), gene_symbol = available218,
                     source = "frozen 222-gene list intersected with GSE126044 measured genes",
                     stringsAsFactors = FALSE), file.path(out, "KPY_SHARED_218_GENE_LIST.tsv"))
write_tsv(data.frame(model_input_rank_222 = match(missing4, genes222), gene_symbol = missing4,
                     detected = FALSE, used_in_original_RSF_split = TRUE,
                     stringsAsFactors = FALSE), file.path(out, "FOUR_MISSING_FEATURES_AND_ORIGINAL_SPLIT_USE.tsv"))

# Validate exact input scaling against the original, frozen TCGA-trained model's saved X matrix.
original_bundle <- readRDS(original_model_path)
if (!inherits(original_bundle$model, "rfsrc") || !identical(as.character(original_bundle$genes), genes222)) {
  stop("Original frozen RSF bundle does not match the 222-feature contract")
}
all_data <- read_tsv(tcga_path)
tcga <- all_data[all_data$cohort == "TCGA_LUAD", , drop = FALSE]
if (nrow(tcga) != 504L || sum(tcga$OS_event == 1L) != 182L || sum(tcga$OS_event == 0L) != 322L ||
    anyDuplicated(tcga$patient_id) || any(!is.finite(tcga$OS_time) | tcga$OS_time <= 0)) {
  stop("Frozen TCGA training cohort invariant failed")
}
if (!identical(as.character(original_bundle$training_patient_ids), as.character(tcga$patient_id))) {
  stop("TCGA training patient order differs from original frozen RSF")
}
x222 <- as.matrix(tcga[, genes222, drop = FALSE])
storage.mode(x222) <- "double"
center222 <- colMeans(x222)
scale222 <- apply(x222, 2L, sd)
if (any(!is.finite(scale222) | scale222 <= 0)) stop("TCGA training features contain zero variance")
z222 <- sweep(sweep(x222, 2L, center222, "-"), 2L, scale222, "/")
colnames(z222) <- paste0("X", sprintf("%03d", seq_along(genes222)))
saved_x <- as.matrix(original_bundle$model$forest$xvar)
if (!identical(colnames(saved_x), colnames(z222)) || !identical(dim(saved_x), dim(z222))) stop("Original forest training X schema mismatch")
max_scale_diff <- max(abs(saved_x - z222))
if (!is.finite(max_scale_diff) || max_scale_diff > 1e-8) stop("Reconstructed TCGA training scaling differs from original fitted RSF")

# Fit a separate, clearly labeled 218-feature compatibility model on TCGA only.
# The original 222-feature RSF is never changed or overwritten.
x218 <- z222[, match(available218, genes222), drop = FALSE]
colnames(x218) <- paste0("X", sprintf("%03d", seq_along(available218)))
training_df <- as.data.frame(x218, check.names = FALSE)
training_df$OS_time <- as.numeric(tcga$OS_time)
training_df$OS_event <- as.integer(tcga$OS_event)
training_df <- training_df[, c("OS_time", "OS_event", colnames(x218)), drop = FALSE]
rsf_seed <- 20271103L # frozen D2 final-RSF seed: 20261103 + first algorithm index * 100000
rsf_mtry <- as.integer(original_bundle$model$mtry)
if (length(rsf_mtry) != 1L || is.na(rsf_mtry) || rsf_mtry < 1L) stop("Original frozen RSF mtry cannot be recovered")
set.seed(rsf_seed)
fit218 <- randomForestSRC::rfsrc(
  Surv(OS_time, OS_event) ~ ., data = training_df,
  ntree = 300L, nodesize = 15L, splitrule = "logrank",
  mtry = rsf_mtry,
  importance = FALSE, proximity = FALSE, forest = TRUE,
  seed = rsf_seed, nthread = 1L
)

cindex <- function(time, event, score) {
  as.numeric(survival::concordance(survival::Surv(time, event) ~ score,
                                    reverse = TRUE)$concordance)
}
tcga_raw_pred <- as.numeric(predict(fit218, newdata = as.data.frame(x218, check.names = FALSE))$predicted)
if (length(tcga_raw_pred) != nrow(tcga) || any(!is.finite(tcga_raw_pred))) stop("218-feature TCGA fitted predictions failed")
c_plus <- cindex(tcga$OS_time, tcga$OS_event, tcga_raw_pred)
c_minus <- cindex(tcga$OS_time, tcga$OS_event, -tcga_raw_pred)
orientation218 <- if (is.finite(c_minus) && c_minus > c_plus) -1 else 1

bundle218 <- list(
  algorithm = "RSF_218_SHARED_FEATURE_COMPATIBILITY_ONLY",
  config = list(config_id = "RSF_NODESIZE15_218_SHARED_FEATURES", nodesize = 15L,
                ntree = 300L, splitrule = "logrank", mtry = rsf_mtry, seed = rsf_seed),
  model = fit218, genes = available218,
  feature_names = colnames(x218), center = center222[match(available218, genes222)],
  scale = scale222[match(available218, genes222)],
  risk_orientation_sign = orientation218,
  training_patient_ids = tcga$patient_id,
  training_cohort = "TCGA_LUAD_only",
  external_outcomes_used_for_fit = FALSE,
  original_222_model_sha256 = sha256(original_model_path),
  original_222_model_unchanged = TRUE,
  available_feature_count = 218L, unavailable_original_features = missing4,
  preprocessing_contract = "TCGA training z-score; external cohort-wise z-score from log2-CPM; TMM/logCPM source transformation unchanged",
  stringsAsFactors = FALSE
)
model_path <- file.path(out, "RSF_218_SHARED_FEATURE_COMPATIBILITY_MODEL.rds")
saveRDS(bundle218, model_path, compress = "xz")

predict218 <- function(z, cohort) {
  if (!identical(colnames(z), bundle218$feature_names) || ncol(z) != 218L || any(!is.finite(z))) {
    stop(cohort, ": 218-feature model input is incomplete, nonfinite, or unordered")
  }
  p <- orientation218 * as.numeric(predict(fit218, newdata = as.data.frame(z, check.names = FALSE))$predicted)
  if (length(p) != nrow(z) || any(!is.finite(p))) stop(cohort, ": 218-feature RSF projection failed")
  p
}

cohort_z <- function(x, genes, cohort) {
  if (!all(genes %in% colnames(x))) stop(cohort, ": required shared gene missing")
  xx <- as.matrix(x[, genes, drop = FALSE]); storage.mode(xx) <- "double"
  if (any(!is.finite(xx))) stop(cohort, ": nonfinite logCPM input")
  mu <- colMeans(xx); ss <- apply(xx, 2L, sd)
  zero <- !is.finite(ss) | ss == 0
  ss[zero] <- 1
  zz <- sweep(sweep(xx, 2L, mu, "-"), 2L, ss, "/")
  colnames(zz) <- paste0("X", sprintf("%03d", seq_along(genes)))
  list(z = zz, center = mu, scale = ss, zero_sd = zero)
}

# GSE126044: reuse existing official count-derived, all-gene-TMM log2-CPM values.
gse_log <- read_tsv(gse_log_path)
gse_meta <- read_tsv(gse_meta_path)
if (nrow(gse_meta) != 16L || anyDuplicated(gse_meta$patient_id) ||
    !all(c("patient_id", "sample_id", "response_group", "sample_timing") %in% names(gse_meta)) ||
    any(gse_meta$sample_timing != "pre-treatment")) stop("GSE126044 baseline response roster invariant failed")
gse_meta_cols <- c("patient_id", "sample_id", "response_original", "response_group")
if (!all(gse_meta_cols %in% names(gse_log))) stop("GSE126044 logCPM table lacks its frozen metadata fields")
gse_expr <- as.matrix(gse_log[, available218, drop = FALSE]); storage.mode(gse_expr) <- "double"
gse_norm <- cohort_z(gse_expr, available218, "GSE126044")
if (any(gse_norm$zero_sd)) stop("GSE126044 has constant features in the shared 218-gene set")
gse_scores <- predict218(gse_norm$z, "GSE126044")
gse_prediction <- data.frame(
  cohort = "GSE126044", patient_id = gse_log$patient_id, sample_id = gse_log$sample_id,
  histology = "NSCLC; sample-level histology unavailable in GEO", treatment = "anti-PD-1; sample-level drug unavailable",
  sample_timing = gse_meta$sample_timing[match(gse_log$patient_id, gse_meta$patient_id)],
  response_original = gse_log$response_original, response_group = gse_log$response_group,
  RSF_risk_score = gse_scores, feature_coverage_observed = "218/222",
  model_input_features = 218L, prediction_status = "PROJECTED_SEPARATE_TCGA_TRAINED_218_FEATURE_COMPATIBILITY_MODEL",
  model_sha256 = sha256(model_path), stringsAsFactors = FALSE
)
if (nrow(gse_prediction) != 16L || any(!gse_prediction$response_group %in% c("R", "NR")) ||
    any(!is.finite(gse_prediction$RSF_risk_score))) stop("GSE126044 218-feature prediction QC failed")

# PRJEB23709: score with the same auxiliary 218-feature model as a comparability cohort.
prj_log <- read_tsv(prj_log_path)
prj_input <- read_tsv(prj_input_path)
if (nrow(prj_input) != 73L || !all(available218 %in% names(prj_input))) stop("PRJEB23709 shared-feature input schema failed")
prj_expr <- as.matrix(prj_log[, available218, drop = FALSE]); storage.mode(prj_expr) <- "double"
prj_norm <- cohort_z(prj_expr, available218, "PRJEB23709")
if (any(prj_norm$zero_sd)) stop("PRJEB23709 has constant features in the shared 218-gene set")
prj_scores <- predict218(prj_norm$z, "PRJEB23709")
prj_meta <- prj_input[, c("patient_id", "sample_id", "treatment", "sample_timing", "response_original", "response_group"), drop = FALSE]
if (!identical(as.character(prj_meta$patient_id), as.character(prj_log$patient_id))) stop("PRJEB23709 logCPM/input patient order mismatch")
prj_prediction <- data.frame(
  cohort = "PRJEB23709", patient_id = prj_meta$patient_id, sample_id = prj_meta$sample_id,
  histology = "metastatic melanoma", treatment = prj_meta$treatment, sample_timing = prj_meta$sample_timing,
  response_original = prj_meta$response_original, response_group = prj_meta$response_group,
  RSF_risk_score = prj_scores, feature_coverage_observed = "218/222",
  model_input_features = 218L, prediction_status = "PROJECTED_SEPARATE_TCGA_TRAINED_218_FEATURE_COMPATIBILITY_MODEL",
  model_sha256 = sha256(model_path), stringsAsFactors = FALSE
)
if (nrow(prj_prediction) != 73L || any(!is.finite(prj_prediction$RSF_risk_score))) stop("PRJEB23709 218-feature projection QC failed")
pred <- rbind(gse_prediction, prj_prediction)
write_tsv(pred, file.path(out, "RSF_218_SHARED_FEATURE_PATIENT_PREDICTIONS.tsv"))
write_tsv(data.frame(cohort = "TCGA_LUAD", patient_id = tcga$patient_id, OS_time = tcga$OS_time,
                     OS_event = tcga$OS_event, RSF_risk_score = orientation218 * tcga_raw_pred,
                     model_role = "model-development-only apparent fit; not external validation",
                     stringsAsFactors = FALSE), file.path(out, "TCGA_218_MODEL_DEVELOPMENT_SCORES.tsv"))

# Preserve the original frozen 222-feature PRJEB scores and compare the separate model only descriptively.
prj_original <- read_tsv(file.path(root, "04_RSF_PROJECTION/PRJEB23709_RSF_PREDICTIONS.tsv.gz"))
if (nrow(prj_original) != 73L || anyDuplicated(prj_original$patient_id)) stop("Original PRJEB 222-feature prediction roster failed")
prj_cmp <- merge(prj_original[, c("patient_id", "RSF_risk_score")],
                 prj_prediction[, c("patient_id", "RSF_risk_score")], by = "patient_id",
                 suffixes = c("_frozen222", "_compat218"), sort = FALSE)
if (nrow(prj_cmp) != 73L) stop("Unable to match original 222 and compatibility 218 PRJEB scores")
rho <- suppressWarnings(cor(prj_cmp$RSF_risk_score_frozen222, prj_cmp$RSF_risk_score_compat218,
                            method = "spearman", use = "complete.obs"))
write_tsv(data.frame(n_matched_patients = nrow(prj_cmp), spearman_frozen222_vs_compat218 = rho,
                     comparison_role = "descriptive cross-model score concordance; not model equivalence",
                     stringsAsFactors = FALSE), file.path(out, "PRJEB_222_VS_218_SCORE_CONCORDANCE.tsv"))
write_tsv(prj_cmp, file.path(out, "PRJEB_222_VS_218_PATIENT_SCORE_COMPARISON.tsv"))

auc_delong <- function(score, response) {
  pos <- score[response == "NR"]; neg <- score[response == "R"]
  if (length(pos) < 2L || length(neg) < 2L) return(c(auc = NA_real_, lower = NA_real_, upper = NA_real_, se = NA_real_))
  phi <- outer(pos, neg, function(a, b) ifelse(a > b, 1, ifelse(a == b, 0.5, 0)))
  v10 <- rowMeans(phi); v01 <- colMeans(phi); auc <- mean(phi)
  se <- sqrt(max(stats::var(v10) / length(pos) + stats::var(v01) / length(neg), 0))
  c(auc = auc, lower = max(0, auc - qnorm(0.975) * se), upper = min(1, auc + qnorm(0.975) * se), se = se)
}
resp_summary <- do.call(rbind, lapply(split(pred, pred$cohort), function(d) {
  nr <- d$RSF_risk_score[d$response_group == "NR"]; r <- d$RSF_risk_score[d$response_group == "R"]
  w <- stats::wilcox.test(nr, r, exact = FALSE, correct = TRUE)
  ac <- auc_delong(d$RSF_risk_score, as.character(d$response_group))
  data.frame(cohort = d$cohort[1], n = nrow(d), n_NR = length(nr), n_R = length(r),
             NR_median = median(nr), NR_Q1 = unname(quantile(nr, .25)), NR_Q3 = unname(quantile(nr, .75)),
             R_median = median(r), R_Q1 = unname(quantile(r, .25)), R_Q3 = unname(quantile(r, .75)),
             median_difference_NR_minus_R = median(nr) - median(r), wilcoxon_p = w$p.value,
             auc_NR_positive = unname(ac["auc"]), auc_ci95_lower = unname(ac["lower"]),
             auc_ci95_upper = unname(ac["upper"]), n_complete = sum(is.finite(d$RSF_risk_score)),
             model = "separate 218-feature RSF; fixed nodesize=15/ntree=300/logrank; trained on TCGA-LUAD only",
             interpretation = "exploratory external projection; not the frozen original 222-feature model",
             stringsAsFactors = FALSE)
}))
write_tsv(resp_summary, file.path(out, "RESPONSE_ASSOCIATION_218_SHARED_FEATURE_MODEL.tsv"))
write_tsv(data.frame(
  cohort = "TCGA_LUAD", n_training = nrow(tcga), deaths = sum(tcga$OS_event == 1L),
  censored = sum(tcga$OS_event == 0L), features = 218L, nodesize = 15L, ntree = 300L, mtry = rsf_mtry,
  splitrule = "logrank", seed = rsf_seed, risk_orientation_sign = orientation218,
  apparent_train_cindex_raw = c_plus, apparent_train_cindex_flipped = c_minus,
  original_222_training_scale_max_absolute_difference = max_scale_diff,
  original_222_model_sha256 = sha256(original_model_path),
  compatibility_model_sha256 = sha256(model_path),
  external_outcomes_used_for_fit = FALSE, hyperparameters_retuned_on_external_cohorts = FALSE,
  stringsAsFactors = FALSE
), file.path(out, "218_MODEL_FIT_MANIFEST.tsv"))
write_tsv(data.frame(gene_symbol = available218, observed_in_GSE126044 = TRUE,
                     model_feature_order = seq_along(available218), stringsAsFactors = FALSE),
          file.path(out, "218_MODEL_FEATURE_ORDER.tsv"))

message("218-feature compatibility RSF fit/project complete. TCGA n=", nrow(tcga),
        "; GSE n=", nrow(gse_prediction), "; PRJEB n=", nrow(prj_prediction),
        "; orientation=", orientation218, "; model_sha256=", sha256(model_path))
