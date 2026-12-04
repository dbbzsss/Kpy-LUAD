CODE_DIR <- "external_data/KPY_FIG4_D2_R1_LASSO_ML_SURVIVAL_20261103T092240Z/08_CODE"
source(file.path(CODE_DIR, "analysis_common.R"))
data <- load_frozen()
sig <- input_signature()
checkpoint_dir <- file.path(OUT, "08_CODE/checkpoints/lasso_selection")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
selection_objects <- vector("list", 3L)
curve_rows <- list()
lambda_rows <- list()
coef_rows <- list()
standard_rows <- list()
status_rows <- list()

for (fold in 1:3) {
  checkpoint <- file.path(checkpoint_dir, paste0("outer_fold_", fold, ".rds"))
  cached <- if (file.exists(checkpoint)) tryCatch(readRDS(checkpoint), error = function(e) NULL) else NULL
  if (!is.null(cached) && identical(cached$input_signature, sig) && identical(cached$status, "COMPLETE")) {
    selection <- cached
    log_msg("LASSO_SELECTION_REUSE", "fold", fold)
  } else {
    train_idx <- which(data$folds$fold != fold)
    validation_idx <- which(data$folds$fold == fold)
    x_train_raw <- as.matrix(data$tcga[train_idx, data$genes, drop = FALSE])
    x_validation_raw <- as.matrix(data$tcga[validation_idx, data$genes, drop = FALSE])
    zz <- zscore_outer_train(x_train_raw, x_validation_raw, data$feature_names)
    start <- Sys.time()
    log_msg("LASSO_CV_START", "fold", fold, "n_train", length(train_idx), "events", sum(data$tcga$OS_event[train_idx] == 1L), "n_validation", length(validation_idx))
    selection <- tryCatch({
      set.seed(BASE_SEED)
      cvfit <- glmnet::cv.glmnet(
        x = zz$train,
        y = survival::Surv(data$tcga$OS_time[train_idx], data$tcga$OS_event[train_idx]),
        family = "cox",
        alpha = 1,
        standardize = FALSE,
        nfolds = 3L,
        type.measure = "deviance"
      )
      list(status = "COMPLETE", input_signature = sig, fold = fold, fit = cvfit,
           train_idx = train_idx, validation_idx = validation_idx,
           x_train = zz$train, x_validation = zz$validation,
           center = zz$center, scale = zz$scale, zero_sd = zz$zero_sd,
           genes = data$genes, feature_names = data$feature_names,
           os_time_train = data$tcga$OS_time[train_idx], os_event_train = data$tcga$OS_event[train_idx],
           seed = BASE_SEED, inner_nfolds = 3L, outer_fold = fold,
           elapsed_seconds = as.numeric(difftime(Sys.time(), start, units = "secs")))
    }, error = function(e) list(status = "FAILED", input_signature = sig, fold = fold,
                                error = conditionMessage(e), elapsed_seconds = as.numeric(difftime(Sys.time(), start, units = "secs"))))
    tmp <- paste0(checkpoint, ".tmp")
    saveRDS(selection, tmp)
    if (file.exists(checkpoint)) unlink(checkpoint)
    if (!file.rename(tmp, checkpoint)) stop("Could not atomically save LASSO selection checkpoint for fold ", fold)
    log_msg("LASSO_CV_END", "fold", fold, selection$status, "seconds", round(selection$elapsed_seconds, 2), if (!is.null(selection$error)) selection$error else "")
  }
  selection_objects[[fold]] <- selection
  if (!identical(selection$status, "COMPLETE")) {
    status_rows[[fold]] <- data.frame(fold = fold, status = selection$status, error = selection$error, elapsed_seconds = selection$elapsed_seconds, seed = BASE_SEED, inner_nfolds = 3L, stringsAsFactors = FALSE)
    next
  }
  cvfit <- selection$fit
  idx_min <- which.min(abs(cvfit$lambda - cvfit$lambda.min))
  idx_1se <- which.min(abs(cvfit$lambda - cvfit$lambda.1se))
  lambda_rows[[fold]] <- rbind(
    data.frame(fold = fold, lambda_label = "lambda.min", lambda = cvfit$lambda.min, cv_deviance = cvfit$cvm[idx_min], cv_se = cvfit$cvsd[idx_min], n_nonzero = cvfit$nzero[idx_min], status = "COMPLETE"),
    data.frame(fold = fold, lambda_label = "lambda.1se", lambda = cvfit$lambda.1se, cv_deviance = cvfit$cvm[idx_1se], cv_se = cvfit$cvsd[idx_1se], n_nonzero = cvfit$nzero[idx_1se], status = "COMPLETE")
  )
  curve_rows[[fold]] <- data.frame(fold = fold, lambda = cvfit$lambda, cv_deviance = cvfit$cvm, cv_se = cvfit$cvsd, n_nonzero = cvfit$nzero, stringsAsFactors = FALSE)
  standard_rows[[fold]] <- data.frame(fold = fold, gene_symbol = data$genes, feature_id = data$feature_names, center = selection$center, scale = selection$scale, zero_sd_in_training = selection$zero_sd, stringsAsFactors = FALSE)
  fold_coef <- list()
  for (label in c("lambda.min", "lambda.1se")) {
    choice <- get_lambda_features(selection, label)
    beta <- choice$beta
    fold_coef[[label]] <- data.frame(
      fold = fold, lambda_label = label, lambda = choice$lambda,
      feature_id = names(beta), gene_symbol = data$genes[match(names(beta), data$feature_names)],
      coefficient = as.numeric(beta), selected_nonzero = as.numeric(beta) != 0,
      stringsAsFactors = FALSE
    )
  }
  coef_rows[[fold]] <- do.call(rbind, fold_coef)
  status_rows[[fold]] <- data.frame(fold = fold, status = "COMPLETE", error = "", elapsed_seconds = selection$elapsed_seconds, seed = BASE_SEED, inner_nfolds = 3L, outer_n_train = length(selection$train_idx), outer_n_validation = length(selection$validation_idx), train_events = sum(selection$os_event_train == 1L), lambda_path_length = length(cvfit$lambda), stringsAsFactors = FALSE)
}

write_tab(do.call(rbind, Filter(Negate(is.null), lambda_rows)), file.path(OUT, "02_LASSO_SELECTION/LASSO_FOLD_CV_LAMBDA.tsv"))
write_tab(do.call(rbind, Filter(Negate(is.null), curve_rows)), file.path(OUT, "02_LASSO_SELECTION/LASSO_FOLD_CV_CURVE.tsv"))
write_tab(do.call(rbind, Filter(Negate(is.null), coef_rows)), file.path(OUT, "02_LASSO_SELECTION/LASSO_FOLD_COEFFICIENTS.tsv"))
write_tab(do.call(rbind, Filter(Negate(is.null), standard_rows)), file.path(OUT, "02_LASSO_SELECTION/LASSO_FOLD_STANDARDIZATION.tsv"))
status_table <- do.call(rbind, Filter(Negate(is.null), status_rows))
write_tab(status_table, file.path(OUT, "02_LASSO_SELECTION/LASSO_FIT_STATUS.tsv"))

coef_table <- if (length(coef_rows)) do.call(rbind, Filter(Negate(is.null), coef_rows)) else data.frame()
selected <- coef_table[coef_table$selected_nonzero, , drop = FALSE]
if (!nrow(selected)) selected <- data.frame(fold = integer(), lambda_label = character(), lambda = numeric(), feature_id = character(), gene_symbol = character(), coefficient = numeric(), selected_nonzero = logical())
write_tab(selected, file.path(OUT, "02_LASSO_SELECTION/LASSO_FOLD_SELECTED_GENES.tsv"))

if (nrow(selected)) {
  stability <- do.call(rbind, lapply(c("lambda.min", "lambda.1se"), function(label) {
    s <- selected[selected$lambda_label == label, , drop = FALSE]
    do.call(rbind, lapply(data$genes, function(g) {
      z <- s[s$gene_symbol == g, , drop = FALSE]
      data.frame(lambda_label = label, gene_symbol = g, n_folds_selected = length(unique(z$fold)), selected_folds = if (nrow(z)) paste(sort(unique(z$fold)), collapse = ",") else "", mean_selected_coefficient = if (nrow(z)) mean(z$coefficient) else 0, stringsAsFactors = FALSE)
    }))
  }))
} else {
  stability <- expand.grid(lambda_label = c("lambda.min", "lambda.1se"), gene_symbol = data$genes, stringsAsFactors = FALSE)
  stability$n_folds_selected <- 0L; stability$selected_folds <- ""; stability$mean_selected_coefficient <- 0
}
write_tab(stability, file.path(OUT, "02_LASSO_SELECTION/LASSO_SELECTION_STABILITY.tsv"))

summary_rows <- lapply(c("lambda.min", "lambda.1se"), function(label) {
  s <- selected[selected$lambda_label == label, , drop = FALSE]
  sets <- lapply(1:3, function(f) unique(as.character(s$gene_symbol[s$fold == f])))
  pairs <- combn(1:3, 2L, simplify = FALSE)
  jac <- vapply(pairs, function(p) {
    u <- union(sets[[p[1L]]], sets[[p[2L]]])
    if (!length(u)) NA_real_ else length(intersect(sets[[p[1L]]], sets[[p[2L]]])) / length(u)
  }, numeric(1))
  data.frame(lambda_label = label, mean_genes = mean(vapply(sets, length, integer(1))), median_genes = stats::median(vapply(sets, length, integer(1))), min_genes = min(vapply(sets, length, integer(1))), max_genes = max(vapply(sets, length, integer(1))), unique_genes_across_folds = length(unique(unlist(sets))), mean_pairwise_jaccard = if (all(is.na(jac))) NA_real_ else mean(jac, na.rm = TRUE), pairwise_jaccard_values = paste(ifelse(is.finite(jac), sprintf("%.4f", jac), "NA"), collapse = ";"), stringsAsFactors = FALSE)
})
write_tab(do.call(rbind, summary_rows), file.path(OUT, "02_LASSO_SELECTION/LASSO_SELECTION_STABILITY_SUMMARY.tsv"))

if (sum(status_table$status == "COMPLETE") != 3L) stop("LASSO internal CV did not complete in all three frozen outer folds")
saveRDS(selection_objects, file.path(OUT, "08_CODE/checkpoints/lasso_selection_all_folds.rds"))
log_msg("LASSO_SELECTION_ALL_FOLDS_COMPLETE", "folds", 3L)
