run_lasso_family <- function(family) {
  if (!family %in% c("LASSO_Cox", "LASSO_RSF", "LASSO_GBM")) stop("Unsupported family: ", family)
  data <- load_frozen()
  sig <- input_signature()
  selections <- readRDS(file.path(OUT, "08_CODE/checkpoints/lasso_selection_all_folds.rds"))
  lambda_labels <- c("lambda.min", "lambda.1se")
  fam_dir <- switch(family, LASSO_Cox = "03_LASSO_COX", LASSO_RSF = "04_LASSO_RSF", LASSO_GBM = "05_LASSO_GBM")
  model_cache <- file.path(OUT, "08_CODE/checkpoints/models", family)
  dir.create(model_cache, recursive = TRUE, showWarnings = FALSE)
  all_val <- list(); all_train <- list(); all_perf <- list(); all_config <- list()

  for (fold in 1:3) {
    selection <- selections[[fold]]
    if (!identical(selection$status, "COMPLETE") || !identical(selection$input_signature, sig)) stop("Missing/invalid frozen LASSO selection for fold ", fold)
    for (li in seq_along(lambda_labels)) {
      label <- lambda_labels[[li]]
      lambda_name <- if (label == "lambda.min") "min" else "1se"
      model_id <- paste0(family, "_lambda.", lambda_name)
      checkpoint <- file.path(model_cache, paste0("fold_", fold, "_lambda_", lambda_name, ".rds"))
      cached <- if (file.exists(checkpoint)) tryCatch(readRDS(checkpoint), error = function(e) NULL) else NULL
      if (!is.null(cached) && identical(cached$input_signature, sig) && identical(cached$status, "COMPLETE")) {
        fit_result <- cached
        log_msg("MODEL_FIT_REUSE", family, label, "fold", fold)
      } else {
        choice <- get_lambda_features(selection, label)
        selected_features <- choice$selected_features
        selected_genes <- data$genes[match(selected_features, data$feature_names)]
        train_idx <- selection$train_idx
        validation_idx <- selection$validation_idx
        xtr_all <- selection$x_train
        xva_all <- selection$x_validation
        ytr_time <- selection$os_time_train
        ytr_event <- selection$os_event_train
        fit_seed <- if (family == "LASSO_RSF") BASE_SEED + 10000L + li * 100L + fold else if (family == "LASSO_GBM") BASE_SEED + 20000L + li * 100L + fold else BASE_SEED
        start <- Sys.time()
        log_msg("MODEL_FIT_START", family, label, "fold", fold, "n_genes", length(selected_features), "seed", fit_seed)
        fit_result <- tryCatch({
          raw_train <- rep(NA_real_, nrow(xtr_all))
          raw_validation <- rep(NA_real_, nrow(xva_all))
          fitted <- NULL
          orientation <- 1L
          if (family == "LASSO_Cox") {
            if (length(selected_features)) {
              raw_train <- extract_vector(stats::predict(selection$fit, newx = xtr_all, s = label, type = "link"), nrow(xtr_all))
              raw_validation <- extract_vector(stats::predict(selection$fit, newx = xva_all, s = label, type = "link"), nrow(xva_all))
            } else {
              raw_train <- rep(0, nrow(xtr_all))
              raw_validation <- rep(0, nrow(xva_all))
            }
            orientation <- 1L
          } else if (!length(selected_features)) {
            raw_train <- rep(NA_real_, nrow(xtr_all))
            raw_validation <- rep(NA_real_, nrow(xva_all))
          } else if (family == "LASSO_RSF") {
            xtr <- xtr_all[, selected_features, drop = FALSE]
            xva <- xva_all[, selected_features, drop = FALSE]
            dtr <- model_frame(xtr, ytr_time, ytr_event, outcome = TRUE)
            dv <- model_frame(xva)
            set.seed(fit_seed)
            fitted <- randomForestSRC::rfsrc(
              Surv(OS_time, OS_event) ~ ., data = dtr,
              ntree = 300L, nodesize = 15L, splitrule = "logrank",
              importance = FALSE, proximity = FALSE, forest = TRUE,
              seed = fit_seed, nthread = 1L
            )
            raw_train <- extract_vector(stats::predict(fitted, newdata = model_frame(xtr))$predicted, nrow(xtr))
            raw_validation <- extract_vector(stats::predict(fitted, newdata = dv)$predicted, nrow(xva))
            c_raw <- risk_cindex(ytr_time, ytr_event, raw_train)
            c_reverse <- risk_cindex(ytr_time, ytr_event, -raw_train)
            orientation <- if (is.finite(c_reverse) && is.finite(c_raw) && c_reverse > c_raw) -1L else 1L
          } else if (family == "LASSO_GBM") {
            xtr <- xtr_all[, selected_features, drop = FALSE]
            xva <- xva_all[, selected_features, drop = FALSE]
            dtr <- model_frame(xtr, ytr_time, ytr_event, outcome = TRUE)
            set.seed(fit_seed)
            fitted <- gbm::gbm(
              Surv(OS_time, OS_event) ~ ., data = dtr,
              distribution = "coxph", n.trees = 1000L, interaction.depth = 3L,
              shrinkage = 0.001, n.minobsinnode = 10L,
              bag.fraction = 0.5, train.fraction = 1, cv.folds = 0L,
              n.cores = 1L, verbose = FALSE
            )
            raw_train <- extract_vector(gbm::predict.gbm(fitted, newdata = model_frame(xtr), n.trees = 1000L, type = "link"), nrow(xtr))
            raw_validation <- extract_vector(gbm::predict.gbm(fitted, newdata = model_frame(xva), n.trees = 1000L, type = "link"), nrow(xva))
            c_raw <- risk_cindex(ytr_time, ytr_event, raw_train)
            c_reverse <- risk_cindex(ytr_time, ytr_event, -raw_train)
            orientation <- if (is.finite(c_reverse) && is.finite(c_raw) && c_reverse > c_raw) -1L else 1L
          }
          if (family != "LASSO_Cox" && !length(selected_features)) {
            st <- "NO_SELECTED_GENES_NOT_FIT"
          } else {
            st <- "COMPLETE"
          }
          list(status = st, input_signature = sig, family = family, model_id = model_id,
               lambda_label = label, lambda = choice$lambda, fold = fold,
               selected_features = selected_features, selected_genes = selected_genes,
               coefficient_table = data.frame(feature_id = selected_features, gene_symbol = selected_genes,
                                              coefficient = as.numeric(choice$beta[selected_features]), stringsAsFactors = FALSE),
               model = fitted, raw_train = raw_train, raw_validation = raw_validation,
               orientation_sign = orientation, fit_seed = fit_seed,
               n_selected = length(selected_features), elapsed_seconds = as.numeric(difftime(Sys.time(), start, units = "secs")),
               config = if (family == "LASSO_RSF") "ntree=300;nodesize=15;splitrule=logrank;importance=FALSE;proximity=FALSE" else if (family == "LASSO_GBM") "distribution=coxph;n.trees=1000;interaction.depth=3;shrinkage=0.001;n.minobsinnode=10;bag.fraction=0.5;train.fraction=1;cv.folds=0" else "glmnet family=cox;alpha=1;standardize=FALSE;inner_cv=3")
        }, error = function(e) list(status = "FAILED", input_signature = sig, family = family, model_id = model_id, lambda_label = label, fold = fold, error = conditionMessage(e), elapsed_seconds = as.numeric(difftime(Sys.time(), start, units = "secs")), n_selected = length(selected_features), selected_genes = selected_genes, selected_features = selected_features, fit_seed = fit_seed))
        tmp <- paste0(checkpoint, ".tmp")
        saveRDS(fit_result, tmp)
        if (file.exists(checkpoint)) unlink(checkpoint)
        if (!file.rename(tmp, checkpoint)) stop("Could not atomically save model checkpoint: ", checkpoint)
        log_msg("MODEL_FIT_END", family, label, "fold", fold, fit_result$status, "seconds", round(fit_result$elapsed_seconds, 2), if (!is.null(fit_result$error)) fit_result$error else "")
      }
      if (identical(fit_result$status, "FAILED")) stop(family, " fit failed for ", label, " fold ", fold, ": ", fit_result$error)

      selection_choice <- get_lambda_features(selection, label)
      nsel <- length(selection_choice$selected_features)
      train_idx <- selection$train_idx
      validation_idx <- selection$validation_idx
      train_score <- fit_result$orientation_sign * fit_result$raw_train
      validation_score <- fit_result$orientation_sign * fit_result$raw_validation
      train_status <- if (identical(fit_result$status, "NO_SELECTED_GENES_NOT_FIT")) fit_result$status else fit_result$status
      perf_train <- score_metrics(selection$os_time_train, selection$os_event_train, selection$os_time_train, selection$os_event_train, train_score)
      tcga <- data$tcga
      perf_valid <- score_metrics(selection$os_time_train, selection$os_event_train, tcga$OS_time[validation_idx], tcga$OS_event[validation_idx], validation_score)
      common_perf <- data.frame(model_id = model_id, family = family, lambda_label = label, lambda = selection_choice$lambda, fold = fold, n_selected_genes = nsel, n_train = length(train_idx), n_validation = length(validation_idx), train_events = sum(selection$os_event_train == 1L), validation_events = sum(tcga$OS_event[validation_idx] == 1L), status = fit_result$status, stringsAsFactors = FALSE)
      perf_rows <- rbind(
        cbind(common_perf, split = "TRAIN_APPARENT", as.data.frame(perf_train, check.names = FALSE)),
        cbind(common_perf, split = "OUTER_HELDOUT_VALIDATION", as.data.frame(perf_valid, check.names = FALSE))
      )
      all_perf[[paste(fold, li, sep = "_")]] <- perf_rows
      all_train[[paste(fold, li, sep = "_")]] <- data.frame(
        model_id = model_id, family = family, lambda_label = label, fold = fold,
        cohort = "TCGA_LUAD", patient_id = tcga$patient_id[train_idx], sample_id = tcga$sample_id[train_idx],
        OS_time = tcga$OS_time[train_idx], OS_event = tcga$OS_event[train_idx],
        raw_score = fit_result$raw_train, risk_score = train_score, n_selected_genes = nsel,
        status = train_status, stringsAsFactors = FALSE
      )
      all_val[[paste(fold, li, sep = "_")]] <- data.frame(
        model_id = model_id, family = family, lambda_label = label, fold = fold,
        cohort = "TCGA_LUAD", patient_id = tcga$patient_id[validation_idx], sample_id = tcga$sample_id[validation_idx],
        OS_time = tcga$OS_time[validation_idx], OS_event = tcga$OS_event[validation_idx],
        raw_score = fit_result$raw_validation, risk_score = validation_score, n_selected_genes = nsel,
        status = fit_result$status, stringsAsFactors = FALSE
      )
      all_config[[paste(fold, li, sep = "_")]] <- data.frame(
        model_id = model_id, family = family, lambda_label = label, lambda = selection_choice$lambda,
        fold = fold, status = fit_result$status, n_selected_genes = nsel,
        selected_genes = paste(fit_result$selected_genes, collapse = ";"),
        orientation_sign = fit_result$orientation_sign, fit_seed = fit_result$fit_seed,
        fit_seconds = fit_result$elapsed_seconds, configuration = fit_result$config %||% NA_character_,
        error = fit_result$error %||% "", stringsAsFactors = FALSE
      )
    }
  }
  write_tab(do.call(rbind, all_val), file.path(OUT, fam_dir, "FOLD_PREDICTIONS.tsv.gz"))
  write_tab(do.call(rbind, all_train), file.path(OUT, fam_dir, "FOLD_TRAIN_PREDICTIONS.tsv.gz"))
  write_tab(do.call(rbind, all_perf), file.path(OUT, fam_dir, "FOLD_PERFORMANCE.tsv"))
  write_tab(do.call(rbind, all_config), file.path(OUT, fam_dir, "FIT_CONFIGURATIONS.tsv"))
  failed <- Filter(function(x) x$status == "FAILED", lapply(list.files(model_cache, pattern = "\\.rds$", full.names = TRUE), readRDS))
  if (length(failed)) stop(family, " has failed fold fits; see checkpoints and COMPUTATION_LOG.txt")
  log_msg("MODEL_FAMILY_COMPLETE", family)
}

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
