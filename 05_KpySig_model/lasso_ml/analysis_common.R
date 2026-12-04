options(stringsAsFactors = FALSE)
suppressWarnings(try(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.936"), silent = TRUE))

OUT <- "external_data/KPY_FIG4_D2_R1_LASSO_ML_SURVIVAL_20261103T092240Z"
D2 <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
TASK_LIB <- "external_data/KPY_FIG4_D2_R1_20261103T092240Z"
D2_LIB <- "external_data/KPY_FIG4_D2_20261103T031620Z"
ANALYSIS_VERSION <- "KPY_FIG4_D2_R1_v1"
BASE_SEED <- 20261103L
HORIZONS <- c(y1 = 365.25, y3 = 1095.75, y5 = 1826.25)
dir.create(TASK_LIB, recursive = TRUE, showWarnings = FALSE)
.libPaths(unique(c(TASK_LIB, D2_LIB, .libPaths())))

needed <- c("data.table", "survival", "glmnet", "randomForestSRC", "gbm")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required R package(s) unavailable: ", paste(missing, collapse = ", "))
Surv <- survival::Surv

read_tab <- function(path) data.table::fread(path, data.table = FALSE, check.names = FALSE, nThread = 2L)
write_tab <- function(x, path, gz = grepl("\\.gz$", path, ignore.case = TRUE)) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (gz) {
    con <- gzfile(path, open = "wt")
    on.exit(close(con), add = TRUE)
    write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  } else {
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  }
}
log_msg <- function(..., file = file.path(OUT, "09_REVIEW/COMPUTATION_LOG.txt")) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), "\t", paste(..., collapse = " "))
  cat(msg, "\n", file = file, append = TRUE)
  cat(msg, "\n")
}

INPUTS <- c(
  mapping = file.path(D2, "02_FROZEN_DATA/KPY314_TO_COMMON222_MAPPING.tsv"),
  matrix = file.path(D2, "02_FROZEN_DATA/TEN_COHORT_MODEL_READY_MATRIX.tsv.gz"),
  roster = file.path(D2, "02_FROZEN_DATA/TCGA_MODEL_READY_PATIENTS.tsv"),
  folds = file.path(D2, "03_CV/TCGA_THREE_FOLD_ASSIGNMENTS.tsv"),
  old_predictions = file.path(D2, "03_CV/TCGA_CV_FOLD_PREDICTIONS.tsv.gz"),
  old_fold_results = file.path(D2, "03_CV/TCGA_CV_FOLD_RESULTS.tsv"),
  old_selected = file.path(D2, "03_CV/SELECTED_CONFIGURATION_BY_ALGORITHM.tsv"),
  old_comparison = file.path(D2, "03_CV/TCGA_CV_MODEL_COMPARISON.tsv"),
  input_sha = file.path(D2, "02_FROZEN_DATA/INPUT_SHA256.tsv"),
  d2_code = file.path(D2, "08_CODE/run_six_survival_algorithms.R"),
  d2_metric_code = file.path(D2, "08_CODE/evaluate_cindex.R"),
  d2_manifest = file.path(D2, "OUTPUT_MANIFEST.csv")
)

load_frozen <- function() {
  if (any(!file.exists(INPUTS))) stop("Missing D2 frozen input(s): ", paste(names(INPUTS)[!file.exists(INPUTS)], collapse = ", "))
  mapping <- read_tab(INPUTS[["mapping"]])
  genes <- as.character(mapping$gene_symbol[as.logical(mapping$model_input_222)])
  if (length(genes) != 222L || anyNA(genes) || anyDuplicated(genes)) stop("Frozen 222-gene mapping invariant failed")
  all_data <- read_tab(INPUTS[["matrix"]])
  required <- c("cohort", "patient_id", "sample_id", "OS_time", "OS_event", "time_unit_used", genes)
  if (!all(required %in% names(all_data))) stop("Frozen matrix schema/gene order mismatch")
  tcga <- all_data[all_data$cohort == "TCGA_LUAD", , drop = FALSE]
  if (nrow(tcga) != 504L || sum(tcga$OS_event == 1L) != 182L || sum(tcga$OS_event == 0L) != 322L) stop("Frozen TCGA 504/182/322 invariant failed")
  if (anyDuplicated(tcga$patient_id) || any(!is.finite(tcga$OS_time) | tcga$OS_time <= 0)) stop("TCGA patient/time invariant failed")
  roster <- read_tab(INPUTS[["roster"]])
  folds <- read_tab(INPUTS[["folds"]])
  if (nrow(roster) != 504L || !setequal(roster$patient_id, tcga$patient_id)) stop("Patient roster differs from frozen matrix")
  if (nrow(folds) != 504L || anyDuplicated(folds$patient_id) || !setequal(folds$patient_id, tcga$patient_id)) stop("Fold assignments differ from frozen matrix")
  folds <- folds[match(tcga$patient_id, folds$patient_id), , drop = FALSE]
  if (any(folds$OS_event != tcga$OS_event) || !all(folds$fold %in% 1:3)) stop("Fold event/ID map invalid")
  feature_names <- sprintf("X%03d", seq_along(genes))
  list(mapping = mapping, genes = genes, all_data = all_data, tcga = tcga, roster = roster, folds = folds, feature_names = feature_names)
}

zscore_outer_train <- function(x_train_raw, x_validation_raw, feature_names) {
  mu <- colMeans(x_train_raw)
  s <- apply(x_train_raw, 2L, stats::sd)
  zero <- !is.finite(s) | s == 0
  s[zero] <- 1
  xt <- sweep(sweep(x_train_raw, 2L, mu, "-"), 2L, s, "/")
  xv <- sweep(sweep(x_validation_raw, 2L, mu, "-"), 2L, s, "/")
  colnames(xt) <- feature_names
  colnames(xv) <- feature_names
  list(train = xt, validation = xv, center = mu, scale = s, zero_sd = zero)
}

model_frame <- function(x, time = NULL, event = NULL, outcome = FALSE) {
  x <- as.matrix(x)
  d <- as.data.frame(x, check.names = FALSE)
  if (outcome) {
    d <- cbind(OS_time = as.numeric(time), OS_event = as.integer(event), d)
  }
  d
}

risk_cindex <- function(time, event, score) {
  ok <- is.finite(time) & time > 0 & !is.na(event) & event %in% c(0, 1) & is.finite(score)
  if (sum(ok) < 2L || sum(event[ok] == 1L) < 1L || length(unique(score[ok])) < 2L) {
    if (sum(ok) >= 2L && sum(event[ok] == 1L) >= 1L && length(unique(score[ok])) == 1L) {
      return(as.numeric(survival::concordance(survival::Surv(time[ok], event[ok]) ~ score[ok], reverse = TRUE)$concordance))
    }
    return(NA_real_)
  }
  d <- data.frame(time = time[ok], event = event[ok], score = score[ok])
  as.numeric(survival::concordance(survival::Surv(time, event) ~ score, data = d, reverse = TRUE)$concordance)
}

extract_vector <- function(x, n, field = "predicted") {
  v <- if (is.list(x) && !is.data.frame(x) && field %in% names(x)) x[[field]] else x
  if (is.matrix(v) || is.data.frame(v)) {
    if (nrow(v) == n) v <- if (ncol(v) == 1L) v[, 1L] else rowMeans(v, na.rm = TRUE)
    else if (ncol(v) == n) v <- if (nrow(v) == 1L) v[1L, ] else colMeans(v, na.rm = TRUE)
  }
  v <- as.numeric(v)
  if (length(v) != n || any(!is.finite(v))) stop("Prediction output must be a finite vector of length ", n)
  v
}

# Cumulative/dynamic IPCW AUC. The censoring KM is estimated only from the outer-training fold.
# Right-continuous KM values are used at tied censoring times for both event and horizon weights.
ipcw_auc <- function(train_time, train_event, eval_time, eval_event, eval_score, horizon) {
  ok_train <- is.finite(train_time) & train_time > 0 & train_event %in% c(0, 1)
  ok_eval <- is.finite(eval_time) & eval_time > 0 & eval_event %in% c(0, 1) & is.finite(eval_score)
  train_time <- train_time[ok_train]
  train_event <- train_event[ok_train]
  eval_time <- eval_time[ok_eval]
  eval_event <- eval_event[ok_eval]
  eval_score <- eval_score[ok_eval]
  cases <- which(eval_event == 1L & eval_time <= horizon)
  controls <- which(eval_time > horizon)
  censored_before <- sum(eval_event == 0L & eval_time <= horizon)
  base <- list(auc = NA_real_, n_eval = length(eval_time), n_cases = length(cases), n_controls = length(controls), n_censored_before_horizon = censored_before, g_horizon = NA_real_, min_g_case = NA_real_, max_case_weight = NA_real_, status = "NOT_EVALUABLE")
  if (!length(eval_time)) {
    base$status <- "NO_FINITE_EVALUATION_SCORES"
    return(as.data.frame(base, stringsAsFactors = FALSE))
  }
  if (!length(train_time) || !length(cases) || !length(controls)) {
    base$status <- if (!length(cases)) "NO_CASES_BY_HORIZON" else if (!length(controls)) "NO_CONTROLS_AFTER_HORIZON" else "NO_TRAINING_CENSORING_DATA"
    return(as.data.frame(base, stringsAsFactors = FALSE))
  }
  km <- tryCatch(survival::survfit(survival::Surv(train_time, 1L - train_event) ~ 1), error = function(e) e)
  if (inherits(km, "error")) {
    base$status <- paste0("CENSORING_KM_ERROR: ", conditionMessage(km))
    return(as.data.frame(base, stringsAsFactors = FALSE))
  }
  g_at <- function(t) {
    ix <- which(km$time <= t)
    if (!length(ix)) 1 else as.numeric(km$surv[max(ix)])
  }
  g0 <- g_at(horizon)
  gc <- vapply(eval_time[cases], g_at, numeric(1))
  base$g_horizon <- g0
  base$min_g_case <- min(gc)
  if (!is.finite(g0) || g0 <= 0 || any(!is.finite(gc) | gc <= 0)) {
    base$status <- "ZERO_CENSORING_SURVIVAL_PROBABILITY"
    return(as.data.frame(base, stringsAsFactors = FALSE))
  }
  wc <- 1 / gc
  wctrl <- rep(1 / g0, length(controls))
  cmp <- outer(eval_score[cases], eval_score[controls], function(a, b) as.numeric(a > b) + 0.5 * as.numeric(a == b))
  wmat <- outer(wc, wctrl)
  denom <- sum(wc) * sum(wctrl)
  if (!is.finite(denom) || denom <= 0) {
    base$status <- "INVALID_IPCW_DENOMINATOR"
    return(as.data.frame(base, stringsAsFactors = FALSE))
  }
  base$auc <- sum(cmp * wmat) / denom
  base$max_case_weight <- max(wc)
  base$status <- "COMPLETE"
  as.data.frame(base, stringsAsFactors = FALSE)
}

score_metrics <- function(train_time, train_event, eval_time, eval_event, score) {
  cval <- risk_cindex(eval_time, eval_event, score)
  out <- data.frame(cindex = cval, stringsAsFactors = FALSE)
  for (nm in names(HORIZONS)) {
    a <- ipcw_auc(train_time, train_event, eval_time, eval_event, score, HORIZONS[[nm]])
    out[[paste0("auc_", nm)]] <- a$auc
    out[[paste0("auc_", nm, "_status")]] <- a$status
    out[[paste0("auc_", nm, "_cases")]] <- a$n_cases
    out[[paste0("auc_", nm, "_controls")]] <- a$n_controls
    out[[paste0("auc_", nm, "_censored_before")]] <- a$n_censored_before_horizon
    out[[paste0("auc_", nm, "_G_horizon")]] <- a$g_horizon
  }
  out
}

input_signature <- function() {
  core <- INPUTS[c("mapping", "matrix", "roster", "folds", "old_predictions", "old_fold_results", "old_selected")]
  paste(ANALYSIS_VERSION, paste(names(core), as.character(tools::md5sum(core)), collapse = "|"), sep = "::")
}

load_d2_baseline <- function(algorithms = c("RSF", "GBM", "CoxBoost")) {
  sel <- read_tab(INPUTS[["old_selected"]])
  pred <- read_tab(INPUTS[["old_predictions"]])
  fr <- read_tab(INPUTS[["old_fold_results"]])
  sel <- sel[sel$algorithm %in% algorithms, , drop = FALSE]
  if (nrow(sel) != length(algorithms)) stop("D2 selected algorithm roster incomplete")
  out <- list()
  for (alg in algorithms) {
    cfg <- sel$selected_config[sel$algorithm == alg]
    z <- pred[pred$algorithm == alg & pred$config_id == cfg, , drop = FALSE]
    if (nrow(z) != 504L || anyDuplicated(z$patient_id) || !all(is.finite(z$risk_score))) stop("D2 selected OOF scores incomplete for ", alg)
    f <- fr[fr$algorithm == alg & fr$config_id == cfg, , drop = FALSE]
    if (nrow(f) != 3L || any(f$status != "COMPLETE")) stop("D2 selected fold results incomplete for ", alg)
    out[[alg]] <- list(config_id = cfg, pred = z, fold_results = f)
  }
  out
}

get_lambda_features <- function(selection, label) {
  if (!label %in% c("lambda.min", "lambda.1se")) stop("Unknown lambda label")
  coef_obj <- stats::coef(selection$fit, s = label)
  b <- as.matrix(coef_obj)[, 1L]
  b <- b[names(b) != "(Intercept)"]
  b[!is.finite(b)] <- 0
  nz <- names(b)[b != 0]
  list(beta = b, selected_features = nz, lambda = if (label == "lambda.min") selection$fit$lambda.min else selection$fit$lambda.1se)
}

compute_fold_metrics <- function(data, train_idx, eval_idx, score, split_label, model_id, fold, n_selected = NA_integer_, status = "COMPLETE") {
  tcga <- data$tcga
  train_m <- score_metrics(tcga$OS_time[train_idx], tcga$OS_event[train_idx], tcga$OS_time[train_idx], tcga$OS_event[train_idx], score$train)
  eval_m <- score_metrics(tcga$OS_time[train_idx], tcga$OS_event[train_idx], tcga$OS_time[eval_idx], tcga$OS_event[eval_idx], score$validation)
  common <- data.frame(model_id = model_id, fold = fold, split = split_label, status = status, n_selected_genes = n_selected, n_train = length(train_idx), n_validation = length(eval_idx), train_events = sum(tcga$OS_event[train_idx] == 1L), validation_events = sum(tcga$OS_event[eval_idx] == 1L), stringsAsFactors = FALSE)
  tr <- cbind(common, as.data.frame(lapply(train_m, function(x) if (length(x) == 1L) x else NA), check.names = FALSE))
  va <- cbind(common, as.data.frame(lapply(eval_m, function(x) if (length(x) == 1L) x else NA), check.names = FALSE))
  list(train = tr, validation = va)
}

script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)][1L])
  dirname(normalizePath(f, winslash = "/", mustWork = TRUE))
}
