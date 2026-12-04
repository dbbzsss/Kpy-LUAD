# Agent C template: compare only Agent B's frozen Top 5 drug predictions.
# This script is inert unless --execute and the frozen Top 5 SHA-256 are supplied.

args <- commandArgs(trailingOnly = TRUE)
has_flag <- function(name) any(args == paste0("--", name))
get_option <- function(name, default = NULL) {
  prefix <- paste0("--", name, "=")
  hit <- args[startsWith(args, prefix)]
  if (length(hit) > 1L) stop("Option supplied more than once: --", name, call. = FALSE)
  if (length(hit) == 0L) return(default)
  substring(hit[[1L]], nchar(prefix) + 1L)
}

if (!has_flag("execute")) {
  message("PREPARATION ONLY: no High/Low comparison was run. After Agent B freezes Top 5, pass --execute and --top5-sha256=<B-reported SHA-256>.")
  quit(save = "no", status = 0L)
}

to_r_io_path <- function(path) {
  path <- chartr("\\", "/", path)
  canonical_prefix <- "external_data/多模态数据探索"
  if (startsWith(path, canonical_prefix)) paste0("external_data/input_path_required", substring(path, nchar(canonical_prefix) + 1L)) else path
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve the script path; run through the fixed R launcher using the configured Rscript launcher or a valid project path.", call. = FALSE)
script_path <- to_r_io_path(sub("^--file=", "", script_arg[[1L]]))
if (!file.exists(script_path)) stop("Agent C script is not readable through the A: task alias: ", script_path, call. = FALSE)
project_root <- dirname(dirname(script_path))
if (!startsWith(tolower(project_root), tolower("external_data/KPY_FIG6_D2_MULTIAGENT_GDSC2_DRUG_SENSITIVITY_20261105T040827Z"))) {
  stop("R filesystem I/O must remain under the A: alias of the frozen D2 task root.", call. = FALSE)
}

top5_path <- to_r_io_path(get_option("top5", file.path(project_root, "03_AGENT_B_DRUG_PREDICTION", "KpySig_GDSC2_TOP5_NEGATIVE_DRUGS.tsv")))
risk_path <- to_r_io_path(get_option("risk-groups", file.path(project_root, "01_FROZEN_INPUTS", "TCGA_KpySig_SCORE_504.tsv")))
mapping_path <- to_r_io_path(get_option("sample-mapping", file.path(project_root, "01_FROZEN_INPUTS", "EXPRESSION_SAMPLE_MAPPING.tsv")))
prediction_path <- to_r_io_path(get_option("predictions", file.path(project_root, "03_AGENT_B_DRUG_PREDICTION", "TCGA504_GDSC2_PREDICTED_DRUG_RESPONSE.tsv.gz")))
output_path <- to_r_io_path(get_option("output", file.path(project_root, "04_AGENT_C_DRUG_COMPARISON", "KpySig_TOP5_DRUG_HIGH_LOW_COMPARISON.tsv")))
expected_top5_sha256 <- tolower(get_option("top5-sha256", ""))
response_scale_label <- get_option("response-label", "")

if (!nzchar(expected_top5_sha256) || !grepl("^[0-9a-f]{64}$", expected_top5_sha256)) {
  stop("A valid --top5-sha256 from Agent B's frozen handoff is required; no comparison started.", call. = FALSE)
}
if (!nzchar(response_scale_label)) {
  stop("Supply --response-label exactly as resolved by Agent A's response-scale audit; no IC50 scale is inferred.", call. = FALSE)
}
for (path in c(top5_path, risk_path, mapping_path, prediction_path)) {
  if (!file.exists(path)) stop("Required frozen input is missing: ", path, call. = FALSE)
}
if (file.exists(output_path)) stop("Refusing to overwrite an existing result: ", output_path, call. = FALSE)
if (!requireNamespace("digest", quietly = TRUE)) stop("Package 'digest' is required to verify the frozen Top 5 SHA-256.", call. = FALSE)

actual_top5_sha256 <- tolower(digest::digest(top5_path, algo = "sha256", serialize = FALSE, file = TRUE))
if (!identical(actual_top5_sha256, expected_top5_sha256)) {
  stop("Agent B Top 5 SHA-256 does not match the frozen handoff value; no comparison started.", call. = FALSE)
}

normalize_token <- function(x) tolower(gsub("[^[:alnum:]]", "", x))
resolve_column <- function(data, aliases, label, required = TRUE) {
  normalized_names <- normalize_token(names(data))
  for (alias in aliases) {
    index <- which(normalized_names == normalize_token(alias))
    if (length(index) == 1L) return(names(data)[index])
    if (length(index) > 1L) stop("Ambiguous ", label, " field in ", paste(names(data), collapse = ", "), call. = FALSE)
  }
  if (required) stop("Cannot find ", label, " field. Available fields: ", paste(names(data), collapse = ", "), call. = FALSE)
  NULL
}
read_tsv <- function(path) {
  connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(connection), add = TRUE)
  utils::read.delim(connection, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
}
numeric_column <- function(data, column, label) {
  result <- suppressWarnings(as.numeric(as.character(data[[column]])))
  if (any(!is.finite(result))) stop(label, " contains missing or non-finite values.", call. = FALSE)
  result
}

top5_raw <- read_tsv(top5_path)
if (nrow(top5_raw) != 5L) stop("The frozen Agent B Top 5 file must contain exactly five data rows.", call. = FALSE)
drug_name_col <- resolve_column(top5_raw, c("drug_name", "Drug name", "Drug_Name"), "drug name")
drug_id_col <- resolve_column(top5_raw, c("drug_id", "gdsc_drug_id", "GDSC drug ID", "GDSC_ID"), "GDSC drug ID")
drug_key_col <- resolve_column(top5_raw, c("drug_column_name_raw"), "raw GDSC2 response-column key")
rho_col <- resolve_column(top5_raw, c("spearman_rho", "Spearman rho", "rho"), "Spearman rho")
top5 <- data.frame(
  drug_name = trimws(as.character(top5_raw[[drug_name_col]])),
  drug_id = trimws(as.character(top5_raw[[drug_id_col]])),
  drug_column_name_raw = trimws(as.character(top5_raw[[drug_key_col]])),
  spearman_rho = numeric_column(top5_raw, rho_col, "Top 5 Spearman rho"),
  stringsAsFactors = FALSE
)
if (anyNA(top5$drug_name) || any(!nzchar(top5$drug_name)) || anyNA(top5$drug_id) || any(!nzchar(top5$drug_id)) ||
    anyNA(top5$drug_column_name_raw) || any(!nzchar(top5$drug_column_name_raw)) ||
    anyDuplicated(top5$drug_id) || anyDuplicated(top5$drug_column_name_raw)) {
  stop("Top 5 readable names must be present; GDSC IDs and raw response-column keys must each be unique.", call. = FALSE)
}
if (any(top5$spearman_rho >= 0)) stop("The frozen Top 5 contains a non-negative rho; check Agent B's selection rule.", call. = FALSE)
top5 <- top5[order(top5$spearman_rho), , drop = FALSE]

risk_raw <- read_tsv(risk_path)
risk_id_col <- resolve_column(risk_raw, c("patient_id"), "patient ID")
risk_sample_col <- resolve_column(risk_raw, c("sample_id"), "frozen expression sample ID")
score_col <- resolve_column(risk_raw, c("RSF_risk_score"), "frozen KpySig score")
group_col <- resolve_column(risk_raw, c("risk_group"), "frozen KpySig risk group")
cutoff_col <- resolve_column(risk_raw, c("risk_median_cutoff"), "recorded frozen risk cutoff")
model_hash_col <- resolve_column(risk_raw, c("model_sha256"), "frozen KpySig model SHA-256")
fixed_threshold <- 49.67361809074
fixed_model_sha256 <- "1c9e99e2f372d9078b6dd0d2e783b8676cc4eb8f03821b16eaf74b118a43beb6"
risk <- data.frame(
  patient_id = trimws(as.character(risk_raw[[risk_id_col]])),
  sample_id = trimws(as.character(risk_raw[[risk_sample_col]])),
  score = numeric_column(risk_raw, score_col, "Frozen KpySig score"),
  group_raw = trimws(as.character(risk_raw[[group_col]])),
  recorded_cutoff = numeric_column(risk_raw, cutoff_col, "Recorded frozen risk cutoff"),
  model_sha256 = tolower(trimws(as.character(risk_raw[[model_hash_col]]))),
  stringsAsFactors = FALSE
)
if (nrow(risk) != 504L || anyNA(risk$patient_id) || any(!nzchar(risk$patient_id)) || anyDuplicated(risk$patient_id)) {
  stop("Frozen risk-group input must contain 504 unique TCGA patient IDs.", call. = FALSE)
}
if (anyNA(risk$sample_id) || any(!nzchar(risk$sample_id)) || anyDuplicated(risk$sample_id) ||
    any(abs(risk$recorded_cutoff - fixed_threshold) > 1e-10) ||
    anyNA(risk$model_sha256) || any(risk$model_sha256 != fixed_model_sha256)) {
  stop("Frozen sample IDs, recorded cutoff, or model SHA-256 do not match the D1-frozen input.", call. = FALSE)
}

mapping_raw <- read_tsv(mapping_path)
mapping_id_col <- resolve_column(mapping_raw, c("patient_id"), "expression-mapping patient ID")
mapping_sample_col <- resolve_column(mapping_raw, c("sample_id"), "expression-mapping sample ID")
mapping_exact_col <- resolve_column(mapping_raw, c("exact_frozen_sample_match"), "exact frozen sample-match flag")
mapping <- data.frame(
  patient_id = trimws(as.character(mapping_raw[[mapping_id_col]])),
  sample_id = trimws(as.character(mapping_raw[[mapping_sample_col]])),
  exact_match_raw = toupper(trimws(as.character(mapping_raw[[mapping_exact_col]]))),
  stringsAsFactors = FALSE
)
if (nrow(mapping) != 504L || anyNA(mapping$patient_id) || any(!nzchar(mapping$patient_id)) || anyDuplicated(mapping$patient_id) ||
    anyNA(mapping$sample_id) || any(!nzchar(mapping$sample_id)) || anyDuplicated(mapping$sample_id) ||
    anyNA(mapping$exact_match_raw) ||
    any(!mapping$exact_match_raw %in% c("TRUE", "T", "1", "YES"))) {
  stop("Frozen expression mapping must contain 504 unique patient/sample pairs, all exact-matched.", call. = FALSE)
}
mapping_index <- match(risk$patient_id, mapping$patient_id)
if (anyNA(mapping_index) || !setequal(risk$patient_id, mapping$patient_id) ||
    any(risk$sample_id != mapping$sample_id[mapping_index])) {
  stop("Risk-score patient/sample mapping does not match EXPRESSION_SAMPLE_MAPPING.tsv.", call. = FALSE)
}
group_lower <- tolower(risk$group_raw)
risk$risk_group <- ifelse(grepl("^high", group_lower), "High", ifelse(grepl("^low", group_lower), "Low", NA_character_))
if (anyNA(risk$risk_group)) stop("Risk groups must resolve to the frozen High/Low labels.", call. = FALSE)
expected_group <- ifelse(risk$score > fixed_threshold, "High", "Low")
if (!identical(risk$risk_group, expected_group)) stop("Risk-group labels do not match the frozen 49.67361809074 threshold.", call. = FALSE)
if (sum(risk$risk_group == "High") != 252L || sum(risk$risk_group == "Low") != 252L) {
  stop("Expected 252 High and 252 Low patients under the frozen D2 contract.", call. = FALSE)
}

prediction_raw <- read_tsv(prediction_path)
prediction_id_col <- resolve_column(prediction_raw, c("patient_id", "case_submitter_id", "bcr_patient_barcode"), "prediction-matrix patient ID")
prediction_sample_col <- resolve_column(prediction_raw, c("sample_id"), "prediction-matrix expression sample ID")
prediction_ids <- trimws(as.character(prediction_raw[[prediction_id_col]]))
prediction_sample_ids <- trimws(as.character(prediction_raw[[prediction_sample_col]]))
if (nrow(prediction_raw) != 504L || anyNA(prediction_ids) || any(!nzchar(prediction_ids)) || anyDuplicated(prediction_ids) ||
    anyNA(prediction_sample_ids) || any(!nzchar(prediction_sample_ids)) || anyDuplicated(prediction_sample_ids) || !setequal(prediction_ids, risk$patient_id)) {
  stop("Prediction matrix must contain the same 504 unique patient IDs as the frozen risk-group input.", call. = FALSE)
}
prediction_raw <- prediction_raw[match(risk$patient_id, prediction_ids), , drop = FALSE]
if (any(trimws(as.character(prediction_raw[[prediction_sample_col]])) != risk$sample_id)) {
  stop("Prediction-matrix sample IDs do not match the frozen patient/sample mapping.", call. = FALSE)
}
prediction_fields <- setdiff(names(prediction_raw), prediction_id_col)
prediction_fields <- setdiff(prediction_fields, prediction_sample_col)

rows <- vector("list", nrow(top5))
for (i in seq_len(nrow(top5))) {
  matched_fields <- prediction_fields[prediction_fields == top5$drug_column_name_raw[[i]]]
  if (length(matched_fields) != 1L) {
    stop("Expected exactly one prediction column for raw key ", top5$drug_column_name_raw[[i]], " (GDSC ID ", top5$drug_id[[i]], "); found ", length(matched_fields), call. = FALSE)
  }
  response <- suppressWarnings(as.numeric(as.character(prediction_raw[[matched_fields[[1L]]]])))
  valid <- is.finite(response)
  high <- response[valid & risk$risk_group == "High"]
  low <- response[valid & risk$risk_group == "Low"]
  if (length(high) < 1L || length(low) < 1L || length(unique(c(high, low))) < 2L) {
    stop("Insufficient or zero-variance predicted response for ", top5$drug_name[[i]], "; no comparison table written.", call. = FALSE)
  }
  high_q <- unname(stats::quantile(high, probs = c(0.25, 0.50, 0.75), names = FALSE, type = 7))
  low_q <- unname(stats::quantile(low, probs = c(0.25, 0.50, 0.75), names = FALSE, type = 7))
  test <- stats::wilcox.test(high, low, alternative = "two.sided", exact = FALSE, correct = TRUE)
  rows[[i]] <- data.frame(
    drug_name = top5$drug_name[[i]],
    drug_id = top5$drug_id[[i]],
    drug_column_name_raw = top5$drug_column_name_raw[[i]],
    prediction_column = matched_fields[[1L]],
    response_scale_label = response_scale_label,
    N_high = length(high),
    median_high = high_q[[2L]],
    Q1_high = high_q[[1L]],
    Q3_high = high_q[[3L]],
    N_low = length(low),
    median_low = low_q[[2L]],
    Q1_low = low_q[[1L]],
    Q3_low = low_q[[3L]],
    p_value = unname(test$p.value),
    N_valid_total = length(high) + length(low),
    stringsAsFactors = FALSE
  )
}
comparison <- do.call(rbind, rows)
comparison$BH_FDR <- stats::p.adjust(comparison$p_value, method = "BH")
comparison$test_method <- "Two-sided Wilcoxon rank-sum; normal approximation with continuity correction"
comparison$top5_sha256 <- actual_top5_sha256
comparison$risk_threshold <- fixed_threshold

if (!dir.exists(dirname(output_path))) stop("Output directory does not exist: ", dirname(output_path), call. = FALSE)
utils::write.table(comparison, file = output_path, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = "NA")
message("Wrote Agent C comparison table: ", output_path)
