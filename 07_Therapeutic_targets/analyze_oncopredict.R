# Agent B: oncoPredict preflight and gated, resumable GDSC2 prediction.
# Formal predictions require both an explicit coordinator gate and the exact
# SHA-256 of Agent A's frozen input asset.

options(stringsAsFactors = FALSE, warn = 1)

PROJECT_ROOT <- "external_data/KPY_FIG6_D2_MULTIAGENT_GDSC2_DRUG_SENSITIVITY_20261105T040827Z"
PROJECT_ROOT_CANONICAL <- "external_data/KPY_FIG6_D2_MULTIAGENT_GDSC2_DRUG_SENSITIVITY_20261105T040827Z"
AGENT_B_DIR <- file.path(PROJECT_ROOT, "03_AGENT_B_DRUG_PREDICTION")
AGENT_A_DIR <- file.path(PROJECT_ROOT, "02_AGENT_A_DATA_PREPARATION", "validation_v2")
AGENT_A_ASSET <- file.path(AGENT_A_DIR, "ONCOPREDICT_FROZEN_INPUT_ASSET.rds")
AGENT_A_PARAMETER_FILE <- file.path(AGENT_A_DIR, "ONCOPREDICT_PARAMETER_CONTRACT.tsv")
AGENT_A_SCALE_AUDIT <- file.path(AGENT_A_DIR, "GDSC2_RESPONSE_SCALE_AUDIT.md")
AGENT_A_ASSET_HASH_MANIFEST <- file.path(AGENT_A_DIR, "AGENT_A_OUTPUT_SHA256.tsv")
TASK_R_LIB <- "external_data/KPY_FIG6_D2_20261105T040827Z"
TASK_AUDIT_DIR <- file.path(TASK_R_LIB, "_installation_audit")
SCRIPT_FILE <- file.path(PROJECT_ROOT, "06_CODE", "agent_b_oncopredict.R")
EXPECTED_ONCOPREDICT_VERSION <- "1.3.1"

if (!dir.exists(TASK_R_LIB)) {
  stop("The isolated ASCII task library is missing: ", TASK_R_LIB, call. = FALSE)
}
.libPaths(c(TASK_R_LIB, .libPaths()))
normalize_path_key <- function(x) {
  path <- normalizePath(x, winslash = "/", mustWork = TRUE)
  tolower(sub("/+$", "", gsub("\\\\", "/", path)))
}
is_under_task_library <- function(path) {
  path_key <- normalize_path_key(normalizePath(path, winslash = "/", mustWork = TRUE))
  library_key <- normalize_path_key(normalizePath(TASK_R_LIB, winslash = "/", mustWork = TRUE))
  startsWith(path_key, paste0(sub("/+$", "", library_key), "/"))
}
if (!identical(normalize_path_key(.libPaths()[[1L]]), normalize_path_key(TASK_R_LIB))) {
  stop("The isolated ASCII task library is not first in .libPaths().", call. = FALSE)
}
if (!dir.exists(TASK_AUDIT_DIR)) {
  stop("The isolated task-library installation audit directory is missing.", call. = FALSE)
}

FIXED_PARAMETERS <- list(
  seed = 20261105L,
  batchCorrect = "standardize",
  powerTransformPhenotype = TRUE,
  removeLowVaryingGenes = 0.2,
  removeLowVaringGenesFrom = "rawData",
  minNumSamples = 10L,
  selection = 1L,
  pcr = FALSE,
  parallel = FALSE,
  cores = 1L
)
fixed_parameter_signature <- function() {
  paste(vapply(names(FIXED_PARAMETERS), function(nm) {
    paste0(nm, "=", paste(as.character(FIXED_PARAMETERS[[nm]]), collapse = ","))
  }, character(1L)), collapse = ";")
}
fixed_parameter_sha256 <- function() {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("The isolated task library must provide digest for checkpoint parameter fingerprinting.", call. = FALSE)
  }
  tolower(digest::digest(fixed_parameter_signature(), algo = "sha256", serialize = FALSE))
}
PRINT_OUTPUT <- TRUE
DRUGS_PER_BATCH <- 25L
EXPECTED_PATIENTS <- 504L
RISK_THRESHOLD <- 49.67361809074
EXPECTED_TRAINING_GENE_ROWS <- 17419L
EXPECTED_TEST_GENE_ROWS <- 19936L
EXPECTED_EXACT_SHARED_GENE_COUNT <- 15709L
MIN_EXACT_SHARED_GENES <- 10000L
MIN_SHARED_FRACTION_OF_SMALLER_MATRIX <- 0.80

fmt_value <- function(x) {
  if (!length(x)) return("<empty>")
  paste(as.character(x), collapse = ", ")
}

write_preflight <- function() {
  audit_stamp <- paste0(format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"), "_", Sys.getpid())
  audit_path <- file.path(TASK_AUDIT_DIR, paste0("ONCOPREDICT_PREFLIGHT_", audit_stamp, ".md"))
  lines <- c(
    "# Agent B oncoPredict environment preflight",
    "",
    paste0("- Timestamp UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste0("- R version: ", R.version.string),
    paste0("- Library paths: ", fmt_value(.libPaths())),
    "- Formal prediction executed: NO",
    "- GDSC2 response or predicted outcomes read: NO",
    "- Expression matrices / Agent A frozen asset read: NO",
    paste0("- Installed homogenizeData behavior: exact case-sensitive gene-symbol intersection in training-row order; expected frozen overlap ",
           EXPECTED_EXACT_SHARED_GENE_COUNT, " genes; both full matrices are passed to calcPhenotype()."),
    "- selection=1 behavior: mean-summarize duplicate gene symbols only; production loader requires unique symbols, so no duplicate-collapse branch is expected.",
    ""
  )

  if (!requireNamespace("oncoPredict", quietly = TRUE)) {
    upstream_imports <- c("parallel", "ridge", "car", "glmnet", "pls", "sva", "limma",
                          "GenomicFeatures", "BiocGenerics", "GenomicRanges", "IRanges", "S4Vectors")
    upstream_status <- vapply(upstream_imports, function(p) {
      if (!requireNamespace(p, quietly = TRUE)) return(paste0(p, "\tMISSING"))
      paste0(p, "\t", as.character(utils::packageVersion(p)))
    }, character(1L))
    lines <- c(lines,
      "## Package status",
      "",
      "`oncoPredict` is not installed in the ASCII isolated library or another visible library.",
      "The local calcPhenotype interface is unavailable until the version-pinned task-library installation is repaired.",
      "",
      "## Resolved dependency status",
      "",
      paste0("Expected official CRAN oncoPredict version: ", EXPECTED_ONCOPREDICT_VERSION, "."),
      "",
      "The following direct imports are checked in the ASCII task library plus the locked R library:",
      "",
      "```text",
      upstream_status,
      "```",
      "",
      "## Gate and isolated-library policy",
      "",
      paste0("- Isolated library: ", TASK_R_LIB, "."),
      "- Install only version-pinned official CRAN/Bioconductor packages into that library; do not write to the locked global library.",
      "- Formal prediction requires the corrected Agent A response-scale asset and audit plus explicit coordinator freeze confirmation and second-stage go.",
      "- This preflight itself makes no package-install or prediction call.",
      ""
    )
    writeLines(lines, audit_path, useBytes = TRUE)
    cat(paste(lines, collapse = "\n"), "\n", sep = "")
    return(invisible(FALSE))
  }

  pkg_version <- as.character(utils::packageVersion("oncoPredict"))
  pkg_path <- find.package("oncoPredict")
  if (!identical(pkg_version, EXPECTED_ONCOPREDICT_VERSION) ||
      !is_under_task_library(pkg_path)) {
    stop("Runner resolved an unexpected oncoPredict installation: version=", pkg_version,
         "; path=", pkg_path, call. = FALSE)
  }
  calc <- getExportedValue("oncoPredict", "calcPhenotype")
  calc_formals <- names(formals(calc))
  desc <- utils::packageDescription("oncoPredict")
  split_dep_field <- function(field) {
    x <- desc[[field]]
    if (is.null(x) || !nzchar(x)) return(character())
    parts <- trimws(strsplit(x, ",", fixed = TRUE)[[1L]])
    sub("[[:space:]]*\\(.*$", "", parts)
  }
  dep_names <- unique(c(split_dep_field("Depends"), split_dep_field("Imports"), split_dep_field("LinkingTo")))
  dep_names <- setdiff(dep_names, c("R", "oncoPredict"))
  dep_status <- if (!length(dep_names)) character() else vapply(dep_names, function(p) {
    if (!requireNamespace(p, quietly = TRUE)) return(paste0(p, "\tMISSING"))
    paste0(p, "\t", as.character(utils::packageVersion(p)))
  }, character(1L))
  body_lines <- deparse(body(calc), width.cutoff = 120L)
  source_path <- file.path(TASK_AUDIT_DIR, paste0("CALCPHENOTYPE_PREFLIGHT_SOURCE_", audit_stamp, ".txt"))
  writeLines(c(
    paste0("Package: oncoPredict ", pkg_version),
    "Function: oncoPredict::calcPhenotype",
    paste0("Formals: ", paste(deparse(formals(calc), width.cutoff = 120L), collapse = " ")),
    "",
    body_lines
  ), source_path, useBytes = TRUE)
  source_hash <- unname(tools::md5sum(source_path))
  lines <- c(lines,
    "## Package status",
    "",
    paste0("- Version: `", pkg_version, "`"),
    paste0("- Package path: `", find.package("oncoPredict"), "`"),
    "- Exported `calcPhenotype()` available: YES",
    paste0("- Formal argument names: `", paste(calc_formals, collapse = "`, `"), "`"),
    paste0("- Function source saved: `", basename(source_path), "` (MD5 `", source_hash, "`)"),
    "",
    "## Direct Depends/Imports/LinkingTo status",
    "",
    "```text",
    if (length(dep_status)) dep_status else "No non-base direct dependencies declared.",
    "```",
    "",
    paste0("- Missing direct dependencies: ", sum(grepl("\\tMISSING$", dep_status))),
    "- Formal prediction executed: NO",
    ""
  )
  writeLines(lines, audit_path, useBytes = TRUE)
  cat(paste(lines, collapse = "\n"), "\n", sep = "")
  invisible(TRUE)
}

sha256_file <- function(path, method = c("auto", "openssl", "digest", "certutil")) {
  method <- match.arg(method)
  if (!file.exists(path)) stop("Cannot hash a missing file: ", path, call. = FALSE)
  if (method %in% c("auto", "openssl") && requireNamespace("openssl", quietly = TRUE)) {
    path_size <- file.info(path)$size
    if (is.finite(path_size) && path_size <= .Machine$integer.max) {
      con <- file(path, open = "rb")
      on.exit(close(con), add = TRUE)
      bytes <- readBin(con, what = "raw", n = as.integer(path_size))
      return(tolower(unclass(as.character(openssl::sha256(bytes)))))
    }
    if (identical(method, "openssl")) {
      stop("The openssl raw-vector path is limited to files no larger than .Machine$integer.max bytes.",
           call. = FALSE)
    }
  }
  if (identical(method, "openssl")) stop("openssl was requested but is unavailable.", call. = FALSE)
  if (method %in% c("auto", "digest") && requireNamespace("digest", quietly = TRUE)) {
    return(tolower(digest::digest(path, algo = "sha256", serialize = FALSE, file = TRUE)))
  }
  if (identical(method, "digest")) stop("digest was requested but is unavailable.", call. = FALSE)
  certutil <- Sys.which("certutil.exe")
  if (!nzchar(certutil)) certutil <- Sys.which("certutil")
  if (!nzchar(certutil)) stop("Cannot verify the coordinator-confirmed asset SHA-256: openssl, digest, and Windows certutil are unavailable.", call. = FALSE)
  output <- suppressWarnings(system2(certutil, c("-hashfile", shQuote(path, type = "cmd"), "SHA256"), stdout = TRUE, stderr = TRUE))
  matches <- regmatches(output, gregexpr("[[:xdigit:]]{64}", output, perl = TRUE))
  hashes <- tolower(unlist(matches, use.names = FALSE))
  hashes <- hashes[nchar(hashes) == 64L]
  if (length(hashes) != 1L) stop("Windows certutil did not return one SHA-256 digest for: ", path, call. = FALSE)
  hashes[[1L]]
}

validate_response_scale_audit <- function(asset_scale) {
  if (!file.exists(AGENT_A_SCALE_AUDIT)) {
    stop("Corrected Agent A GDSC2_RESPONSE_SCALE_AUDIT.md is missing; formal prediction remains blocked.",
         call. = FALSE)
  }
  audit_lines <- trimws(readLines(AGENT_A_SCALE_AUDIT, warn = FALSE, encoding = "UTF-8"))
  key_pattern <- "^[-*]?[[:space:]]*(formal prediction output scale|calcPhenotype output scale|prediction_output_scale)\\s*[:=]"
  hits <- grep(key_pattern, audit_lines, ignore.case = TRUE, value = TRUE)
  if (length(hits) != 1L) {
    stop("Agent A scale audit must contain exactly one explicit formal prediction output scale entry.",
         call. = FALSE)
  }
  audit_scale <- trimws(sub("^[^:=]+[:=]\\s*", "", hits[[1L]]))
  asset_scale <- trimws(as.character(asset_scale[[1L]]))
  if (!nzchar(audit_scale) || !identical(audit_scale, asset_scale)) {
    stop("Agent A asset prediction_scale does not exactly match the corrected response-scale audit.",
         call. = FALSE)
  }
  audit_scale
}

get_component <- function(asset, role, aliases, required = TRUE) {
  if (!is.list(asset) || is.null(names(asset))) stop("Agent A asset must be a named list; cannot resolve component: ", role, call. = FALSE)
  found <- intersect(aliases, names(asset))
  if (length(found) > 1L) stop("Ambiguous Agent A asset fields for ", role, ": ", paste(found, collapse = ", "), call. = FALSE)
  if (!length(found)) {
    if (required) stop("Agent A frozen asset lacks ", role, ". Accepted field names: ", paste(aliases, collapse = ", "), call. = FALSE)
    return(NULL)
  }
  asset[[found[[1L]]]]
}

get_column <- function(x, target, aliases) {
  found <- intersect(aliases, names(x))
  if (length(found) != 1L) stop("Expected one exact source field for ", target, "; found: ", paste(found, collapse = ", "), call. = FALSE)
  as.character(x[[found[[1L]]]])
}

derive_prediction_scale_from_audit <- function(scale_audit) {
  if (is.list(scale_audit) && !is.data.frame(scale_audit)) {
    required <- c("source_scale", "transform", "transformed_scale", "transform_count")
    missing <- setdiff(required, names(scale_audit))
    if (length(missing)) {
      stop("Agent A gdsc2ResponseScaleAudit list is missing: ", paste(missing, collapse = ", "), call. = FALSE)
    }
    source_scale <- trimws(as.character(scale_audit$source_scale))
    transform <- trimws(as.character(scale_audit$transform))
    transformed_scale <- trimws(as.character(scale_audit$transformed_scale))
    transform_count <- suppressWarnings(as.integer(scale_audit$transform_count))
    if (length(source_scale) != 1L || length(transform) != 1L ||
        length(transformed_scale) != 1L || length(transform_count) != 1L ||
        is.na(transform_count) || !identical(source_scale, "natural-log(IC50)") ||
        !identical(transform, "exp(raw_lnIC50)") || transform_count != 1L ||
        !identical(transformed_scale,
                   "IC50 in original source assay concentration units; unit not specified by RDS/vignette")) {
      stop("Agent A response-scale audit must confirm natural-log(IC50) with exactly one exp() and preserve the unit-unresolved IC50 scale.", call. = FALSE)
    }
    return(transformed_scale)
  }
  if (!is.data.frame(scale_audit) || !nrow(scale_audit)) {
    stop("Agent A gdsc2ResponseScaleAudit must be a verified list or nonempty data.frame.", call. = FALSE)
  }
  source_scale <- trimws(get_column(scale_audit, "source_scale", c("source_scale")))
  transform <- trimws(get_column(scale_audit, "transform", c("transform")))
  transformed_scale <- trimws(get_column(scale_audit, "transformed_scale", c("transformed_scale")))
  if (anyNA(source_scale) || any(!nzchar(source_scale)) ||
      anyNA(transform) || any(!nzchar(transform)) ||
      anyNA(transformed_scale) || any(!nzchar(transformed_scale))) {
    stop("Agent A response-scale audit has missing/empty source_scale, transform, or transformed_scale entries.", call. = FALSE)
  }
  labels <- unique(transformed_scale)
  if (length(labels) != 1L) {
    stop("Agent A response-scale audit has more than one transformed_scale; one explicit scale is required for the prediction matrix.", call. = FALSE)
  }
  labels[[1L]]
}

as_numeric_matrix <- function(x, label) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) stop(label, " must be a numeric matrix in Agent A's frozen RDS asset.", call. = FALSE)
  x
}

validate_gene_intersection <- function(train_expr, test_expr) {
  train_genes <- rownames(train_expr)
  test_genes <- rownames(test_expr)
  if (is.null(train_genes) || is.null(test_genes) ||
      anyNA(train_genes) || anyNA(test_genes) ||
      any(!nzchar(train_genes)) || any(!nzchar(test_genes))) {
    stop("Training/test expression matrices must have nonempty gene symbols as row names.", call. = FALSE)
  }
  if (anyDuplicated(train_genes) || anyDuplicated(test_genes)) {
    stop("Training/test gene symbols must be unique; selection=1 is not used to silently repair duplicate symbols.", call. = FALSE)
  }
  # oncoPredict 1.3.1 homogenizeData() uses the exact, case-sensitive overlap
  # in training-row order. Keep both original matrices intact for calcPhenotype().
  common_genes <- train_genes[train_genes %in% test_genes]
  shared_n <- length(common_genes)
  shared_fraction <- shared_n / min(length(train_genes), length(test_genes))
  if (shared_n < MIN_EXACT_SHARED_GENES ||
      shared_fraction < MIN_SHARED_FRACTION_OF_SMALLER_MATRIX) {
    stop("Exact training/test gene-symbol overlap is too small: ", shared_n,
         " shared; fraction of smaller matrix=", signif(shared_fraction, 6L),
         ". Both full matrices are retained; no manual feature intersection is performed.", call. = FALSE)
  }
  if (shared_n != EXPECTED_EXACT_SHARED_GENE_COUNT) {
    stop("Exact shared-symbol count differs from corrected Agent A's frozen audit: expected ",
         EXPECTED_EXACT_SHARED_GENE_COUNT, ", observed ", shared_n,
         ". No matrices were subset and formal prediction remains blocked.", call. = FALSE)
  }
  list(
    training_gene_rows = length(train_genes),
    test_gene_rows = length(test_genes),
    exact_shared_gene_count = shared_n,
    shared_fraction_of_smaller_matrix = shared_fraction,
    homogenize_data_order = "trainingExprData row order",
    selection_value = FIXED_PARAMETERS$selection,
    selection_behavior = paste0("selection=1 mean-summarizes duplicates; input validation requires unique symbols, so duplicate handling is not invoked")
  )
}

canonical_parameter_value <- function(name, value) {
  value <- trimws(as.character(value))
  if (name %in% c("powerTransformPhenotype", "pcr", "parallel")) return(toupper(value))
  if (name %in% c("removeLowVaryingGenes", "minNumSamples", "selection", "cores", "seed")) {
    numeric_value <- suppressWarnings(as.numeric(value))
    if (is.finite(numeric_value)) return(format(numeric_value, scientific = FALSE, trim = TRUE))
  }
  value
}

validate_parameter_contract <- function() {
  if (!file.exists(AGENT_A_PARAMETER_FILE)) stop("Agent A parameter contract is not present; formal prediction remains blocked.", call. = FALSE)
  tab <- utils::read.delim(AGENT_A_PARAMETER_FILE, sep = "\t", header = TRUE, check.names = FALSE,
                           stringsAsFactors = FALSE, quote = "", comment.char = "")
  if (ncol(tab) < 2L) stop("Agent A parameter contract needs parameter and value columns.", call. = FALSE)
  low_names <- tolower(gsub("[^[:alnum:]]", "", names(tab)))
  pi <- which(low_names %in% c("parameter", "parametername", "name"))[1L]
  vi <- which(low_names %in% c("value", "fixedvalue", "contractvalue"))[1L]
  if (is.na(pi)) pi <- 1L
  if (is.na(vi)) vi <- setdiff(seq_len(ncol(tab)), pi)[1L]
  observed <- setNames(as.character(tab[[vi]]), as.character(tab[[pi]]))
  expected <- c(
    seed = "20261105", batchCorrect = "standardize", powerTransformPhenotype = "TRUE",
    removeLowVaryingGenes = "0.2", removeLowVaringGenesFrom = "rawData",
    minNumSamples = "10", selection = "1", pcr = "FALSE", parallel = "FALSE", cores = "1"
  )
  missing <- setdiff(names(expected), names(observed))
  if (length(missing)) stop("Agent A parameter contract is missing frozen settings: ", paste(missing, collapse = ", "), call. = FALSE)
  mismatch <- names(expected)[vapply(names(expected), function(nm) {
    !identical(canonical_parameter_value(nm, observed[[nm]]), canonical_parameter_value(nm, expected[[nm]]))
  }, logical(1L))]
  if (length(mismatch)) stop("Agent A parameter contract differs from the frozen D2 settings: ", paste(mismatch, collapse = ", "), call. = FALSE)
  invisible(observed)
}

canonicalize_tcga_roster <- function(patient_roster, expression_sample_ids) {
  if (!is.data.frame(patient_roster)) stop("Agent A tcgaPatientRoster must be a data.frame.", call. = FALSE)
  patient_id <- get_column(patient_roster, "patient_id", c("patient_id"))
  sample_id <- get_column(patient_roster, "sample_id", c("sample_id"))
  score <- suppressWarnings(as.numeric(get_column(patient_roster, "KpySig score", c("RSF_risk_score"))))
  group <- get_column(patient_roster, "risk_group", c("risk_group"))
  if (length(patient_id) != EXPECTED_PATIENTS || anyNA(patient_id) || any(!nzchar(patient_id)) ||
      anyDuplicated(patient_id)) stop("Agent A tcgaPatientRoster must contain the 504 frozen unique patient IDs.", call. = FALSE)
  if (length(sample_id) != EXPECTED_PATIENTS || anyNA(sample_id) || any(!nzchar(sample_id)) ||
      anyDuplicated(sample_id)) stop("Agent A tcgaPatientRoster must contain one unique tumor sample for each of 504 patients.", call. = FALSE)
  if (length(score) != EXPECTED_PATIENTS || any(!is.finite(score))) stop("Agent A tcgaPatientRoster must contain 504 finite RSF_risk_score values.", call. = FALSE)
  group <- ifelse(tolower(group) %in% c("high", "high risk"), "High",
                  ifelse(tolower(group) %in% c("low", "low risk"), "Low", NA_character_))
  expected_group <- ifelse(score > RISK_THRESHOLD, "High", "Low")
  if (anyNA(group) || !identical(group, expected_group)) stop("Agent A roster risk_group labels do not match the fixed 49.67361809074 threshold.", call. = FALSE)
  if (!setequal(sample_id, expression_sample_ids)) stop("tcgaPatientRoster sample IDs do not exactly match testExprData columns.", call. = FALSE)
  patient_order <- match(expression_sample_ids, sample_id)
  if (anyNA(patient_order)) stop("Could not align TCGA expression columns to tcgaPatientRoster.", call. = FALSE)
  data.frame(
    patient_id = patient_id[patient_order], sample_id = sample_id[patient_order],
    KpySig_score = score[patient_order], risk_group = group[patient_order],
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

canonicalize_gdsc2_drug_manifest <- function(drug_manifest, response_column_ids) {
  if (!is.data.frame(drug_manifest)) stop("Agent A gdsc2DrugManifest must be a data.frame.", call. = FALSE)
  drug_id <- suppressWarnings(as.numeric(get_column(drug_manifest, "GDSC numeric drug ID", c("gdsc_drug_id"))))
  drug_name <- get_column(drug_manifest, "readable drug_name", c("drug_name"))
  drug_key <- get_column(drug_manifest, "unique raw response-column key", c("drug_column_name_raw"))
  if (anyNA(drug_id) || any(!is.finite(drug_id)) || any(drug_id != floor(drug_id)) ||
      anyNA(drug_name) || any(!nzchar(drug_name)) || anyNA(drug_key) || any(!nzchar(drug_key)) ||
      anyDuplicated(drug_id) || anyDuplicated(drug_key)) {
    stop("Agent A GDSC2 manifest must have complete unique numeric IDs and unique raw response-column keys; duplicate readable names are allowed.", call. = FALSE)
  }
  if (any(grepl("[\t\r\n]", drug_key))) stop("Raw response-column keys cannot contain TSV control separators.", call. = FALSE)
  if (!setequal(drug_key, response_column_ids)) {
    stop("GDSC2 response columns do not exactly match gdsc2DrugManifest$drug_column_name_raw.", call. = FALSE)
  }
  drug_order <- match(response_column_ids, drug_key)
  data.frame(
    drug_id = as.integer(drug_id[drug_order]),
    drug_name = drug_name[drug_order],
    drug_column_name_raw = drug_key[drug_order],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

load_agent_a_asset <- function() {
  if (!file.exists(AGENT_A_ASSET)) stop("Agent A frozen input asset is missing: ", AGENT_A_ASSET, call. = FALSE)
  validate_parameter_contract()
  asset <- readRDS(AGENT_A_ASSET)
  train_expr <- as_numeric_matrix(get_component(asset, "trainingExprData", c("trainingExprData", "training_expr", "gdsc2_expression")), "GDSC2 training expression")
  train_response <- as_numeric_matrix(get_component(asset, "trainingPtype", c("trainingPtype", "training_ptype", "gdsc2_response")), "GDSC2 training response")
  test_expr <- as_numeric_matrix(get_component(asset, "testExprData", c("testExprData", "test_expr", "tcga_expression")), "TCGA test expression")
  patient_meta <- get_component(asset, "TCGA patient roster", c("tcgaPatientRoster"))
  drug_meta <- get_component(asset, "GDSC2 drug manifest", c("gdsc2DrugManifest"))
  response_scale_audit <- get_component(asset, "GDSC2 response-scale audit", c("gdsc2ResponseScaleAudit"))
  scale_info <- derive_prediction_scale_from_audit(response_scale_audit)
  scale_info <- validate_response_scale_audit(scale_info)
  if (is.null(rownames(train_expr)) || is.null(colnames(train_expr)) || is.null(rownames(train_response)) || is.null(colnames(train_response)) ||
      is.null(rownames(test_expr)) || is.null(colnames(test_expr))) stop("All Agent A matrices must preserve gene, cell-line, drug, and TCGA sample identifiers as dimnames.", call. = FALSE)
  if (anyDuplicated(colnames(train_expr)) || anyDuplicated(rownames(train_response)) || anyDuplicated(colnames(train_response)) ||
      anyDuplicated(colnames(test_expr))) stop("Training cell-line, drug, and TCGA sample IDs must be unique.", call. = FALSE)
  if (any(!is.finite(train_expr)) || any(!is.finite(test_expr))) stop("Expression matrices contain nonfinite values; inspect Agent A's frozen-input QC.", call. = FALSE)
  if (any(is.infinite(train_response))) stop("Training response contains Inf; inspect Agent A's response-scale audit.", call. = FALSE)
  gene_intersection <- validate_gene_intersection(train_expr, test_expr)
  if (!setequal(colnames(train_expr), rownames(train_response))) stop("GDSC2 expression and response cell-line IDs do not match exactly.", call. = FALSE)
  train_response <- train_response[colnames(train_expr), , drop = FALSE]

  patient_table <- canonicalize_tcga_roster(patient_meta, colnames(test_expr))
  drug_manifest <- canonicalize_gdsc2_drug_manifest(drug_meta, colnames(train_response))
  list(trainingExprData = train_expr, trainingPtype = train_response, testExprData = test_expr,
       patient_metadata = patient_table, drug_manifest = drug_manifest,
       prediction_scale = as.character(scale_info), gene_intersection = gene_intersection)
}

atomic_replace <- function(tmp, path) {
  if (file.exists(path)) {
    backup <- paste0(path, ".previous_", format(Sys.time(), "%Y%m%dT%H%M%S", tz = "UTC"))
    if (!file.rename(path, backup)) stop("Could not preserve existing output before update: ", path, call. = FALSE)
  }
  if (!file.rename(tmp, path)) stop("Could not finalize output: ", path, call. = FALSE)
}

write_tsv_atomic <- function(x, path) {
  tmp <- paste0(path, ".tmp_", Sys.getpid())
  utils::write.table(x, file = tmp, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA", fileEncoding = "UTF-8")
  atomic_replace(tmp, path)
}

write_tsv_gz_atomic <- function(x, path) {
  tmp <- paste0(path, ".tmp_", Sys.getpid(), ".gz")
  con <- gzfile(tmp, open = "wt")
  utils::write.table(x, file = con, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA")
  close(con)
  atomic_replace(tmp, path)
}

checkpoint_files <- function(dir, index) {
  prefix <- sprintf("drug_%04d_attempt", index)
  list.files(dir, pattern = paste0("^", prefix, "[0-9]{3}\\.rds$"), full.names = TRUE)
}

read_checkpoint <- function(dir, index, asset_hash, package_version, drug_key, sample_ids,
                            script_sha256, parameters_sha256) {
  candidates <- sort(checkpoint_files(dir, index), decreasing = TRUE)
  for (p in candidates) {
    z <- tryCatch(readRDS(p), error = function(e) NULL)
    if (is.null(z) || !identical(z$asset_sha256, asset_hash) || !identical(z$package_version, package_version) ||
        !identical(z$script_sha256, script_sha256) || !identical(z$parameters_sha256, parameters_sha256) ||
        !identical(z$drug_column_name_raw, drug_key) || length(z$prediction) != length(sample_ids) ||
        !identical(names(z$prediction), sample_ids)) next
    return(z$prediction)
  }
  NULL
}

save_checkpoint <- function(dir, index, asset_hash, package_version, drug_key, drug_id, drug_name,
                            script_sha256, parameters_sha256, prediction) {
  candidates <- checkpoint_files(dir, index)
  attempt <- if (length(candidates)) max(as.integer(sub(".*attempt([0-9]{3})\\.rds$", "\\1", basename(candidates)))) + 1L else 1L
  path <- file.path(dir, sprintf("drug_%04d_attempt%03d.rds", index, attempt))
  tmp <- paste0(path, ".tmp_", Sys.getpid())
  saveRDS(list(asset_sha256 = asset_hash, package_version = package_version,
               drug_column_name_raw = drug_key, drug_name = drug_name,
               drug_id = drug_id, script_sha256 = script_sha256,
               parameters_sha256 = parameters_sha256, prediction = prediction), tmp)
  if (!file.rename(tmp, path)) stop("Could not write immutable drug checkpoint: ", path, call. = FALSE)
  invisible(path)
}

validate_calc_api <- function(calc) {
  args <- c("trainingExprData", "trainingPtype", "testExprData", "batchCorrect",
            "powerTransformPhenotype", "removeLowVaryingGenes", "minNumSamples", "selection",
            "printOutput", "pcr", "removeLowVaringGenesFrom", "parallel", "cores",
            "report_pc", "cc", "percent", "rsq", "folder")
  missing <- setdiff(args, names(formals(calc)))
  if (length(missing)) stop("Installed calcPhenotype() does not support required frozen/output-control arguments: ", paste(missing, collapse = ", "),
                            ". Inspect official docs and function source before any compatibility change.", call. = FALSE)
}

run_calc_subset <- function(drugs, train_expr, train_response, test_expr, calc) {
  if (!length(drugs)) return(list(values = list(), failures = list()))
  set.seed(FIXED_PARAMETERS$seed)
  caught <- character()
  args <- list(
    trainingExprData = train_expr,
    trainingPtype = train_response[, drugs, drop = FALSE],
    testExprData = test_expr,
    batchCorrect = FIXED_PARAMETERS$batchCorrect,
    powerTransformPhenotype = FIXED_PARAMETERS$powerTransformPhenotype,
    removeLowVaryingGenes = FIXED_PARAMETERS$removeLowVaryingGenes,
    minNumSamples = FIXED_PARAMETERS$minNumSamples,
    selection = FIXED_PARAMETERS$selection,
    printOutput = PRINT_OUTPUT,
    pcr = FIXED_PARAMETERS$pcr,
    removeLowVaringGenesFrom = FIXED_PARAMETERS$removeLowVaringGenesFrom,
    report_pc = FALSE,
    cc = FALSE,
    percent = 80,
    rsq = FALSE,
    folder = FALSE,
    parallel = FIXED_PARAMETERS$parallel,
    cores = FIXED_PARAMETERS$cores
  )
  answer <- tryCatch(withCallingHandlers(do.call(calc, args),
    warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) e)
  if (inherits(answer, "error")) {
    if (length(drugs) == 1L) return(list(values = list(), failures = setNames(list(conditionMessage(answer)), drugs)))
    mid <- ceiling(length(drugs) / 2L)
    left <- run_calc_subset(drugs[seq_len(mid)], train_expr, train_response, test_expr, calc)
    right <- run_calc_subset(drugs[(mid + 1L):length(drugs)], train_expr, train_response, test_expr, calc)
    return(list(values = c(left$values, right$values), failures = c(left$failures, right$failures)))
  }
  if (is.list(answer) && !is.null(answer$DrugPredictions)) answer <- answer$DrugPredictions
  if (!is.matrix(answer) && !is.data.frame(answer)) {
    problem <- "calcPhenotype() returned neither a prediction matrix nor a list with DrugPredictions."
    if (length(drugs) == 1L) return(list(values = list(), failures = setNames(list(problem), drugs)))
    mid <- ceiling(length(drugs) / 2L)
    left <- run_calc_subset(drugs[seq_len(mid)], train_expr, train_response, test_expr, calc)
    right <- run_calc_subset(drugs[(mid + 1L):length(drugs)], train_expr, train_response, test_expr, calc)
    return(list(values = c(left$values, right$values), failures = c(left$failures, right$failures)))
  }
  answer <- as.matrix(answer)
  if (is.null(rownames(answer)) || !setequal(rownames(answer), colnames(test_expr))) {
    problem <- "calcPhenotype() returned unexpected TCGA sample row names."
    if (length(drugs) == 1L) return(list(values = list(), failures = setNames(list(problem), drugs)))
    mid <- ceiling(length(drugs) / 2L)
    left <- run_calc_subset(drugs[seq_len(mid)], train_expr, train_response, test_expr, calc)
    right <- run_calc_subset(drugs[(mid + 1L):length(drugs)], train_expr, train_response, test_expr, calc)
    return(list(values = c(left$values, right$values), failures = c(left$failures, right$failures)))
  }
  if (!is.null(rownames(answer))) answer <- answer[colnames(test_expr), , drop = FALSE]
  values <- list()
  failures <- list()
  for (drug in drugs) {
    if (is.null(colnames(answer)) || !drug %in% colnames(answer)) {
      failures[[drug]] <- if (length(caught)) paste(c(caught, "No returned prediction column for drug."), collapse = " | ") else "No returned prediction column for drug."
    } else {
      values[[drug]] <- setNames(as.numeric(answer[, drug]), colnames(test_expr))
    }
  }
  if (length(caught)) for (drug in names(values)) attr(values[[drug]], "warnings") <- paste(unique(caught), collapse = " | ")
  list(values = values, failures = failures)
}

write_progress <- function(progress) {
  write_tsv_atomic(progress, file.path(AGENT_B_DIR, "GDSC2_PREDICTION_RUN_PROGRESS.tsv"))
}

run_formal_prediction <- function(confirmed_hash) {
  if (!identical(Sys.getenv("D2_COORDINATOR_AGENT_A_FREEZE_CONFIRMED", unset = ""), "YES")) {
    stop("FORMAL PREDICTION BLOCKED: coordinator must explicitly confirm the frozen Agent A asset, then set D2_COORDINATOR_AGENT_A_FREEZE_CONFIRMED=YES for this invocation.", call. = FALSE)
  }
  if (!identical(Sys.getenv("D2_COORDINATOR_FORMAL_PREDICTION_GO", unset = ""), "YES")) {
    stop("FORMAL PREDICTION BLOCKED: waiting for the coordinator's explicit second-stage go.", call. = FALSE)
  }
  if (!grepl("^[[:xdigit:]]{64}$", confirmed_hash)) stop("Supply the coordinator-confirmed 64-character Agent A asset SHA-256.", call. = FALSE)
  if (!file.exists(AGENT_A_ASSET)) stop("Agent A frozen input asset is not present.", call. = FALSE)
  actual_hash <- sha256_file(AGENT_A_ASSET)
  if (!identical(tolower(confirmed_hash), actual_hash)) stop("Coordinator-confirmed hash does not match the current Agent A asset; no prediction was run.", call. = FALSE)
  if (!requireNamespace("oncoPredict", quietly = TRUE)) stop("oncoPredict 1.3.1 is unavailable in the ASCII isolated task library.", call. = FALSE)
  package_path <- find.package("oncoPredict")
  if (!identical(as.character(utils::packageVersion("oncoPredict")), EXPECTED_ONCOPREDICT_VERSION) ||
      !is_under_task_library(package_path)) {
    stop("Formal prediction blocked: oncoPredict 1.3.1 did not resolve from the ASCII isolated task library.", call. = FALSE)
  }
  calc <- getExportedValue("oncoPredict", "calcPhenotype")
  validate_calc_api(calc)
  package_version <- as.character(utils::packageVersion("oncoPredict"))
  input <- load_agent_a_asset()
  script_sha256 <- sha256_file(SCRIPT_FILE)
  parameters_sha256 <- fixed_parameter_sha256()

  train_expr <- input$trainingExprData
  train_response <- input$trainingPtype
  test_expr <- input$testExprData
  patients <- input$patient_metadata
  drugs <- input$drug_manifest
  if (ncol(test_expr) != EXPECTED_PATIENTS || nrow(patients) != EXPECTED_PATIENTS) stop("Agent A test expression/metadata must contain exactly 504 patients.", call. = FALSE)
  if (anyDuplicated(drugs$drug_column_name_raw) || anyDuplicated(drugs$drug_id)) {
    stop("Agent A drug manifest must have unique raw response-column keys and numeric IDs; readable names may repeat.", call. = FALSE)
  }

  run_key <- paste0(substr(actual_hash, 1L, 16L), "_code-", substr(script_sha256, 1L, 12L),
                    "_params-", substr(parameters_sha256, 1L, 12L),
                    "_oncoPredict-", gsub("[^A-Za-z0-9.-]", "_", package_version), "_D2fixed")
  checkpoint_dir <- file.path(AGENT_B_DIR, "checkpoints", run_key)
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  n_train <- colSums(is.finite(train_response))
  response_variance <- vapply(seq_len(ncol(train_response)), function(j) {
    z <- train_response[is.finite(train_response[, j]), j]
    if (length(z) < 2L) NA_real_ else stats::var(z)
  }, numeric(1L))
  status <- rep("PENDING", nrow(drugs))
  message <- rep("", nrow(drugs))
  prediction_n <- rep(NA_integer_, nrow(drugs))
  nonfinite_n <- rep(NA_integer_, nrow(drugs))
  zero_variance <- rep(NA, nrow(drugs))
  predictions <- vector("list", nrow(drugs))
  names(predictions) <- drugs$drug_column_name_raw
  eligible <- character()

  for (i in seq_len(nrow(drugs))) {
    drug_key <- drugs$drug_column_name_raw[[i]]
    if (n_train[[i]] < FIXED_PARAMETERS$minNumSamples) {
      status[[i]] <- "NOT_EVALUABLE_INSUFFICIENT_TRAINING_N"
      message[[i]] <- paste0("Finite GDSC2 response samples: ", n_train[[i]])
      next
    }
    if (!is.finite(response_variance[[i]]) || response_variance[[i]] == 0) {
      status[[i]] <- "NOT_EVALUABLE_CONSTANT_TRAINING_RESPONSE"
      message[[i]] <- "Training response has fewer than two finite values or zero variance."
      next
    }
    cached <- read_checkpoint(checkpoint_dir, i, actual_hash, package_version, drug_key,
                              colnames(test_expr), script_sha256, parameters_sha256)
    if (!is.null(cached)) {
      predictions[[drug_key]] <- cached
      status[[i]] <- "SUCCESS"
      prediction_n[[i]] <- sum(is.finite(cached))
      nonfinite_n[[i]] <- sum(!is.finite(cached))
      zero_variance[[i]] <- length(unique(cached[is.finite(cached)])) <= 1L
    } else {
      eligible <- c(eligible, drug_key)
    }
  }

  index_by_key <- setNames(seq_len(nrow(drugs)), drugs$drug_column_name_raw)
  chunks <- split(eligible, ceiling(seq_along(eligible) / DRUGS_PER_BATCH))
  if (length(eligible)) {
    for (b in seq_along(chunks)) {
      current <- chunks[[b]]
      outcome <- run_calc_subset(current, train_expr, train_response, test_expr, calc)
      for (drug_key in names(outcome$values)) {
        i <- index_by_key[[drug_key]]
        value <- outcome$values[[drug_key]]
        if (!any(is.finite(value))) {
          status[[i]] <- "PREDICTION_INVALID_NONFINITE_OUTPUT"
          message[[i]] <- "No finite predicted response values were returned."
          next
        }
        save_checkpoint(checkpoint_dir, i, actual_hash, package_version, drug_key,
                        drugs$drug_id[[i]], drugs$drug_name[[i]], script_sha256,
                        parameters_sha256, value)
        predictions[[drug_key]] <- value
        status[[i]] <- "SUCCESS"
        prediction_n[[i]] <- sum(is.finite(value))
        nonfinite_n[[i]] <- sum(!is.finite(value))
        zero_variance[[i]] <- length(unique(value[is.finite(value)])) <= 1L
        warn_text <- attr(value, "warnings")
        if (!is.null(warn_text)) message[[i]] <- warn_text
      }
      for (drug_key in names(outcome$failures)) {
        i <- index_by_key[[drug_key]]
        status[[i]] <- "PREDICTION_FAILED"
        message[[i]] <- as.character(outcome$failures[[drug_key]])
      }
      progress <- data.frame(batch = b, drug_id = drugs$drug_id, drug_name = drugs$drug_name,
                             drug_column_name_raw = drugs$drug_column_name_raw,
                             training_n = as.integer(n_train), training_response_variance = response_variance,
                             prediction_status = status, status_message = message,
                             stringsAsFactors = FALSE)
      write_progress(progress)
    }
  }

  qc <- data.frame(
    drug_id = drugs$drug_id,
    drug_name = drugs$drug_name,
    drug_column_name_raw = drugs$drug_column_name_raw,
    training_n = as.integer(n_train),
    training_response_variance = response_variance,
    prediction_status = status,
    status_message = message,
    prediction_scale = paste0("oncoPredict returned response; training phenotype scale: ", input$prediction_scale),
    oncoPredict_version = package_version,
    patient_prediction_n = prediction_n,
    prediction_nonfinite_n = nonfinite_n,
    prediction_zero_variance = zero_variance,
    stringsAsFactors = FALSE
  )
  write_tsv_atomic(qc, file.path(AGENT_B_DIR, "GDSC2_DRUG_PREDICTION_QC.tsv"))

  successful <- which(status == "SUCCESS")
  collisions <- intersect(drugs$drug_column_name_raw[successful], c("patient_id", "sample_id", "KpySig_score", "risk_group"))
  if (length(collisions)) stop("Raw response-column key collides with a required patient field: ", paste(collisions, collapse = ", "), call. = FALSE)
  output <- patients
  for (i in successful) output[[drugs$drug_column_name_raw[[i]]]] <- predictions[[drugs$drug_column_name_raw[[i]]]]
  write_tsv_gz_atomic(output, file.path(AGENT_B_DIR, "TCGA504_GDSC2_PREDICTED_DRUG_RESPONSE.tsv.gz"))

  parameter_log <- data.frame(parameter = c(names(FIXED_PARAMETERS), "printOutput", "report_pc", "cc", "percent", "rsq", "folder"),
                              value = c(as.character(unlist(FIXED_PARAMETERS)), "TRUE", "FALSE", "FALSE", "80", "FALSE", "FALSE"),
                              stringsAsFactors = FALSE)
  run_meta <- c(
    paste0("run_key\t", run_key), paste0("agent_a_asset_sha256\t", actual_hash),
    paste0("runner_script_sha256\t", script_sha256),
    paste0("fixed_parameter_sha256\t", parameters_sha256),
    paste0("oncoPredict_version\t", package_version), paste0("prediction_scale\t", input$prediction_scale),
    paste0("patients\t", nrow(test_expr)), paste0("drugs_in_manifest\t", nrow(drugs)),
    paste0("training_expression_gene_rows\t", input$gene_intersection$training_gene_rows),
    paste0("tcga_expression_gene_rows\t", input$gene_intersection$test_gene_rows),
    paste0("exact_shared_expression_gene_count\t", input$gene_intersection$exact_shared_gene_count),
    paste0("shared_fraction_of_smaller_expression_matrix\t", format(input$gene_intersection$shared_fraction_of_smaller_matrix, digits = 8L)),
    paste0("homogenizeData_gene_order\t", input$gene_intersection$homogenize_data_order),
    paste0("calcPhenotype_selection\t", input$gene_intersection$selection_value),
    paste0("selection_behavior\t", input$gene_intersection$selection_behavior),
    paste0("prediction_and_checkpoint_key\tdrug_column_name_raw"),
    paste0("readable_drug_name_duplicates_allowed\tYES; ", length(unique(drugs$drug_name)), " unique labels for ", nrow(drugs), " drug IDs"),
    paste0("successful_predictions\t", sum(status == "SUCCESS")),
    paste0("failed_predictions\t", sum(status == "PREDICTION_FAILED")),
    paste0("fixed_parameter_contract\t", paste(parameter_log$parameter, parameter_log$value, sep = "=", collapse = ";")),
    paste0("timestamp_utc\t", format(Sys.time(), tz = "UTC", usetz = TRUE))
  )
  writeLines(run_meta, file.path(AGENT_B_DIR, paste0("PREDICTION_RUN_", run_key, ".tsv")), useBytes = TRUE)
  writeLines(capture.output(utils::sessionInfo()), file.path(AGENT_B_DIR, paste0("SESSION_INFO_", run_key, ".txt")), useBytes = TRUE)
  cat("Completed/updated the resumable Agent B prediction run.\n")
  cat("Successful drugs:", sum(status == "SUCCESS"), "of", nrow(drugs), "\n")
  cat("Failed drugs:", sum(status == "PREDICTION_FAILED"), "\n")
}

main <- function(args) {
  if (!length(args) || args[[1L]] %in% c("preflight", "inspect")) {
    write_preflight()
    return(invisible(NULL))
  }
  if (identical(args[[1L]], "run")) {
    hash_flag <- match("--confirmed-agent-a-asset-sha256", args)
    if (is.na(hash_flag) || hash_flag >= length(args)) stop("Usage: run --confirmed-agent-a-asset-sha256 <64-character SHA-256>", call. = FALSE)
    run_formal_prediction(args[[hash_flag + 1L]])
    return(invisible(NULL))
  }
  if (args[[1L]] %in% c("help", "--help", "-h")) {
    cat("Usage:\n  agent_b_oncopredict.R preflight\n  agent_b_oncopredict.R run --confirmed-agent-a-asset-sha256 <SHA256>\n")
    return(invisible(NULL))
  }
  stop("Unknown command. Use preflight, run, or help.", call. = FALSE)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
