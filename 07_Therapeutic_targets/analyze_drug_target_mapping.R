# Agent C first-round mapping gate.
# This file deliberately contains no pharmacology API calls or drug-target queries.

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
  message("MAPPING GATE CLOSED: no Agent B frozen Top 5 was supplied; no pharmacology query was made.")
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
roster_path <- to_r_io_path(get_option("roster", file.path(project_root, "04_AGENT_C_DRUG_COMPARISON", "FIG6B_TARGET_ROSTER_V1_D1V3_FINAL_20261105.tsv")))
expected_top5_sha256 <- tolower(get_option("top5-sha256", ""))
expected_roster_sha256 <- "D805433BD43C0EF2BC7432DCD030BBF739C68BACCD086488B11B4EA940B41DA5"

if (!nzchar(expected_top5_sha256) || !grepl("^[0-9a-f]{64}$", expected_top5_sha256)) {
  stop("A valid --top5-sha256 from Agent B's frozen handoff is required; mapping remains closed.", call. = FALSE)
}
for (path in c(top5_path, roster_path)) {
  if (!file.exists(path)) stop("Required frozen input is missing: ", path, call. = FALSE)
}
if (!requireNamespace("digest", quietly = TRUE)) stop("Package 'digest' is required to verify the frozen Top 5 SHA-256.", call. = FALSE)
actual_top5_sha256 <- tolower(digest::digest(top5_path, algo = "sha256", serialize = FALSE, file = TRUE))
if (!identical(actual_top5_sha256, expected_top5_sha256)) {
  stop("Agent B Top 5 SHA-256 does not match the frozen handoff value; mapping remains closed.", call. = FALSE)
}
actual_roster_sha256 <- toupper(digest::digest(roster_path, algo = "sha256", serialize = FALSE, file = TRUE))
if (!identical(actual_roster_sha256, expected_roster_sha256)) {
  stop("Figure 6B roster SHA-256 does not match the D1-frozen version; mapping remains closed.", call. = FALSE)
}

normalize_token <- function(x) tolower(gsub("[^[:alnum:]]", "", x))
resolve_column <- function(data, aliases, label) {
  normalized_names <- normalize_token(names(data))
  for (alias in aliases) {
    index <- which(normalized_names == normalize_token(alias))
    if (length(index) == 1L) return(names(data)[index])
    if (length(index) > 1L) stop("Ambiguous ", label, " field.", call. = FALSE)
  }
  stop("Cannot find ", label, " field in: ", paste(names(data), collapse = ", "), call. = FALSE)
}
read_tsv <- function(path) {
  connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(connection), add = TRUE)
  utils::read.delim(connection, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
}

top5 <- read_tsv(top5_path)
if (nrow(top5) != 5L) stop("The frozen Agent B Top 5 file must contain exactly five data rows.", call. = FALSE)
drug_name_col <- resolve_column(top5, c("drug_name", "Drug name", "Drug_Name"), "drug name")
drug_id_col <- resolve_column(top5, c("drug_id", "gdsc_drug_id", "GDSC drug ID", "GDSC_ID"), "GDSC drug ID")
drug_key_col <- resolve_column(top5, c("drug_column_name_raw"), "raw GDSC2 response-column key")
drug_names <- trimws(as.character(top5[[drug_name_col]]))
drug_ids <- trimws(as.character(top5[[drug_id_col]]))
drug_keys <- trimws(as.character(top5[[drug_key_col]]))
if (anyNA(drug_names) || any(!nzchar(drug_names)) || anyNA(drug_ids) || any(!nzchar(drug_ids)) ||
    anyNA(drug_keys) || any(!nzchar(drug_keys)) ||
    anyDuplicated(drug_ids) || anyDuplicated(drug_keys)) {
  stop("Frozen Top 5 requires readable names and unique GDSC IDs/raw keys; repeated readable names are permitted.", call. = FALSE)
}

roster <- read_tsv(roster_path)
gene_col <- resolve_column(roster, c("gene_symbol"), "Figure 6B target symbol")
if (nrow(roster) != 17L || anyDuplicated(trimws(as.character(roster[[gene_col]])))) {
  stop("The D1-derived Figure 6B target roster must contain exactly 17 unique symbols.", call. = FALSE)
}

message("TOP5 GATE VERIFIED: five unique GDSC IDs and raw response-column keys; repeated readable names are permitted; fixed roster has 17 unique Figure 6B targets.")
message("No external pharmacology query was made. Drug-target mapping remains deferred until Agent B freezes Top 5 and the authorized downstream step is opened.")
