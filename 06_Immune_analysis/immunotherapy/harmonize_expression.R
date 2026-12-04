.libPaths(c("external_data/KPY_FIG4_D2_20261103T031620Z", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})

model_root <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
out_root <- "external_data/KPY_FIG5_D2_IMMUNOTHERAPY_RESPONSE_COHORTS_20261104T034517Z"
public_root <- file.path(out_root, "02_PUBLIC_DATA")
raw_root <- file.path(out_root, "04_RSF_PROJECTION")
param_root <- file.path(raw_root, "PREPROCESSING_PARAMETERS")
dir.create(param_root, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) fread(path, sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = c("", "NA"))
write_tsv <- function(x, path) fwrite(x, path, sep = "\t", na = "", quote = FALSE)
clean_quotes <- function(x) gsub('^"|"$', "", x)
read_geo_line <- function(lines, prefix, occurrence = 1L) {
  ii <- grep(paste0("^", prefix), lines)
  if (length(ii) < occurrence) return(NULL)
  strsplit(lines[ii[occurrence]], "\t", fixed = FALSE)[[1]][-1L] |> clean_quotes()
}
normalize_selected_counts <- function(counts, method_label, cohort, lib_size, norm_factor) {
  counts <- as.matrix(counts)
  storage.mode(counts) <- "numeric"
  if (any(!is.finite(counts)) || any(counts < 0)) stop(cohort, ": non-finite or negative count values")
  if (any(abs(counts - round(counts)) > 1e-8)) stop(cohort, ": input declared raw counts but contains non-integers")
  if (is.null(rownames(counts)) || anyDuplicated(rownames(counts))) stop(cohort, ": count row identifiers must be unique before normalization")
  if (length(lib_size) != ncol(counts) || length(norm_factor) != ncol(counts)) stop(cohort, ": normalization metadata do not match sample columns")
  dge <- edgeR::DGEList(counts = counts, lib.size = lib_size, norm.factors = norm_factor)
  logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1, normalized.lib.sizes = TRUE)
  x <- t(logcpm)
  center <- colMeans(x)
  scale <- apply(x, 2L, sd)
  zero <- !is.finite(scale) | scale == 0
  z <- sweep(sweep(x, 2L, center, "-"), 2L, ifelse(zero, 1, scale), "/")
  colnames(z) <- colnames(x)
  list(expr = x, z = z, center = center, scale = scale, zero = zero,
       norm_factor = norm_factor, library_size = lib_size,
       method = method_label)
}
map <- read_tsv(file.path(model_root, "02_FROZEN_DATA/KPY314_TO_COMMON222_MAPPING.tsv"))
genes <- as.character(map$gene_symbol[toupper(as.character(map$model_input_222)) == "TRUE"])
stopifnot(length(genes) == 222L, !anyDuplicated(genes))
write_tsv(data.frame(rank = seq_along(genes), gene_symbol = genes), file.path(out_root, "01_FROZEN_MODEL/KPY_COMMON_222_GENES.tsv"))

# GSE126044: series-matrix labels are explicitly linked by GSM and sample title.
gse_dir <- file.path(public_root, "GSE126044")
gse_counts_file <- file.path(gse_dir, "GSE126044_counts.txt.gz")
gse_series_file <- file.path(gse_dir, "GSE126044_series_matrix.txt.gz")
lines <- readLines(gzfile(gse_series_file), warn = FALSE)
titles <- read_geo_line(lines, "!Sample_title")
gsms <- read_geo_line(lines, "!Sample_geo_accession")
response_line <- grep('^!Sample_characteristics_ch1.*patient response:', lines, value = TRUE)
specimen_line <- grep('^!Sample_characteristics_ch1.*sample: (fresh|FFPE)', lines, value = TRUE)
tissue_line <- grep('^!Sample_characteristics_ch1.*tissue:', lines, value = TRUE)
timing_line <- grep('^!Sample_characteristics_ch1.*treatment status:', lines, value = TRUE)
parse_values <- function(line) clean_quotes(strsplit(line, "\t")[[1]][-1L])
if (length(response_line) != 1L || length(specimen_line) != 1L || length(tissue_line) != 1L || length(timing_line) != 1L) stop("GSE126044 series matrix characteristics are not uniquely parseable")
gse_response_original <- sub("^patient response: ", "", parse_values(response_line))
gse_response_key <- tolower(trimws(gse_response_original))
if (any(!gse_response_key %in% c("responder", "non-responder"))) stop("GSE126044 contains an unrecognized response label; do not coerce it to NR")
gse_meta <- data.frame(
  cohort = "GSE126044",
  sample_id = gsms,
  sample_title = titles,
  sample_key = sub("^RNA-seq_", "", titles),
  patient_id = sub("^RNA-seq_", "", titles),
  histology = "NSCLC; per-sample histology not available in GEO",
  treatment = "anti-PD-1; drug not linked per sample in GEO",
  sample_timing = sub("^treatment status: ", "", parse_values(timing_line)),
  response_original = gse_response_original,
  response_group = ifelse(gse_response_key == "responder", "R", "NR"),
  specimen_type = sub("^sample: ", "", parse_values(specimen_line)),
  tissue = sub("^tissue: ", "", parse_values(tissue_line)),
  patient_id_source = "GEO sample title case code; series states 16 patient samples; no separate patient_id field",
  stringsAsFactors = FALSE
)
if (nrow(gse_meta) != 16L || anyDuplicated(gse_meta$sample_id) || anyDuplicated(gse_meta$patient_id)) stop("GSE126044 sample roster invariant failed")
if (any(gse_meta$sample_timing != "pre-treatment")) stop("GSE126044 contains non-baseline samples")
raw_gse <- read_tsv(gse_counts_file)
if (ncol(raw_gse) != 17L) stop("GSE126044 count matrix is expected to have one gene column plus 16 samples")
names(raw_gse)[1L] <- "gene_symbol"
count_cols <- names(raw_gse)[-1L]
if (!setequal(count_cols, gse_meta$sample_key)) stop("GSE126044 count columns do not map one-to-one to GEO sample titles")
raw_gse <- raw_gse[, c("gene_symbol", gse_meta$sample_key), drop = FALSE]
gse_symbols <- trimws(as.character(raw_gse$gene_symbol))
if (anyNA(gse_symbols) || any(gse_symbols == "")) stop("GSE126044 has empty gene symbols")
gse_raw_counts <- as.matrix(raw_gse[, gse_meta$sample_key, drop = FALSE])
storage.mode(gse_raw_counts) <- "numeric"
gse_all_gene_counts <- rowsum(gse_raw_counts, group = gse_symbols, reorder = FALSE)
gse_dge_all <- edgeR::calcNormFactors(edgeR::DGEList(counts = gse_all_gene_counts), method = "TMM")
gse_gene_map <- read_tsv(file.path(out_root, "03_FEATURE_COVERAGE/GSE126044_222_SYMBOL_SOURCE_MAPPING.tsv"))
if (!all(c("source_row", "model_feature", "symbol_value") %in% names(gse_gene_map))) stop("GSE official HGNC source mapping is incomplete")
gse_source_rows <- as.integer(gse_gene_map$source_row)
if (anyNA(gse_source_rows) || any(gse_source_rows < 1L | gse_source_rows > nrow(raw_gse))) stop("GSE source-row mapping is out of bounds")
gse_feature_counts <- rowsum(gse_raw_counts[gse_source_rows, , drop = FALSE],
                             group = as.character(gse_gene_map$model_feature), reorder = FALSE)
gse_lib_size <- as.numeric(gse_dge_all$samples$lib.size)
gse_norm_factor <- as.numeric(gse_dge_all$samples$norm.factors)
gse_norm <- normalize_selected_counts(gse_feature_counts,
  "FeatureCounts raw counts -> unique HGNC/alias source-row mapping -> all-symbol TMM -> model-feature log2-CPM (prior.count=1) -> cohort-wise z-score",
  "GSE126044", gse_lib_size, gse_norm_factor)
gse_meta <- gse_meta[match(rownames(gse_norm$expr), gse_meta$sample_key), , drop = FALSE]
if (nrow(gse_meta) != 16L || anyNA(gse_meta$sample_key)) stop("GSE expression samples did not resolve to the 16-sample clinical roster")
write_tsv(gse_meta, file.path(gse_dir, "SAMPLE_METADATA.tsv"))
write_tsv(gse_meta[, c("sample_id","patient_id","response_original","response_group","sample_timing","specimen_type")], file.path(gse_dir, "CLINICAL_RESPONSE.tsv"))
gse_detected <- genes %in% colnames(gse_norm$expr)
gse_zero <- setNames(rep(NA, length(genes)), genes); gse_zero[names(gse_norm$zero)] <- gse_norm$zero
gse_center <- setNames(rep(NA_real_, length(genes)), genes); gse_center[names(gse_norm$center)] <- gse_norm$center
gse_scale <- setNames(rep(NA_real_, length(genes)), genes); gse_scale[names(gse_norm$scale)] <- gse_norm$scale
write_tsv(data.frame(gene_symbol = genes, detected = gse_detected,
                     zero_variance = unname(gse_zero[genes]), mean_log2cpm = unname(gse_center[genes]),
                     sd_log2cpm = unname(gse_scale[genes]), stringsAsFactors = FALSE),
          file.path(public_root, "../03_FEATURE_COVERAGE/GSE126044_KPY222_COVERAGE.tsv"))
write_tsv(data.frame(sample_id = gse_meta$sample_id, patient_id = gse_meta$patient_id,
                     library_size = as.numeric(gse_norm$library_size), TMM_norm_factor = as.numeric(gse_norm$norm_factor)),
          file.path(gse_dir, "EXPRESSION_QC.tsv"))
write_tsv(data.frame(gene_symbol = names(gse_norm$center), center_log2cpm = as.numeric(gse_norm$center), scale_log2cpm = as.numeric(gse_norm$scale),
                     zero_sd_replaced_by_1 = as.logical(gse_norm$zero)),
          file.path(param_root, "GSE126044_COHORTWISE_ZSCORE_PARAMETERS.tsv"))
write_tsv(data.frame(patient_id = gse_meta$patient_id, sample_id = gse_meta$sample_id,
                     response_original = gse_meta$response_original, response_group = gse_meta$response_group,
                     gse_norm$expr, check.names = FALSE),
          file.path(raw_root, "GSE126044_KPY222_LOGCPM.tsv"))
gse_ready <- length(gse_norm$center) == 222L && all(genes %in% names(gse_norm$center)) && !any(gse_norm$zero)
if (gse_ready) {
  gse_z_ordered <- gse_norm$z[, genes, drop = FALSE]
  write_tsv(data.frame(patient_id = gse_meta$patient_id, sample_id = gse_meta$sample_id,
                       response_original = gse_meta$response_original, response_group = gse_meta$response_group,
                       gse_z_ordered, check.names = FALSE),
            file.path(raw_root, "GSE126044_KPY222_MODEL_INPUT.tsv"))
}

# PRJEB23709: official HGNC stable Ensembl-ID map; PRE-only for primary scoring.
prj_dir <- file.path(public_root, "PRJEB23709")
counts_file <- file.path(prj_dir, "PD1-IPIPD1_counts.txt")
norm_file <- file.path(prj_dir, "cancercell_normalized_counts_genenames.txt")
ena_file <- file.path(prj_dir, "ENA_PRJEB23709_SAMPLE_MANIFEST.tsv")
prj_raw <- read_tsv(counts_file)
prj_ids <- as.character(prj_raw$ID)
prj_map <- read_tsv(file.path(out_root, "03_FEATURE_COVERAGE/PRJEB23709_222_SYMBOL_SOURCE_MAPPING.tsv"))
prj_map$ensembl_key <- sub("\\.[0-9]+$", "", as.character(prj_map$ensembl_id))
raw_ensembl_key <- sub("\\.[0-9]+$", "", prj_ids)
prj_map <- prj_map[match(raw_ensembl_key, prj_map$ensembl_key), , drop = FALSE]
prj_map$ensembl_id_raw <- prj_ids[match(prj_map$ensembl_key, raw_ensembl_key)]
prj_map <- prj_map[!is.na(prj_map$ensembl_key), , drop = FALSE]
names(prj_map)[names(prj_map) == "model_feature"] <- "gene_symbol"
if (anyDuplicated(prj_ids)) stop("PRJEB23709 Ensembl gene identifiers are duplicated")
ena <- read_tsv(ena_file)
if (!all(c("sample_alias","run_accession","sample_accession","experiment_accession") %in% names(ena))) stop("ENA manifest lacks expected sample linkage columns")
if (anyDuplicated(ena$sample_alias) || nrow(ena) != 91L) stop("ENA metadata must contain 91 unique aliases")
aliases <- names(prj_raw)[-1L]
if (!setequal(aliases, ena$sample_alias)) stop("PRJEB23709 raw count columns do not match ENA sample_alias roster")
prj_meta <- read_tsv(file.path(prj_dir, "SAMPLE_METADATA.tsv"))
if (nrow(prj_meta) != 91L || anyDuplicated(prj_meta$sample_alias)) stop("PRJEB authoritative clinical/ENA sample roster is incomplete")
prj_meta <- prj_meta[match(aliases, prj_meta$sample_alias), , drop = FALSE]
if (anyNA(prj_meta$sample_alias)) stop("PRJEB expression columns do not map to the clinical sample roster")
if (!identical(as.character(prj_meta$sample_timing == "pre-treatment"), as.character(grepl("_PRE$", aliases)))) stop("PRJEB PRE/EDT timing does not match count-matrix aliases")
if (sum(prj_meta$sample_timing == "pre-treatment") != 73L ||
    sum(prj_meta$sample_timing == "pre-treatment" & !is.na(prj_meta$response_group) & prj_meta$response_group != "") != 73L) stop("PRJEB expected 73 response-mapped PRE samples")
write_tsv(prj_meta, file.path(prj_dir, "SAMPLE_METADATA.tsv"))
write_tsv(prj_meta[prj_meta$sample_timing == "pre-treatment", c("sample_id","patient_id","treatment","sample_timing","response_original","response_group")],
          file.path(prj_dir, "CLINICAL_RESPONSE.tsv"))
write_tsv(prj_map, file.path(public_root, "../03_FEATURE_COVERAGE/PRJEB23709_GENE_ID_MAPPING.tsv"))
write_tsv(data.frame(gene_symbol = genes, detected = genes %in% prj_map$gene_symbol,
                     zero_variance = NA, mean_log2cpm = NA, sd_log2cpm = NA, stringsAsFactors = FALSE),
          file.path(public_root, "../03_FEATURE_COVERAGE/PRJEB23709_KPY222_COVERAGE.tsv"))

# Normalize raw gene counts with TMM on the full Ensembl-level matrix. For fixed model genes,
# sum Ensembl rows mapping to the same symbol before logCPM, preserving the frozen gene list.
prj_counts_all <- as.matrix(prj_raw[, -1L, drop = FALSE])
storage.mode(prj_counts_all) <- "numeric"
if (any(!is.finite(prj_counts_all)) || any(prj_counts_all < 0) || any(abs(prj_counts_all-round(prj_counts_all)) > 1e-8)) stop("PRJEB23709 raw count matrix QC failed")
pre_idx <- which(grepl("_PRE$", aliases))
pre_aliases <- aliases[pre_idx]
prj_full <- prj_counts_all[, pre_idx, drop = FALSE]
# TMM factors use all Ensembl count rows from all 73 baseline libraries.
dge_full <- edgeR::DGEList(counts = prj_full)
dge_full <- edgeR::calcNormFactors(dge_full, method = "TMM")
model_rows <- match(prj_map$ensembl_key, raw_ensembl_key)
valid_model_rows <- !is.na(model_rows) & !is.na(prj_map$gene_symbol) & prj_map$gene_symbol %in% genes
if (anyDuplicated(model_rows[valid_model_rows])) stop("PRJEB HGNC map has duplicate Ensembl source rows")
agg_counts <- rowsum(prj_full[model_rows[valid_model_rows], , drop = FALSE],
                     group = as.character(prj_map$gene_symbol[valid_model_rows]), reorder = FALSE)
missing_genes <- setdiff(genes, rownames(agg_counts))
if (length(missing_genes)) {
  # Do not synthesize feature values; preserve the true coverage gap and stop before prediction.
  projection_status <- "BLOCKED_INCOMPLETE_222_FEATURE_COVERAGE"
  write_tsv(data.frame(missing_gene = missing_genes), file.path(public_root, "../03_FEATURE_COVERAGE/PRJEB23709_MISSING_222_GENES.tsv"))
} else projection_status <- "FULL_222_PRESENT"
# Apply normalization factors/library sizes estimated on the full gene-level matrix to the
# selected-symbol count matrix, then calculate log2-CPM.
prj_norm <- normalize_selected_counts(agg_counts,
  "Ensembl raw counts -> official HGNC stable-ID model-feature map; PRE-only all-gene TMM -> log2-CPM (prior.count=1) -> D2 cohort-wise z-score",
  "PRJEB23709", dge_full$samples$lib.size, dge_full$samples$norm.factors)
prj_expr <- prj_norm$expr
prj_z <- prj_norm$z
prj_center <- prj_norm$center
prj_scale <- prj_norm$scale
prj_zero <- prj_norm$zero
prj_baseline_meta <- prj_meta[match(pre_aliases, prj_meta$sample_alias), , drop = FALSE]
prj_detected <- genes %in% rownames(agg_counts)
prj_zero_full <- setNames(rep(NA, length(genes)), genes); prj_zero_full[names(prj_zero)] <- prj_zero
prj_center_full <- setNames(rep(NA_real_, length(genes)), genes); prj_center_full[names(prj_center)] <- prj_center
prj_scale_full <- setNames(rep(NA_real_, length(genes)), genes); prj_scale_full[names(prj_scale)] <- prj_scale
write_tsv(data.frame(gene_symbol = genes, detected = prj_detected,
                     zero_variance = unname(prj_zero_full[genes]), mean_log2cpm = unname(prj_center_full[genes]),
                     sd_log2cpm = unname(prj_scale_full[genes]), stringsAsFactors = FALSE),
          file.path(public_root, "../03_FEATURE_COVERAGE/PRJEB23709_KPY222_COVERAGE.tsv"))
write_tsv(data.frame(sample_id = prj_baseline_meta$sample_id, patient_id = prj_baseline_meta$patient_id,
                     library_size = as.numeric(dge_full$samples$lib.size), TMM_norm_factor = as.numeric(dge_full$samples$norm.factors)),
          file.path(prj_dir, "EXPRESSION_QC.tsv"))
write_tsv(data.frame(gene_symbol = names(prj_center), center_log2cpm = as.numeric(prj_center), scale_log2cpm = as.numeric(prj_scale),
                     zero_sd_replaced_by_1 = as.logical(prj_zero)),
          file.path(param_root, "PRJEB23709_COHORTWISE_ZSCORE_PARAMETERS.tsv"))
write_tsv(data.frame(patient_id = prj_baseline_meta$patient_id, sample_id = prj_baseline_meta$sample_id,
                     response_original = prj_baseline_meta$response_original, response_group = prj_baseline_meta$response_group,
                     treatment = prj_baseline_meta$treatment, prj_expr, check.names = FALSE),
          file.path(raw_root, "PRJEB23709_KPY222_LOGCPM.tsv"))
if (projection_status == "FULL_222_PRESENT" && length(prj_center) == 222L && !any(prj_zero)) {
  write_tsv(data.frame(patient_id = prj_baseline_meta$patient_id, sample_id = prj_baseline_meta$sample_id,
                       treatment = prj_baseline_meta$treatment, sample_timing = prj_baseline_meta$sample_timing,
                       response_original = prj_baseline_meta$response_original, response_group = prj_baseline_meta$response_group,
                       prj_z[, genes, drop = FALSE], check.names = FALSE),
            file.path(raw_root, "PRJEB23709_KPY222_MODEL_INPUT.tsv"))
}
write_tsv(data.frame(
  cohort = c("GSE126044","PRJEB23709"),
  n_raw_sample_columns = c(ncol(gse_raw_counts), ncol(prj_counts_all)),
  n_baseline_samples = c(nrow(gse_meta), length(pre_idx)),
  n_baseline_unique_patient_tokens = c(length(unique(gse_meta$patient_id)), length(unique(prj_meta$patient_id[prj_meta$sample_timing == "pre-treatment"]))),
  raw_gene_rows = c(nrow(gse_all_gene_counts), nrow(prj_counts_all)),
  mapped_model_features = c(sum(genes %in% colnames(gse_norm$expr)), sum(genes %in% rownames(agg_counts))),
  model_features_required = 222L,
  zero_variance_features = c(sum(gse_norm$zero), sum(prj_zero)),
  expression_transformation = c(gse_norm$method, "Ensembl raw counts -> current HGNC stable Ensembl-ID map only (unmatched ID-only alias candidates excluded; no symbol-alias fallback); all-gene TMM; symbol-aggregated Kpy genes; log2-CPM prior.count=1 -> D2 cohort-wise z-score"),
  projection_feasibility = c(if (all(genes %in% colnames(gse_norm$expr)) && !any(gse_norm$zero)) "FULL_222_PRESENT" else "BLOCKED_INCOMPLETE_OR_CONSTANT_FEATURES",
                             if (projection_status == "FULL_222_PRESENT" && !any(prj_zero)) "FULL_222_PRESENT" else projection_status),
  stringsAsFactors = FALSE
), file.path(public_root, "../03_FEATURE_COVERAGE/PROJECTION_FEASIBILITY.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out_root, "07_CODE/sessionInfo_harmonization.txt"))
message("Expression harmonization and unsupervised feature coverage complete; no RSF projection or response testing performed.")

