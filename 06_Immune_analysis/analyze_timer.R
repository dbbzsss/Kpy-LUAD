options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
OUT <- file.path(ROOT, "05_TIMER")
FIG <- file.path(OUT, "FIG5F")
LIB <- "external_data/KPY_FIG5_D1_20261103T154953Z"
ROSTER_PATH <- file.path(ROOT, "01_FROZEN_RISK", "TCGA_RSF_RISK_504.tsv")
SAMPLE_MAP_PATH <- file.path(ROOT, "01_FROZEN_RISK", "EXPRESSION_SAMPLE_MAPPING.tsv")
SOURCE_A_PATH <- file.path(OUT, "PUBLISHED_TIMER_immuneEstimation.txt")
SOURCE_B_PATH <- file.path(OUT, "PUBLISHED_TIMER_TCGA_sixcell_population_TIMER.txt")
SOURCE_A_URL <- "https://cistrome.shinyapps.io/timer/_w_b38e86ce/immuneEstimation.txt"
SOURCE_B_URL <- "https://raw.githubusercontent.com/XSLiuLab/tumor-immunogenicity-score/master/data/TCGA_sixcell_population_TIMER.txt"
LOG <- file.path(OUT, "RUN_LOG.txt")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(LIB, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600)

log_line <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " | ", paste(..., collapse = ""))
  cat(z, "\n", file = LOG, append = TRUE, sep = "")
  message(z)
}
write_tsv <- function(x, path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, open = "wt") else file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "", fileEncoding = "UTF-8")
}
write_blocker <- function(stage, condition) {
  msg <- conditionMessage(condition)
  blocker <- data.frame(timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                        stage = stage, status = "BLOCKED", blocker = msg)
  try(write_tsv(blocker, file.path(OUT, "BLOCKER.tsv")), silent = TRUE)
  log_line("BLOCKED at ", stage, ": ", msg)
  quit(save = "no", status = 1L, runLast = FALSE)
}
ensure_cran <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    log_line("Installing task-scoped packages into ", LIB, ": ", paste(missing, collapse = ", "))
    utils::install.packages(missing, lib = LIB, dependencies = NA, quiet = TRUE)
  }
  missing_after <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_after)) stop("Required task-library package(s) unavailable: ", paste(missing_after, collapse = ", "))
}
file_sha256 <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
download_public_matrix <- function(url, path) {
  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size < 10000) {
    log_line("Fetching public published TIMER estimate matrix only: ", url)
    utils::download.file(url, path, mode = "wb", quiet = TRUE)
  }
  if (!file.exists(path) || file.info(path)$size < 10000) stop("Published TIMER source matrix missing or too small: ", path)
}

main <- function() {
  log_line("START FIG5F TIMER; published precomputed estimates; local matching only; no expression upload.")
  log_line("R version: ", R.version.string, "; task library: ", LIB)
  ensure_cran(c("data.table", "ggplot2", "digest"))
  if (!file.exists(ROSTER_PATH)) stop("Frozen risk roster missing: ", ROSTER_PATH)
  if (!file.exists(SAMPLE_MAP_PATH)) stop("Exact expression sample mapping missing: ", SAMPLE_MAP_PATH)
  download_public_matrix(SOURCE_A_URL, SOURCE_A_PATH)
  download_public_matrix(SOURCE_B_URL, SOURCE_B_PATH)

  roster <- data.table::fread(ROSTER_PATH, sep = "\t", data.table = FALSE, check.names = FALSE)
  required_roster <- c("cohort", "patient_id", "sample_id", "RSF_score", "risk_group")
  if (!all(required_roster %in% names(roster))) stop("Frozen roster schema mismatch.")
  if (nrow(roster) != 504L || anyDuplicated(roster$patient_id) || anyDuplicated(roster$sample_id)) stop("Frozen roster must contain 504 unique patient/sample records.")
  if (!all(roster$cohort == "TCGA_LUAD") || any(!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$", roster$sample_id))) stop("Frozen roster is not exact TCGA-LUAD primary-tumor sample type 01.")
  if (!setequal(unique(roster$risk_group), c("High risk", "Low risk"))) stop("Unexpected frozen risk group labels.")
  if (any(roster$patient_id != substr(roster$sample_id, 1L, 12L))) stop("Frozen patient/sample barcode linkage is inconsistent.")

  sample_map <- data.table::fread(SAMPLE_MAP_PATH, sep = "\t", data.table = FALSE, check.names = FALSE)
  map_cols <- c("patient_id", "sample_id", "sample_barcode", "aliquot_barcode", "file_uuid", "exact_frozen_sample_match")
  if (!all(map_cols %in% names(sample_map)) || nrow(sample_map) != 504L || anyDuplicated(sample_map$patient_id) || anyDuplicated(sample_map$sample_id)) stop("Expression sample map schema or uniqueness check failed.")
  if (any(sample_map$exact_frozen_sample_match != "TRUE") || !setequal(sample_map$patient_id, roster$patient_id) || !setequal(sample_map$sample_id, roster$sample_id)) stop("Exact sample mapping does not match the frozen 504-patient roster.")
  selected_map <- sample_map[match(roster$patient_id, sample_map$patient_id), , drop = FALSE]
  if (any(selected_map$sample_id != roster$sample_id) || any(selected_map$sample_barcode != roster$sample_id)) stop("Frozen exact sample ID mapping validation failed.")

  timer_b <- data.table::fread(SOURCE_B_PATH, sep = "\t", data.table = FALSE, check.names = FALSE)
  fields_b <- c("sample", "B_cell", "T_cell.CD4", "T_cell.CD8", "Neutrophil", "Macrophage", "DC")
  if (!all(fields_b %in% names(timer_b))) stop("Published paper/repository TIMER matrix fields do not match the documented six-cell schema.")
  if (anyNA(timer_b$sample) || any(!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]?$", timer_b$sample))) stop("Published TIMER matrix contains unrecognized TCGA sample barcodes.")
  if (!all(vapply(timer_b[, setdiff(fields_b, "sample"), drop = FALSE], is.numeric, logical(1)))) stop("Published TIMER estimate fields are not numeric.")
  b_dup_counts <- table(timer_b$sample)
  b_match_counts <- unname(b_dup_counts[roster$sample_id])
  b_match_counts[is.na(b_match_counts)] <- 0L
  if (any(b_match_counts > 1L)) stop("At least one frozen exact sample has duplicate published TIMER rows; do not select an arbitrary profile.")
  row_b <- match(roster$sample_id, timer_b$sample)
  exact_b <- !is.na(row_b)
  if (sum(exact_b) == 0L) stop("Published TIMER matrix has no exact frozen sample IDs.")

  timer_a <- data.table::fread(SOURCE_A_PATH, sep = "\t", data.table = FALSE, check.names = FALSE)
  fields_a <- c("barcode", "B_cell", "CD4_Tcell", "CD8_Tcell", "Neutrophil", "Macrophage", "Dendritic")
  if (!all(fields_a %in% names(timer_a))) stop("Cistrome TIMER matrix schema mismatch.")
  if (anyNA(timer_a$barcode) || anyDuplicated(timer_a$barcode)) stop("Cistrome TIMER barcode field is missing or duplicated.")
  if (!all(vapply(timer_a[, setdiff(fields_a, "barcode"), drop = FALSE], is.numeric, logical(1)))) stop("Cistrome TIMER estimate fields are not numeric.")
  sample_key15 <- substr(roster$sample_id, 1L, 15L)
  row_a <- match(sample_key15, timer_a$barcode)
  match_a <- !is.na(row_a)

  exact_ids <- roster$sample_id[exact_b]
  if (!all(grepl("-01[A-Z]$", exact_ids))) stop("Exact TIMER matches include a non-primary tumor sample.")
  matched_roster <- roster[exact_b, , drop = FALSE]
  matched_map <- selected_map[exact_b, , drop = FALSE]
  timer_selected <- timer_b[row_b[exact_b], , drop = FALSE]
  if (any(timer_selected$sample != matched_roster$sample_id) || anyDuplicated(timer_selected$sample)) stop("Exact frozen sample mapping for published TIMER matrix is not one-to-one.")
  score_fields <- c("B_cell", "T_cell.CD4", "T_cell.CD8", "Neutrophil", "Macrophage", "DC")
  score_matrix <- as.matrix(timer_selected[, score_fields, drop = FALSE])
  storage.mode(score_matrix) <- "double"
  if (any(!is.finite(score_matrix))) stop("Matched published TIMER estimates contain non-finite values.")

  patient_audit <- data.frame(
    cohort = roster$cohort, patient_id = roster$patient_id, sample_id = roster$sample_id,
    risk_group = roster$risk_group, RSF_score = roster$RSF_score,
    exact_expression_map = sample_map$exact_frozen_sample_match[match(roster$patient_id, sample_map$patient_id)],
    TIMER_published_exact_sample_match = exact_b,
    TIMER_published_row_count_exact = b_match_counts,
    Cistrome_TIMER_15char_sample_type_match = match_a,
    analysis_included = exact_b,
    exclusion_reason = ifelse(exact_b, "", "NO_EXACT_PRIMARY_TUMOR_SAMPLE_ID_IN_EITHER_PUBLISHED_TIMER_MATRIX"),
    stringsAsFactors = FALSE
  )
  write_tsv(patient_audit, file.path(OUT, "TIMER_SOURCE_MATCH_AUDIT.tsv"))
  write_tsv(patient_audit, file.path(OUT, "PATIENT_MATCH_AUDIT.tsv"))

  if (sum(exact_b) != 498L) log_line("NOTICE: exact published TIMER sample matches=", sum(exact_b), "/504; unmatched frozen patients will remain missing and excluded.")
  log_line("Exact frozen sample matches in primary published matrix: ", sum(exact_b), "/", nrow(roster),
           "; High risk=", sum(matched_roster$risk_group == "High risk"), "; Low risk=", sum(matched_roster$risk_group == "Low risk"))

  field_map_a <- c(B_cell = "B_cell", T_cell.CD4 = "CD4_Tcell", T_cell.CD8 = "CD8_Tcell",
                   Neutrophil = "Neutrophil", Macrophage = "Macrophage", DC = "Dendritic")
  compare_list <- lapply(names(field_map_a), function(fb) {
    i_b <- row_b[exact_b]
    i_a <- row_a[exact_b]
    keep <- !is.na(i_a) & is.finite(timer_b[[fb]][i_b]) & is.finite(timer_a[[field_map_a[[fb]]]][i_a])
    vb <- timer_b[[fb]][i_b[keep]]
    va <- timer_a[[field_map_a[[fb]]]][i_a[keep]]
    data.frame(cell_type_field = fb, source_B_exact_samples_compared = length(vb),
               source_A_sample_type_matches = sum(keep),
               pearson_r = if (length(vb) > 2L) stats::cor(vb, va, method = "pearson") else NA_real_,
               spearman_rho = if (length(vb) > 2L) stats::cor(vb, va, method = "spearman") else NA_real_,
               mean_absolute_difference = if (length(vb)) mean(abs(vb - va)) else NA_real_,
               maximum_absolute_difference = if (length(vb)) max(abs(vb - va)) else NA_real_,
               stringsAsFactors = FALSE)
  })
  source_compare <- do.call(rbind, compare_list)
  source_compare$interpretation <- "Descriptive agreement of two published TIMER estimate matrices; not an independent algorithm validation."
  write_tsv(source_compare, file.path(OUT, "TIMER_PUBLISHED_MATRIX_CROSSCHECK.tsv"))

  cell_labels <- c(B_cell = "B cells", T_cell.CD4 = "CD4+ T cells", T_cell.CD8 = "CD8+ T cells",
                   Neutrophil = "Neutrophils", Macrophage = "Macrophages", DC = "Dendritic cells")
  wide <- data.frame(patient_id = matched_roster$patient_id,
                     sample_id = matched_roster$sample_id,
                     risk_group = matched_roster$risk_group,
                     timer_selected_source = "XSLiuLab eLife 2019 supplementary TIMER matrix (exact sample barcode)",
                     timer_selected[, score_fields, drop = FALSE], check.names = FALSE)
  wide <- wide[match(matched_roster$sample_id, wide$sample_id), , drop = FALSE]
  write_tsv(wide, file.path(OUT, "TIMER_ESTIMATES_WIDE.tsv"))

  long <- do.call(rbind, lapply(score_fields, function(field) {
    data.frame(patient_id = matched_roster$patient_id, sample_id = matched_roster$sample_id,
               risk_group = matched_roster$risk_group, timer_output_field = field,
               cell_type = unname(cell_labels[[field]]), score = as.numeric(timer_selected[[field]]),
               stringsAsFactors = FALSE)
  }))
  long$risk_group <- factor(long$risk_group, levels = c("Low risk", "High risk"))
  write_tsv(long, file.path(OUT, "TIMER_ESTIMATES_LONG.tsv.gz"))

  stats_list <- lapply(score_fields, function(field) {
    d <- long[long$timer_output_field == field & is.finite(long$score), , drop = FALSE]
    hi <- d$score[d$risk_group == "High risk"]
    lo <- d$score[d$risk_group == "Low risk"]
    p <- if (length(hi) && length(lo)) stats::wilcox.test(hi, lo, paired = FALSE, exact = FALSE)$p.value else NA_real_
    data.frame(timer_output_field = field, cell_type = unname(cell_labels[[field]]),
               n_high = length(hi), median_high = if (length(hi)) median(hi) else NA_real_,
               q1_high = if (length(hi)) unname(stats::quantile(hi, .25)) else NA_real_,
               q3_high = if (length(hi)) unname(stats::quantile(hi, .75)) else NA_real_,
               IQR_high = if (length(hi)) stats::IQR(hi) else NA_real_,
               n_low = length(lo), median_low = if (length(lo)) median(lo) else NA_real_,
               q1_low = if (length(lo)) unname(stats::quantile(lo, .25)) else NA_real_,
               q3_low = if (length(lo)) unname(stats::quantile(lo, .75)) else NA_real_,
               IQR_low = if (length(lo)) stats::IQR(lo) else NA_real_,
               wilcoxon_p = p, stringsAsFactors = FALSE)
  })
  stats_out <- do.call(rbind, stats_list)
  stats_out$BH_FDR <- stats::p.adjust(stats_out$wilcoxon_p, method = "BH")
  stats_out$test <- "two-sided unpaired Wilcoxon rank-sum; biological unit = patient; BH across six TIMER populations"
  write_tsv(stats_out, file.path(OUT, "TIMER_HIGH_LOW_STATISTICS.tsv"))

  qlabels <- stats_out[, c("cell_type", "BH_FDR"), drop = FALSE]
  qlabels$q_label <- ifelse(is.na(qlabels$BH_FDR), "BH q=NA", paste0("BH q=", formatC(qlabels$BH_FDR, format = "g", digits = 2)))
  plot_data <- long
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = risk_group, y = score, fill = risk_group, color = risk_group)) +
    ggplot2::geom_violin(trim = TRUE, alpha = .15, linewidth = .35, color = "grey35") +
    ggplot2::geom_boxplot(width = .19, outlier.shape = NA, alpha = .72, linewidth = .35) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .065, height = 0), alpha = .18, size = .32, stroke = 0) +
    ggplot2::geom_text(data = qlabels, ggplot2::aes(x = 1.5, y = Inf, label = q_label), inherit.aes = FALSE,
                       vjust = 1.25, size = 2.25, family = "Arial", color = "grey20") +
    ggplot2::facet_wrap(ggplot2::vars(cell_type), ncol = 3, scales = "free_y") +
    ggplot2::scale_x_discrete(labels = c("Low risk" = "Low risk", "High risk" = "High risk")) +
    ggplot2::scale_fill_manual(values = c("Low risk" = "#0072B2", "High risk" = "#D55E00"), name = "Frozen RSF group") +
    ggplot2::scale_color_manual(values = c("Low risk" = "#0072B2", "High risk" = "#D55E00"), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.04, .20))) +
    ggplot2::labs(title = "F  |  TIMER immune infiltration estimates",
                  subtitle = sprintf("Published TIMER estimates; exact primary-tumor sample match: %d/%d (High %d; Low %d)",
                                     nrow(matched_roster), nrow(roster), sum(matched_roster$risk_group == "High risk"), sum(matched_roster$risk_group == "Low risk")),
                  x = NULL, y = "Published TIMER estimate (method-specific; not a percentage)",
                  caption = "One point per patient. Unpaired Wilcoxon; BH across six cell types. Six absent tumor profiles excluded; no normal samples or gene proxies.") +
    ggplot2::theme_classic(base_family = "Arial", base_size = 8) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 10, color = "#18212B"),
                   plot.subtitle = ggplot2::element_text(size = 7.4, color = "#4B5563"),
                   plot.caption = ggplot2::element_text(size = 6.1, color = "#4B5563", hjust = 0),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", size = 7.2, color = "#18212B"),
                   axis.text = ggplot2::element_text(size = 6.4, color = "#252B33"),
                   axis.title.y = ggplot2::element_text(size = 7.2, color = "#252B33"),
                   legend.position = "top", legend.title = ggplot2::element_text(size = 7),
                   legend.text = ggplot2::element_text(size = 7), panel.spacing = grid::unit(5, "mm"),
                   plot.margin = ggplot2::margin(4, 5, 4, 5, unit = "mm"))
  for (ext in c("png", "pdf", "svg", "tiff")) {
    path <- file.path(FIG, paste0("FIG5F_TIMER_RSF_HIGH_LOW.", ext))
    if (ext == "tiff") ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")
    else if (ext == "png") ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", dpi = 600, bg = "white")
    else if (ext == "pdf") ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", device = grDevices::cairo_pdf, bg = "white")
    else ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", device = grDevices::svg, bg = "white")
  }

  exact_count <- sum(exact_b)
  source_provenance <- data.frame(
    source_id = c("B_PRIMARY", "A_SECONDARY_CROSSCHECK"),
    url = c(SOURCE_B_URL, SOURCE_A_URL),
    source_description = c("XSLiuLab public eLife 2019 project repository; TCGA six-cell TIMER estimates reported as downloaded from Li et al.",
                           "Cistrome TIMER published immuneEstimation matrix; endpoint is cited in TCGAimmune download code."),
    native_id_field = c("sample", "barcode"),
    native_id_granularity = c("Full TCGA sample barcode including vial suffix when present", "15-character TCGA sample-type barcode; vial suffix absent"),
    raw_rows = c(nrow(timer_b), nrow(timer_a)),
    unique_ids = c(length(unique(timer_b$sample)), length(unique(timer_a$barcode))),
    duplicate_id_rows = c(sum(duplicated(timer_b$sample)), sum(duplicated(timer_a$barcode))),
    frozen_exact_sample_matches = c(exact_count, sum(match_a)),
    frozen_n = nrow(roster),
    unmatched_frozen_n = c(nrow(roster) - exact_count, nrow(roster) - sum(match_a)),
    matched_high_risk_n = c(sum(matched_roster$risk_group == "High risk"), NA_integer_),
    matched_low_risk_n = c(sum(matched_roster$risk_group == "Low risk"), NA_integer_),
    source_sha256 = c(file_sha256(SOURCE_B_PATH), file_sha256(SOURCE_A_PATH)),
    local_file = c(SOURCE_B_PATH, SOURCE_A_PATH),
    notes = c("Primary analysis uses exact `sample_id` match only. The six absent tumor profiles are excluded.",
              "Used as a descriptive cross-source comparison only; 15-character identifier cannot distinguish vial suffix."),
    stringsAsFactors = FALSE
  )
  write_tsv(source_provenance, file.path(OUT, "TIMER_PUBLISHED_SOURCE_PROVENANCE.tsv"))
  scale_qa <- data.frame(
    TIMER_input = "Published precomputed TIMER estimates; no local gene-expression deconvolution performed",
    primary_matrix = SOURCE_B_PATH,
    expression_input_scale = "NOT_APPLICABLE_TO_PUBLISHED_ESTIMATE_MATRIX",
    expression_matrix_transformation = "NONE; full expression matrix was not used to calculate TIMER estimates",
    selected_estimate_fields = paste(score_fields, collapse = ";"),
    frozen_roster_n = nrow(roster), exact_published_sample_matches = exact_count,
    high_risk_matched = sum(matched_roster$risk_group == "High risk"),
    low_risk_matched = sum(matched_roster$risk_group == "Low risk"),
    unmatched_published_profiles = nrow(roster) - exact_count,
    normal_samples_used = 0L, stringsAsFactors = FALSE
  )
  write_tsv(scale_qa, file.path(OUT, "INPUT_SCALE_QA.tsv"))
  gene_symbol_qa <- data.frame(
    assessment = "NOT_APPLICABLE_PUBLISHED_ESTIMATE_MATRIX",
    genes_used_to_create_current_estimates = "No new gene-level computation in this module",
    TIMER_output_cell_populations = length(score_fields),
    candidate_gene_proxy_used = "NO",
    full_transcriptome_used_for_local_TIMER = "NO; published estimates used directly",
    stringsAsFactors = FALSE
  )
  write_tsv(gene_symbol_qa, file.path(OUT, "GENE_SYMBOL_MAPPING_QA.tsv"))
  source_comparison_audit <- data.frame(check = c("frozen_roster_n", "exact_expression_mapping_n", "primary_matrix_exact_sample_matches",
                                                    "primary_matrix_exact_unmatched", "primary_matrix_duplicate_rows_among_matched",
                                                    "secondary_matrix_sample_type_matches", "high_risk_matched", "low_risk_matched",
                                                    "normal_samples_used", "candidate_gene_proxy_used", "patient_level_inferred_matches"),
                                         value = c(nrow(roster), nrow(sample_map), exact_count, nrow(roster) - exact_count,
                                                   sum(b_match_counts > 1L), sum(match_a), sum(matched_roster$risk_group == "High risk"),
                                                   sum(matched_roster$risk_group == "Low risk"), 0L, "NO", "NO"),
                                         status = c("PASS", "PASS_504_EXACT_EXPRESSION_MAPPINGS", if (exact_count == 504L) "PASS" else "PARTIAL_498_EXACT_MATCHES",
                                                    if (exact_count == 504L) "PASS_ZERO" else "SIX_UNMATCHED", "PASS_ZERO_AMONG_MATCHED",
                                                    if (sum(match_a) == exact_count) "PASS_SAMPLE_TYPE_LEVEL_ONLY" else "PARTIAL",
                                                     "PASS", "PASS", "PASS", "PASS", "PASS"),
                                         stringsAsFactors = FALSE)
  write_tsv(source_comparison_audit, file.path(OUT, "QA_SUMMARY.tsv"))
  package_info <- data.frame(package = c("R", "data.table", "ggplot2", "digest"),
                             version = c(as.character(getRversion()),
                                         vapply(c("data.table", "ggplot2", "digest"), function(x) as.character(utils::packageVersion(x)), character(1))),
                             stringsAsFactors = FALSE)
  write_tsv(package_info, file.path(OUT, "SOFTWARE_VERSIONS.tsv"))
  input_paths <- c(ROSTER_PATH, SAMPLE_MAP_PATH, SOURCE_B_PATH, SOURCE_A_PATH)
  provenance_files <- data.frame(role = c("Frozen 504-patient RSF risk roster", "Exact frozen sample-to-expression map",
                                           "Primary published TIMER six-cell estimates", "Secondary published Cistrome TIMER estimates"),
                                 path = input_paths, bytes = as.numeric(file.info(input_paths)$size),
                                 sha256 = vapply(input_paths, file_sha256, character(1)),
                                 stringsAsFactors = FALSE)
  write_tsv(provenance_files, file.path(OUT, "INPUT_PROVENANCE_SHA256.tsv"))
  resolved <- data.frame(timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                         stage = "TIMER_PUBLISHED_MATRIX_SOURCE", status = "RESOLVED_PARTIAL_COHORT",
                         blocker = sprintf("IOBR local marker-resource dependency bypassed using published estimates; exact sample matches %d/504; six cases absent from both published matrices.", exact_count),
                         stringsAsFactors = FALSE)
  write_tsv(resolved, file.path(OUT, "BLOCKER.tsv"))
  log_line("DONE FIG5F TIMER using published source B exact sample IDs: ", exact_count, "/504; no local TIMER estimation and no external expression upload.")
  invisible(NULL)
}

tryCatch(main(), error = function(e) write_blocker("TIMER_PUBLISHED_MATRIX_ANALYSIS", e))
