options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
OUT <- file.path(ROOT, "06_MCPCOUNTER")
FIG <- file.path(OUT, "FIG5G")
LIB <- "external_data/KPY_FIG5_D1_20261103T154953Z"
ROSTER_PATH <- file.path(ROOT, "01_FROZEN_RISK", "TCGA_RSF_RISK_504.tsv")
EXPR_PATH <- Sys.getenv("KPY_FIG5_EXPR_PATH", unset = "external_data/KPY_FIG5_D1_SCRATCH_20261103T154953Z/PATIENT_DETERMINISTIC_LOG2TPM.parquet")
SAMPLE_MAP_PATH <- file.path(ROOT, "01_FROZEN_RISK", "EXPRESSION_SAMPLE_MAPPING.tsv")
GENES_URL_BASE <- "https://raw.githubusercontent.com/ebecht/MCPcounter"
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
  if (inherits(path, "connection")) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = TRUE, na = "")
  } else {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = TRUE, na = "", fileEncoding = "UTF-8")
  }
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
    log_line("Installing task-scoped CRAN packages into ", LIB, ": ", paste(missing, collapse = ", "))
    utils::install.packages(missing, lib = LIB, dependencies = NA, quiet = TRUE)
  }
  missing_after <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_after)) stop("Required package(s) unavailable after task-library install: ", paste(missing_after, collapse = ", "))
}
install_mcp_method <- function() {
  if (!requireNamespace("MCPcounter", quietly = TRUE) || is.null(utils::packageDescription("MCPcounter")$RemoteSha)) {
    log_line("Installing original MCPcounter R source and required dependencies only into task library.")
    remotes::install_github("ebecht/MCPcounter", ref = "master", subdir = "Source", lib = LIB,
                            dependencies = NA, upgrade = "never", quiet = TRUE, force = TRUE)
  }
  if (!requireNamespace("MCPcounter", quietly = TRUE)) stop("Official MCPcounter R package is unavailable in task library.")
  package_desc <- utils::packageDescription("MCPcounter")
  if (is.null(package_desc$RemoteSha)) stop("MCPcounter installed package lacks GitHub RemoteSha; cannot lock original signature provenance.")
}
file_sha256 <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) return(digest::digest(file = path, algo = "sha256", serialize = FALSE))
  NA_character_
}

main <- function() {
  log_line("START KPY FIG5-D1 Figure 5G MCP-counter; original R implementation; no external expression upload.")
  log_line("R version: ", R.version.string, "; task library: ", LIB)
  if (identical(Sys.getenv("KPY_FIG5_INSTALL_ONLY"), "1")) {
    ensure_cran(c("data.table", "ggplot2", "remotes", "digest", "arrow"))
    install_mcp_method()
    log_line("INSTALL_ONLY_COMPLETE: official MCP-counter software ready in task-scoped library; no expression was read or analyzed.")
    quit(save = "no", status = 0L, runLast = FALSE)
  }
  if (!file.exists(ROSTER_PATH)) stop("Frozen risk roster missing: ", ROSTER_PATH)
  if (!nzchar(EXPR_PATH)) stop("Exact-sample expression matrix path not set; provide the verified main-thread GDC log2(TPM+1) matrix.")
  if (!file.exists(EXPR_PATH)) stop("Exact-sample expression matrix missing: ", EXPR_PATH)
  if (!file.exists(SAMPLE_MAP_PATH)) stop("Exact expression-to-frozen-sample mapping file missing: ", SAMPLE_MAP_PATH)
  ensure_cran(c("data.table", "ggplot2", "remotes", "digest", "arrow"))
  install_mcp_method()
  package_desc <- utils::packageDescription("MCPcounter")
  remote_sha <- if (!is.null(package_desc$RemoteSha)) package_desc$RemoteSha else "NOT_RECORDED"
  if (remote_sha == "NOT_RECORDED") stop("MCPcounter installed package lacks GitHub RemoteSha; cannot lock original signature provenance.")

  roster <- data.table::fread(ROSTER_PATH, sep = "\t", data.table = FALSE, check.names = FALSE)
  need <- c("cohort", "patient_id", "sample_id", "RSF_score", "risk_group")
  if (!all(need %in% names(roster))) stop("Frozen roster schema mismatch; required fields: ", paste(need, collapse = ", "))
  if (nrow(roster) != 504L || anyDuplicated(roster$patient_id) || anyDuplicated(roster$sample_id)) stop("Frozen risk roster must contain 504 unique patients and samples.")
  if (!all(roster$cohort == "TCGA_LUAD") || !all(grepl("-01[A-Z]$", roster$sample_id))) stop("Roster cohort/sample type is not TCGA-LUAD primary tumor type 01.")
  if (!setequal(unique(roster$risk_group), c("High risk", "Low risk"))) stop("Unexpected frozen risk-group labels.")

  mapping <- data.table::fread(SAMPLE_MAP_PATH, sep = "\t", data.table = FALSE, check.names = FALSE)
  map_need <- c("patient_id", "sample_id", "sample_barcode", "aliquot_barcode", "file_uuid", "exact_frozen_sample_match")
  if (!all(map_need %in% names(mapping))) stop("Expression sample mapping schema mismatch.")
  if (nrow(mapping) != 504L || anyDuplicated(mapping$patient_id) || anyDuplicated(mapping$sample_id) || any(mapping$exact_frozen_sample_match != "TRUE")) stop("Sample mapping does not certify a unique exact match for every frozen case.")
  if (!setequal(mapping$patient_id, roster$patient_id) || !setequal(mapping$sample_id, roster$sample_id)) stop("Expression mapping and frozen risk roster are not identical 504-patient sets.")
  if (any(mapping$patient_id != substr(mapping$sample_id, 1L, 12L)) || any(mapping$sample_barcode != mapping$sample_id)) stop("Exact sample barcode to patient linkage failed.")

  log_line("Reading exact-sample gene-symbol parquet: ", EXPR_PATH)
  parquet <- as.data.frame(arrow::read_parquet(EXPR_PATH, as_data_frame = TRUE), check.names = FALSE)
  if (!"patient_id" %in% names(parquet)) stop("Parquet matrix has no patient_id field.")
  if (nrow(parquet) != 517L || anyDuplicated(parquet$patient_id)) stop("Expected 517 unique patient rows in deterministic full-expression parquet.")
  gene_cols <- setdiff(names(parquet), "patient_id")
  if (length(gene_cols) != 19936L || anyDuplicated(gene_cols)) stop("Expected 19,936 unique protein-coding gene-symbol columns.")
  row_idx <- match(roster$patient_id, parquet$patient_id)
  if (anyNA(row_idx)) stop("Parquet lacks one or more frozen-risk patient rows.")
  log_expr <- as.matrix(parquet[row_idx, gene_cols, drop = FALSE])
  storage.mode(log_expr) <- "double"
  selected_roster <- roster
  selected <- selected_roster$sample_id
  if (nrow(log_expr) != 504L || ncol(log_expr) != 19936L || any(!is.finite(log_expr)) || any(log_expr < 0)) stop("Invalid exact-sample log2(TPM+1) matrix dimensions or values.")
  rownames(log_expr) <- selected
  colnames(log_expr) <- gene_cols
  expr_symbol <- t(log_expr)
  rownames(expr_symbol) <- gene_cols
  colnames(expr_symbol) <- selected
  if (anyDuplicated(rownames(expr_symbol)) || anyDuplicated(colnames(expr_symbol))) stop("Gene-symbol or sample IDs are duplicated after exact mapping.")
  selected_map <- mapping[match(roster$patient_id, mapping$patient_id), , drop = FALSE]
  if (any(selected_map$sample_id != roster$sample_id)) stop("Frozen risk roster sample IDs differ from deterministic expression sample mapping.")
  match_audit <- cbind(roster, selected_map[, setdiff(names(selected_map), c("patient_id", "sample_id")), drop = FALSE],
                       source_matrix_match = TRUE, analysis_included = TRUE,
                       match_reason = "EXACT_D2_SAMPLE_ID; deterministic SC3B aliquot_barcode_then_file_uuid_tiebreak")
  write_tsv(match_audit, file.path(OUT, "PATIENT_MATCH_AUDIT.tsv"))
  scale_qc <- data.frame(input_file = EXPR_PATH, mapping_file = SAMPLE_MAP_PATH,
                         source_scale = "log2(TPM+1), GDC STAR-Counts-derived deterministic patient/sample matrix",
                         analysis_scale = "log2(TPM+1), supplied source scale retained for original MCP-counter signature averaging",
                         source_patient_rows = nrow(parquet), analyzed_patients = nrow(log_expr),
                         protein_coding_gene_symbol_columns = ncol(log_expr), duplicate_gene_symbols = 0L,
                         frozen_roster_n = nrow(roster), exact_sample_matches = 504L,
                         high_risk_matched = sum(selected_roster$risk_group == "High risk"),
                         low_risk_matched = sum(selected_roster$risk_group == "Low risk"),
                         selected_sample_type = "exact frozen D2 sample_id, TCGA sample type 01 (vial letters preserved)", normal_samples_used = 0L,
                         candidate_signature_substitution = "NO", min_log2_TPM_plus1 = min(log_expr),
                         median_log2_TPM_plus1 = median(log_expr), max_log2_TPM_plus1 = max(log_expr),
                         stringsAsFactors = FALSE)
  write_tsv(scale_qc, file.path(OUT, "INPUT_SCALE_QA.tsv"))
  mapping_qc <- data.frame(mapping_file = SAMPLE_MAP_PATH, roster_patients = nrow(roster),
                           exact_sample_id_matches = sum(selected_map$sample_id == roster$sample_id),
                           exact_sample_barcode_matches = sum(selected_map$sample_barcode == roster$sample_id),
                           unique_aliquot_barcode_n = length(unique(selected_map$aliquot_barcode)),
                           unique_file_uuid_n = length(unique(selected_map$file_uuid)),
                           duplicate_profiles_resolved_upstream = 11L,
                           tie_break_rule = "sample_barcode -> aliquot_barcode -> file_uuid lexical (frozen SC3B rule)",
                           gene_symbol_columns = ncol(expr_symbol), duplicate_gene_symbols = 0L,
                           stringsAsFactors = FALSE)
  write_tsv(mapping_qc, file.path(OUT, "GENE_SYMBOL_MAPPING_QA.tsv"))

  sig_file <- file.path(OUT, "MCPcounter_official_genes_signature.txt")
  sig_url <- paste0(GENES_URL_BASE, "/", remote_sha, "/Signatures/genes.txt")
  if (!file.exists(sig_file) || file.info(sig_file)$size == 0) {
    log_line("Downloading official MCP-counter signature table from commit ", remote_sha, " (download only; no sample data leave local system).")
    download.file(sig_url, destfile = sig_file, mode = "wb", quiet = TRUE)
  }
  if (!file.exists(sig_file) || file.info(sig_file)$size < 1000) stop("Official MCP-counter signature file missing/invalid at pinned commit: ", sig_url)
  signatures <- utils::read.delim(sig_file, header = TRUE, sep = "\t", check.names = FALSE,
                                  stringsAsFactors = FALSE, quote = "\"", comment.char = "")
  required_sig_cols <- c("Cell population", "HUGO symbols")
  if (!all(required_sig_cols %in% names(signatures))) stop("Official MCP-counter signature schema mismatch.")
  signatures[["HUGO symbols"]] <- trimws(as.character(signatures[["HUGO symbols"]]))
  signatures[["Cell population"]] <- trimws(as.character(signatures[["Cell population"]]))
  populations <- unique(signatures[["Cell population"]])
  if (length(populations) != 10L) stop("Expected all 10 official human MCP-counter populations; found ", length(populations), ".")
  signature_coverage <- do.call(rbind, lapply(populations, function(pop) {
    genes <- unique(signatures[signatures[["Cell population"]] == pop, "HUGO symbols"])
    genes <- genes[nzchar(genes)]
    hit <- genes %in% rownames(expr_symbol)
    data.frame(cell_population = pop, official_signature_genes = length(genes),
               genes_present = sum(hit), genes_missing = sum(!hit), coverage_fraction = mean(hit),
               missing_gene_symbols = paste(genes[!hit], collapse = ";"), stringsAsFactors = FALSE)
  }))
  write_tsv(signature_coverage, file.path(OUT, "MCP_SIGNATURE_COVERAGE.tsv"))
  if (any(signature_coverage$genes_present == 0L)) stop("At least one native MCP-counter population has zero signature overlap.")

  temp_root <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
  out_norm <- tolower(normalizePath(OUT, winslash = "/", mustWork = TRUE))
  if (!startsWith(tolower(temp_root), out_norm)) stop("R tempdir is outside the authorized 06_MCPCOUNTER path: ", temp_root)
  log_line("Running MCPcounter::MCPcounter.estimate on ", ncol(expr_symbol), " samples, ", nrow(expr_symbol), " protein-coding gene symbols; input scale=log2(TPM+1).")
  scores <- MCPcounter::MCPcounter.estimate(expression = expr_symbol, featuresType = "HUGO_symbols", genes = signatures)
  scores <- as.matrix(scores)
  if (nrow(scores) != 10L || !setequal(colnames(scores), selected)) stop("Native MCP-counter output does not contain all 10 populations and all matched samples.")
  if (anyDuplicated(rownames(scores)) || anyDuplicated(colnames(scores)) || any(!is.finite(scores))) stop("MCP-counter output has duplicate IDs or non-finite scores.")

  wide <- as.data.frame(t(scores), check.names = FALSE)
  wide$sample_id <- rownames(wide)
  wide$patient_id <- selected_roster$patient_id[match(wide$sample_id, selected_roster$sample_id)]
  wide$risk_group <- selected_roster$risk_group[match(wide$sample_id, selected_roster$sample_id)]
  wide <- wide[, c("patient_id", "sample_id", "risk_group", rownames(scores)), drop = FALSE]
  if (anyNA(wide$patient_id)) stop("MCP-counter sample-to-patient merge incomplete.")
  write_tsv(wide, file.path(OUT, "MCPCOUNTER_ESTIMATES_WIDE.tsv"))

  long <- do.call(rbind, lapply(rownames(scores), function(pop) data.frame(
    patient_id = wide$patient_id, sample_id = wide$sample_id, risk_group = wide$risk_group,
    cell_type = pop, score = as.numeric(scores[pop, wide$sample_id]), stringsAsFactors = FALSE)))
  long$risk_group <- factor(long$risk_group, levels = c("Low risk", "High risk"))
  write_tsv(long, file.path(OUT, "MCPCOUNTER_ESTIMATES_LONG.tsv.gz"))

  stats_list <- lapply(rownames(scores), function(pop) {
    d <- long[long$cell_type == pop & is.finite(long$score), , drop = FALSE]
    hi <- d$score[d$risk_group == "High risk"]
    lo <- d$score[d$risk_group == "Low risk"]
    p <- if (length(hi) && length(lo)) stats::wilcox.test(hi, lo, paired = FALSE, exact = FALSE)$p.value else NA_real_
    data.frame(cell_type = pop, n_high = length(hi), n_low = length(lo),
               median_high = if (length(hi)) median(hi) else NA_real_, q1_high = if (length(hi)) unname(quantile(hi, .25)) else NA_real_,
               q3_high = if (length(hi)) unname(quantile(hi, .75)) else NA_real_, IQR_high = if (length(hi)) IQR(hi) else NA_real_,
               median_low = if (length(lo)) median(lo) else NA_real_, q1_low = if (length(lo)) unname(quantile(lo, .25)) else NA_real_,
               q3_low = if (length(lo)) unname(quantile(lo, .75)) else NA_real_, IQR_low = if (length(lo)) IQR(lo) else NA_real_,
               wilcoxon_p = p, stringsAsFactors = FALSE)
  })
  stats_out <- do.call(rbind, stats_list)
  stats_out$BH_FDR <- stats::p.adjust(stats_out$wilcoxon_p, method = "BH")
  stats_out$test <- "two-sided unpaired Wilcoxon rank-sum; biological unit = patient"
  write_tsv(stats_out, file.path(OUT, "MCPCOUNTER_HIGH_LOW_STATISTICS.tsv"))

  qlabels <- stats_out[, c("cell_type", "BH_FDR"), drop = FALSE]
  qlabels$q_label <- ifelse(is.na(qlabels$BH_FDR), "BH q=NA", paste0("BH q=", formatC(qlabels$BH_FDR, format = "g", digits = 2)))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = risk_group, y = score, fill = risk_group, color = risk_group)) +
    ggplot2::geom_violin(trim = TRUE, alpha = .16, linewidth = .35, color = "grey35") +
    ggplot2::geom_boxplot(width = .20, outlier.shape = NA, alpha = .70, linewidth = .35) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .075, height = 0), alpha = .22, size = .30, stroke = 0) +
    ggplot2::geom_text(data = qlabels, ggplot2::aes(x = 1.5, y = Inf, label = q_label), inherit.aes = FALSE,
                       vjust = 1.25, size = 2.15, family = "Arial", color = "grey20") +
    ggplot2::facet_wrap(ggplot2::vars(cell_type), ncol = 5, scales = "free_y") +
    ggplot2::scale_x_discrete(labels = c("Low risk" = "Low RSF risk", "High risk" = "High RSF risk")) +
    ggplot2::scale_fill_manual(values = c("Low risk" = "#0072B2", "High risk" = "#D55E00"), name = "Frozen RSF group") +
    ggplot2::scale_color_manual(values = c("Low risk" = "#0072B2", "High risk" = "#D55E00"), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.04, .22))) +
    ggplot2::labs(title = "G  |  MCP-counter immune and stromal abundance scores",
                  subtitle = sprintf("TCGA-LUAD primary tumors; %d/%d frozen-risk patients matched", length(selected), nrow(roster)),
                  x = NULL, y = "MCP-counter score (method-specific units)",
                  caption = "Each point is one patient. Two-sided Wilcoxon rank-sum within cell type; BH across ten populations. Scores are not cell percentages and are not comparable across populations.") +
    ggplot2::theme_classic(base_family = "Arial", base_size = 8) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 10, color = "#18212B"),
                   plot.subtitle = ggplot2::element_text(size = 7.5, color = "#4B5563"),
                   plot.caption = ggplot2::element_text(size = 6.2, color = "#4B5563", hjust = 0),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", size = 6.7, color = "#18212B"),
                   axis.text = ggplot2::element_text(size = 5.9, color = "#252B33"),
                   axis.title.y = ggplot2::element_text(size = 7.2, color = "#252B33"),
                   legend.position = "top", legend.title = ggplot2::element_text(size = 7),
                   legend.text = ggplot2::element_text(size = 7), panel.spacing = grid::unit(4, "mm"),
                   plot.margin = ggplot2::margin(4, 5, 4, 5, unit = "mm"))
  for (ext in c("png", "pdf", "svg", "tiff")) {
    path <- file.path(FIG, paste0("FIG5G_MCPCOUNTER_RSF_HIGH_LOW.", ext))
    if (ext == "tiff") ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", dpi = 600, compression = "lzw", bg = "white")
    else if (ext == "png") ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", dpi = 600, bg = "white")
    else if (ext == "pdf") ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", device = grDevices::cairo_pdf, bg = "white")
    else ggplot2::ggsave(path, p, width = 190, height = 116, units = "mm", device = "svg", bg = "white")
  }

  package_info <- data.frame(package = c("MCPcounter", "arrow", "data.table", "ggplot2"),
                             version = vapply(c("MCPcounter", "arrow", "data.table", "ggplot2"), function(x) as.character(utils::packageVersion(x)), character(1)),
                             RemoteSha = c(remote_sha, NA_character_, NA_character_, NA_character_), stringsAsFactors = FALSE)
  write_tsv(package_info, file.path(OUT, "SOFTWARE_VERSIONS.tsv"))
  source_paths <- c(ROSTER_PATH, SAMPLE_MAP_PATH, EXPR_PATH, sig_file)
  provenance <- data.frame(role = c("Frozen 504-patient risk roster", "Exact sample-to-expression mapping", "Full protein-coding log2(TPM+1) matrix", "Official MCP-counter signature table"),
                           path = source_paths,
                           bytes = as.numeric(file.info(source_paths)$size),
                           sha256 = vapply(source_paths, file_sha256, character(1)),
                           source_url = c(NA, NA, NA, sig_url), stringsAsFactors = FALSE)
  write_tsv(provenance, file.path(OUT, "SOURCE_PROVENANCE.tsv"))
  qa <- data.frame(check = c("frozen_roster_n", "matched_primary_tumor_n", "unmatched_roster_n", "gene_symbol_features_n",
                             "native_mcp_population_count", "high_risk_matched_n", "low_risk_matched_n", "normal_samples_used",
                             "candidate_gene_subset_used", "nonfinite_scores", "all_signature_populations_have_overlap"),
                   value = c(nrow(roster), length(selected), nrow(roster) - length(selected), nrow(expr_symbol), nrow(scores),
                             sum(selected_roster$risk_group == "High risk"), sum(selected_roster$risk_group == "Low risk"), 0L,
                             "NO", sum(!is.finite(scores)), all(signature_coverage$genes_present > 0)),
                    status = c("PASS", if (length(selected) == 504L) "PASS_504_EXACT_SAMPLE_MATCHES" else "FAIL", if (length(selected) == 504L) "PASS_ZERO_UNMATCHED" else "FAIL",
                              "PASS_FULL_TRANSCRIPTOME", "PASS_ALL_NATIVE_TYPES", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS"),
                   stringsAsFactors = FALSE)
  write_tsv(qa, file.path(OUT, "QA_SUMMARY.tsv"))
  resolved_blocker <- data.frame(timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                                 stage = "MCPCOUNTER_OFFICIAL_SIGNATURE_PARSE", status = "RESOLVED",
                                 blocker = "Initial quoted-header parsing issue was corrected; the pinned official signature table was parsed and all ten native MCP-counter populations were estimated.",
                                 stringsAsFactors = FALSE)
  write_tsv(resolved_blocker, file.path(OUT, "BLOCKER.tsv"))
  log_line("DONE MCP-counter: matched ", length(selected), "/504 patients; native populations=", nrow(scores), "; outputs in ", OUT)
  invisible(NULL)
}

tryCatch(main(), error = function(e) write_blocker("MCPCOUNTER_ANALYSIS", e))
