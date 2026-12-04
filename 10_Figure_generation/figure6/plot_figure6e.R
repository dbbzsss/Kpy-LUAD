# Figure 6E Agent B analysis.
# Uses the frozen D2 R plotting workflow as its starting point, while applying
# the assigned five-record roster and patient-level comparison contract.
# Risk groups are consumed as provided; scores and survival outcomes are not read.

options(stringsAsFactors = FALSE, digits = 17, scipen = 999)
run_args <- commandArgs(trailingOnly = TRUE)

if (!requireNamespace("digest", quietly = TRUE)) {
  stop("Required R package is unavailable: digest", call. = FALSE)
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Required R package is unavailable: ggplot2", call. = FALSE)
}
if (!isTRUE(base::capabilities("cairo"))) {
  stop("R Cairo graphics capability is required for the requested PNG/TIFF/PDF exports.", call. = FALSE)
}

task_root <- "external_data/KPY_FIG6_DEF_MULTIAGENT_FINAL_ANALYSIS_20261105T104019Z"
assigned_root <- file.path(task_root, "02_AGENT_B_FIG6E")
input_root <- file.path(task_root, "00_COORDINATOR", "frozen_inputs")
risk_path <- file.path(input_root, "TCGA_RISK_GROUPS_504.tsv")
prediction_path <- file.path(input_root, "TCGA504_GDSC2_PREDICTED_DRUG_RESPONSE.tsv.gz")
results_dir <- file.path(assigned_root, "results")
figures_dir <- file.path(assigned_root, "figures")

required_paths <- c(risk_path, prediction_path, results_dir, figures_dir)
if (any(!file.exists(required_paths))) {
  stop("A required frozen input or assigned output directory is missing.", call. = FALSE)
}

output_paths <- c(
  file.path(results_dir, "Figure6E_patient_level_values.tsv"),
  file.path(results_dir, "Figure6E_statistics.tsv"),
  file.path(results_dir, "Figure6E_QC.tsv"),
  file.path(results_dir, "Figure6E_method_notes.md"),
  file.path(results_dir, "Figure6E_output_manifest.tsv"),
  file.path(figures_dir, "Figure6E.png"),
  file.path(figures_dir, "Figure6E.pdf"),
  file.path(figures_dir, "Figure6E.svg"),
  file.path(figures_dir, "Figure6E_600dpi.tiff")
)
refresh_existing <- "--refresh-existing" %in% run_args
if (any(file.exists(output_paths)) && !refresh_existing) {
  stop("An expected Figure 6E output already exists; refusing to overwrite it.", call. = FALSE)
}
if (any(file.exists(output_paths)) && refresh_existing) {
  cat("Refreshing this task's existing Agent B deliverables by explicit request.\n")
}

cat("Figure 6E Agent B run started\n")
cat("R version: ", R.version.string, "\n", sep = "")
cat("ggplot2 version: ", as.character(utils::packageVersion("ggplot2")), "\n", sep = "")
cat("digest version: ", as.character(utils::packageVersion("digest")), "\n", sep = "")
cat("Assigned output root: ", assigned_root, "\n", sep = "")

expected_prediction_sha256 <- "124cf7735031e216962d33718dce aaf2740f0944886c8020dc1e97f1ee9fa91d"
expected_prediction_sha256 <- gsub(" ", "", expected_prediction_sha256, fixed = TRUE)
expected_risk_sha256 <- "97f7f72a0fad07b377ee2b63e0d574776c9358b1a46f86a07f1b027295d5ea30"
prediction_sha256 <- tolower(digest::digest(prediction_path, algo = "sha256", serialize = FALSE, file = TRUE))
risk_sha256 <- tolower(digest::digest(risk_path, algo = "sha256", serialize = FALSE, file = TRUE))
if (!identical(prediction_sha256, expected_prediction_sha256)) {
  stop("Frozen D2 response-matrix SHA-256 does not match the read-only preflight fingerprint.", call. = FALSE)
}
if (!identical(risk_sha256, expected_risk_sha256)) {
  stop("Frozen risk-group SHA-256 does not match the coordinator manifest.", call. = FALSE)
}

read_tsv <- function(path) {
  connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, open = "rt")
  } else {
    file(path, open = "rt")
  }
  on.exit(close(connection), add = TRUE)
  utils::read.delim(
    connection,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
}

risk_raw <- read_tsv(risk_path)
required_risk_fields <- c("patient_id", "sample_id", "risk_group", "risk_median_cutoff")
if (!all(required_risk_fields %in% names(risk_raw))) {
  stop("Frozen risk table is missing a required patient/group/cutoff field. R read: ",
       paste(names(risk_raw), collapse = " | "), call. = FALSE)
}
if (nrow(risk_raw) != 504L) stop("Frozen risk table must contain exactly 504 rows.", call. = FALSE)

risk <- data.frame(
  patient_id = trimws(as.character(risk_raw$patient_id)),
  sample_id = trimws(as.character(risk_raw$sample_id)),
  risk_group_source = trimws(as.character(risk_raw$risk_group)),
  risk_median_cutoff = suppressWarnings(as.numeric(as.character(risk_raw$risk_median_cutoff))),
  stringsAsFactors = FALSE
)
if (anyNA(risk$patient_id) || any(!nzchar(risk$patient_id)) || anyDuplicated(risk$patient_id)) {
  stop("Frozen risk table must have 504 nonmissing, unique patient IDs.", call. = FALSE)
}
if (anyNA(risk$sample_id) || any(!nzchar(risk$sample_id)) || anyDuplicated(risk$sample_id)) {
  stop("Frozen risk table must have 504 nonmissing, unique sample IDs.", call. = FALSE)
}
fixed_cutoff <- 49.67361809074
if (any(!is.finite(risk$risk_median_cutoff)) ||
    any(abs(risk$risk_median_cutoff - fixed_cutoff) > 1e-10) ||
    length(unique(risk$risk_median_cutoff)) != 1L) {
  stop("Risk table does not carry the fixed 49.67361809074 cutoff on every row.", call. = FALSE)
}
risk$risk_group <- ifelse(
  risk$risk_group_source == "High risk", "High",
  ifelse(risk$risk_group_source == "Low risk", "Low", NA_character_)
)
if (anyNA(risk$risk_group) || sum(risk$risk_group == "High") != 252L ||
    sum(risk$risk_group == "Low") != 252L) {
  stop("Frozen risk groups must be exactly 252 High and 252 Low patients.", call. = FALSE)
}
risk$risk_group <- factor(risk$risk_group, levels = c("High", "Low"))

prediction_raw <- read_tsv(prediction_path)
required_prediction_fields <- c("patient_id", "sample_id", "risk_group")
if (!all(required_prediction_fields %in% names(prediction_raw))) {
  stop("Frozen response matrix is missing patient/sample/group mapping fields.", call. = FALSE)
}
if (nrow(prediction_raw) != 504L) stop("Frozen response matrix must contain exactly 504 rows.", call. = FALSE)
prediction_ids <- trimws(as.character(prediction_raw$patient_id))
prediction_samples <- trimws(as.character(prediction_raw$sample_id))
if (anyNA(prediction_ids) || any(!nzchar(prediction_ids)) || anyDuplicated(prediction_ids) ||
    anyNA(prediction_samples) || any(!nzchar(prediction_samples)) || anyDuplicated(prediction_samples) ||
    !setequal(prediction_ids, risk$patient_id)) {
  stop("Response matrix IDs must be a one-to-one match to the frozen 504-patient risk table.", call. = FALSE)
}
prediction_raw <- prediction_raw[match(risk$patient_id, prediction_ids), , drop = FALSE]
if (any(trimws(as.character(prediction_raw$sample_id)) != risk$sample_id)) {
  stop("Response-matrix sample IDs do not match the frozen patient/sample map.", call. = FALSE)
}
normalize_matrix_group <- function(x) {
  x <- tolower(trimws(as.character(x)))
  ifelse(x %in% c("high", "high risk"), "High",
         ifelse(x %in% c("low", "low risk"), "Low", NA_character_))
}
matrix_groups <- normalize_matrix_group(prediction_raw$risk_group)
if (anyNA(matrix_groups) || any(matrix_groups != as.character(risk$risk_group))) {
  stop("Response-matrix risk labels do not match the frozen risk-group table.", call. = FALSE)
}

# Fixed roster and order from the Agent B contract. No ranking or substitutions.
drugs <- data.frame(
  drug_name = c("BI-2536", "Docetaxel", "AZD6738", "MK-1775", "Savolitinib"),
  drug_id = c(1086L, 1007L, 1917L, 1179L, 1936L),
  prediction_column = c("BI-2536_1086", "Docetaxel_1007", "AZD6738_1917", "MK-1775_1179", "Savolitinib_1936"),
  stringsAsFactors = FALSE
)
if (anyDuplicated(drugs$drug_id) || anyDuplicated(drugs$prediction_column) ||
    !all(drugs$prediction_column %in% names(prediction_raw))) {
  stop("The five fixed GDSC2 prediction columns are not present exactly as specified.", call. = FALSE)
}

response_scale <- "Model-predicted GDSC2 IC50 assay scale; physical concentration unit unspecified"
long_parts <- vector("list", nrow(drugs))
for (i in seq_len(nrow(drugs))) {
  value <- suppressWarnings(as.numeric(as.character(prediction_raw[[drugs$prediction_column[[i]]]])))
  if (length(value) != 504L || any(!is.finite(value)) || any(value <= 0)) {
    stop(paste0("Drug ", drugs$drug_name[[i]], " (GDSC2 ID ", drugs$drug_id[[i]],
                ") must have 504 finite, positive predictions; no patient was dropped."), call. = FALSE)
  }
  long_parts[[i]] <- data.frame(
    patient_id = risk$patient_id,
    sample_id = risk$sample_id,
    risk_group_source = risk$risk_group_source,
    risk_group = as.character(risk$risk_group),
    drug_name = drugs$drug_name[[i]],
    drug_id = drugs$drug_id[[i]],
    prediction_column = drugs$prediction_column[[i]],
    predicted_response = value,
    response_scale = response_scale,
    stringsAsFactors = FALSE
  )
}
patient_values <- do.call(rbind, long_parts)
patient_values$drug_order <- match(patient_values$drug_id, drugs$drug_id)
patient_values <- patient_values[order(patient_values$drug_order, match(patient_values$patient_id, risk$patient_id)), , drop = FALSE]
patient_values$drug_order <- NULL
patient_values$risk_group <- factor(patient_values$risk_group, levels = c("High", "Low"))
if (nrow(patient_values) != 2520L || anyDuplicated(paste(patient_values$patient_id, patient_values$drug_id, sep = "\r"))) {
  stop("Patient-level output must contain exactly one record for each of 5 x 504 patient/drug pairs.", call. = FALSE)
}

summary_group <- function(x) {
  q <- as.numeric(stats::quantile(x, probs = c(0.25, 0.50, 0.75), names = FALSE, type = 7))
  c(n = length(x), median = q[[2L]], q1 = q[[1L]], q3 = q[[3L]], iqr = q[[3L]] - q[[1L]])
}
stat_rows <- vector("list", nrow(drugs))
for (i in seq_len(nrow(drugs))) {
  d <- patient_values[patient_values$drug_id == drugs$drug_id[[i]], , drop = FALSE]
  high <- d$predicted_response[d$risk_group == "High"]
  low <- d$predicted_response[d$risk_group == "Low"]
  if (length(high) != 252L || length(low) != 252L) {
    stop("Each fixed drug must retain 252 High and 252 Low patients.", call. = FALSE)
  }
  high_summary <- summary_group(high)
  low_summary <- summary_group(low)
  test <- stats::wilcox.test(
    x = high,
    y = low,
    alternative = "two.sided",
    exact = FALSE,
    correct = TRUE,
    paired = FALSE
  )
  stat_rows[[i]] <- data.frame(
    drug_name = drugs$drug_name[[i]],
    drug_id = drugs$drug_id[[i]],
    prediction_column = drugs$prediction_column[[i]],
    response_scale = response_scale,
    n_total = nrow(d),
    n_high = as.integer(high_summary[["n"]]),
    median_high = high_summary[["median"]],
    q1_high = high_summary[["q1"]],
    q3_high = high_summary[["q3"]],
    iqr_high = high_summary[["iqr"]],
    n_low = as.integer(low_summary[["n"]]),
    median_low = low_summary[["median"]],
    q1_low = low_summary[["q1"]],
    q3_low = low_summary[["q3"]],
    iqr_low = low_summary[["iqr"]],
    median_difference_high_minus_low = high_summary[["median"]] - low_summary[["median"]],
    wilcoxon_statistic_W = unname(as.numeric(test$statistic)),
    p_value_two_sided = unname(as.numeric(test$p.value)),
    wilcoxon_method = "Wilcoxon rank-sum; normal approximation with continuity correction",
    p_adjustment = "Benjamini-Hochberg across the five fixed drugs",
    stringsAsFactors = FALSE
  )
}
statistics <- do.call(rbind, stat_rows)
statistics$FDR_BH_5drug <- stats::p.adjust(statistics$p_value_two_sided, method = "BH")

format_p <- function(x) {
  if (x < 0.001) formatC(x, format = "e", digits = 2) else formatC(x, format = "f", digits = 3)
}
concise_log_labels <- function(x) {
  vapply(x, function(value) {
    if (!is.finite(value) || value <= 0) return("")
    if (value >= 1) {
      formatC(signif(value, 3), format = "fg", digits = 3, drop0trailing = TRUE)
    } else {
      decimal_places <- max(0L, -floor(log10(value)))
      formatC(value, format = "f", digits = decimal_places, drop0trailing = TRUE)
    }
  }, character(1))
}
drug_labels <- paste0(drugs$drug_name, "\nGDSC2 ID ", drugs$drug_id)
patient_values$drug_label <- factor(
  drug_labels[match(patient_values$drug_id, drugs$drug_id)],
  levels = drug_labels
)
annotation <- statistics
annotation$drug_label <- factor(drug_labels, levels = drug_labels)
annotation$risk_group <- factor("High", levels = c("High", "Low"))
annotation$annotation_y <- vapply(seq_len(nrow(drugs)), function(i) {
  max(patient_values$predicted_response[patient_values$drug_id == drugs$drug_id[[i]]]) * 1.60
}, numeric(1))
annotation$label <- paste0(
  "Wilcoxon P = ", vapply(statistics$p_value_two_sided, format_p, character(1)),
  "\nBH q = ", vapply(statistics$FDR_BH_5drug, format_p, character(1)),
  "\nn = 252 / 252"
)
caption_text <- paste(
  strwrap(
    paste(
      "Values are model-predicted responses, not patient-observed treatment outcomes.",
      "Each panel uses independent drug-specific log10 y-axis limits.",
      "Statistics and quartiles use the native prediction scale; physical unit unspecified."
    ),
    width = 105
  ),
  collapse = "\n"
)

palette <- c(High = "#C85A54", Low = "#0072B2")
figure <- ggplot2::ggplot(
  patient_values,
  ggplot2::aes(x = risk_group, y = predicted_response)
) +
  ggplot2::geom_boxplot(
    ggplot2::aes(fill = risk_group, color = risk_group),
    width = 0.58,
    outlier.shape = NA,
    alpha = 0.22,
    size = 0.35,
    show.legend = TRUE
  ) +
  ggplot2::geom_point(
    ggplot2::aes(color = risk_group, shape = risk_group),
    position = ggplot2::position_jitter(width = 0.09, height = 0, seed = 20261105),
    size = 0.42,
    alpha = 0.18,
    show.legend = TRUE
  ) +
  ggplot2::geom_text(
    data = annotation,
    ggplot2::aes(x = risk_group, y = annotation_y, label = label),
    inherit.aes = FALSE,
    position = ggplot2::position_nudge(x = 0.5),
    size = 2.05,
    lineheight = 0.96,
    color = "#222222",
    show.legend = FALSE
  ) +
  ggplot2::facet_wrap(~drug_label, ncol = 3, scales = "free_y") +
  ggplot2::scale_x_discrete(limits = c("High", "Low"), labels = c("High risk", "Low risk"), drop = FALSE) +
  ggplot2::scale_y_log10(labels = concise_log_labels, expand = ggplot2::expansion(mult = c(0.06, 0.30))) +
  ggplot2::scale_fill_manual(values = palette, breaks = c("High", "Low"), labels = c("High risk", "Low risk")) +
  ggplot2::scale_color_manual(values = palette, breaks = c("High", "Low"), labels = c("High risk", "Low risk")) +
  ggplot2::scale_shape_manual(values = c(16, 17), breaks = c("High", "Low"), labels = c("High risk", "Low risk")) +
  ggplot2::labs(
    title = "Model-predicted drug-response values by fixed risk group",
    subtitle = "Five prespecified GDSC2 records; each panel has an independent log10 y-axis",
    x = NULL,
    y = "Predicted GDSC2 IC50-scale response (log10; physical unit unspecified)",
    fill = "Fixed risk group",
    color = "Fixed risk group",
    shape = "Fixed risk group",
    caption = caption_text
  ) +
  ggplot2::theme_classic(base_size = 7.2, base_family = "Arial") +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 9, face = "bold", color = "#222222"),
    plot.subtitle = ggplot2::element_text(size = 7, color = "#333333"),
    plot.caption = ggplot2::element_text(size = 6.2, hjust = 0, color = "#444444"),
    plot.caption.position = "plot",
    axis.title.y = ggplot2::element_text(size = 7.1, margin = ggplot2::margin(r = 4)),
    axis.text = ggplot2::element_text(size = 6.3, color = "#222222"),
    axis.ticks = ggplot2::element_line(color = "#333333", size = 0.30),
    axis.line = ggplot2::element_line(color = "#333333", size = 0.32),
    strip.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.text = ggplot2::element_text(size = 6.8, face = "bold", color = "#222222", lineheight = 0.96),
    legend.position = "bottom",
    legend.title = ggplot2::element_text(size = 6.6),
    legend.text = ggplot2::element_text(size = 6.3),
    legend.key.height = grid::unit(3.5, "mm"),
    legend.key.width = grid::unit(5.0, "mm"),
    panel.spacing = grid::unit(4.5, "mm"),
    plot.margin = ggplot2::margin(4, 5, 10, 4, unit = "mm")
  )

width_in <- 183 / 25.4
height_in <- 120 / 25.4
draw_to_device <- function(path, open_device) {
  open_device(path)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(figure)
}
draw_to_device(file.path(figures_dir, "Figure6E.png"), function(path) {
  grDevices::png(path, width = width_in, height = height_in, units = "in", res = 600, type = "cairo", bg = "white")
})
draw_to_device(file.path(figures_dir, "Figure6E.pdf"), function(path) {
  grDevices::cairo_pdf(path, width = width_in, height = height_in, family = "Arial", bg = "white")
})
draw_to_device(file.path(figures_dir, "Figure6E.svg"), function(path) {
  grDevices::svg(path, width = width_in, height = height_in, family = "Arial", bg = "white")
})
draw_to_device(file.path(figures_dir, "Figure6E_600dpi.tiff"), function(path) {
  grDevices::tiff(path, width = width_in, height = height_in, units = "in", res = 600,
                  compression = "lzw", type = "cairo", bg = "white")
})

utils::write.table(
  patient_values[, c("patient_id", "sample_id", "risk_group_source", "risk_group", "drug_name", "drug_id", "prediction_column", "predicted_response", "response_scale")],
  file = output_paths[[1L]], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA", fileEncoding = "UTF-8"
)
utils::write.table(statistics, file = output_paths[[2L]], sep = "\t", quote = FALSE,
                   row.names = FALSE, na = "NA", fileEncoding = "UTF-8")

qc_rows <- list(
  c("risk_table_rows", "PASS", "504 frozen patient rows"),
  c("risk_patient_and_sample_ids", "PASS", "504 unique patient IDs and 504 unique sample IDs"),
  c("fixed_cutoff", "PASS", sprintf("Recorded cutoff %.11f; consumed from frozen table without rescoring", fixed_cutoff)),
  c("risk_group_counts", "PASS", "High=252; Low=252; source labels preserved in patient table"),
  c("prediction_matrix_rows_and_ids", "PASS", "504 rows; patient IDs exactly match frozen risk table"),
  c("patient_sample_mapping", "PASS", "All 504 sample IDs match one-to-one by patient_id"),
  c("matrix_group_crosscheck", "PASS", "Matrix High/Low labels match frozen risk table; no groups recalculated"),
  c("fixed_drug_roster", "PASS", paste(paste0(drugs$drug_name, " ", drugs$drug_id), collapse = "; ")),
  c("predictions_per_drug", "PASS", "504 finite, positive predictions per drug; no patient dropped"),
  c("patient_level_value_count", "PASS", "2,520 rows = 5 fixed drugs x all 504 patients"),
  c("group_counts_per_drug", "PASS", "Each drug: High=252; Low=252"),
  c("statistical_test", "PASS", "Two-sided Wilcoxon rank-sum with continuity correction; BH across five drugs"),
  c("summary_statistics", "PASS", "Native-scale median, Q1, Q3, IQR, and High-minus-Low median difference"),
  c("response_scale_label", "PASS", response_scale),
  c("figure_axis_contract", "PASS", "Log10 transformation with free_y drug-specific panel limits; no pooled drug scale"),
  c("clinical_interpretation", "PASS", "Figure and notes identify predictions; no claim of patient-observed response"),
  c("input_prediction_sha256", "PASS", prediction_sha256),
  c("input_risk_sha256", "PASS", risk_sha256),
  c("export_contract", "PASS", "PNG, PDF, SVG, and TIFF exported by R; PNG/TIFF at 600 dpi; figure size 183 x 120 mm")
)
qc <- as.data.frame(do.call(rbind, qc_rows), stringsAsFactors = FALSE)
names(qc) <- c("check", "status", "detail")
for (i in seq_len(nrow(drugs))) {
  qc <- rbind(qc, data.frame(
    check = paste0("finite_predictions_", drugs$drug_id[[i]]),
    status = "PASS",
    detail = paste0(drugs$drug_name[[i]], "; n=504; high=252; low=252"),
    stringsAsFactors = FALSE
  ))
}
figure_files <- output_paths[6:9]
file_sizes <- file.info(figure_files)$size
if (anyNA(file_sizes) || any(file_sizes <= 0)) stop("One or more figure exports are missing or empty.", call. = FALSE)
qc <- rbind(qc, data.frame(
  check = paste0("nonempty_export_", basename(figure_files)),
  status = "PASS",
  detail = paste0(file_sizes, " bytes"),
  stringsAsFactors = FALSE
))
utils::write.table(qc, file = output_paths[[3L]], sep = "\t", quote = FALSE,
                   row.names = FALSE, na = "NA", fileEncoding = "UTF-8")

notes <- c(
  "# Figure 6E Agent B: method and figure contract",
  "",
  "Core conclusion: Figure 6E compares model-predicted GDSC2 response distributions between the fixed High and Low risk groups for the five prespecified drug records.",
  "Figure archetype: quantitative grid with five drug-specific panels.",
  "Backend: R, launched through the locked run_Rscript.ps1 launcher.",
  "Final size: 183 x 120 mm; PNG and TIFF exported at 600 dpi; PDF and SVG are vector outputs.",
  "Panel map: one panel per fixed record in this order: BI-2536 1086, Docetaxel 1007, AZD6738 1917, MK-1775 1179, Savolitinib 1936.",
  "Evidence: all 504 frozen TCGA patient predictions per drug, joined to the frozen risk table by patient_id and checked against sample_id.",
  "Grouping: the existing recorded cutoff 49.67361809074; source High risk=252 and Low risk=252. Risk scores were not recalculated.",
  "Statistics: native-scale median, Q1, Q3, IQR, and High-minus-Low median difference; two-sided Wilcoxon rank-sum test with continuity correction; Benjamini-Hochberg adjustment across these five tests.",
  "Scale: predicted GDSC2 IC50 assay scale, with physical concentration unit unspecified. The figure uses a log10 y-axis and independent limits for every drug panel.",
  "Interpretation: these are model-predicted values trained from cell-line assays, not patient-observed drug response or treatment benefit.",
  "Source-data table: Figure6E_patient_level_values.tsv (5 x 504 records, with patient/sample/group mapping).",
  "Image integrity: plotted directly from the frozen prediction matrix; no image post-processing was applied."
)
writeLines(notes, con = output_paths[[4L]], useBytes = TRUE)

manifest_paths <- c(output_paths[1:4], figure_files)
manifest <- data.frame(
  file = substring(manifest_paths, nchar(assigned_root) + 2L),
  bytes = as.numeric(file.info(manifest_paths)$size),
  sha256 = vapply(manifest_paths, function(path) {
    tolower(digest::digest(path, algo = "sha256", serialize = FALSE, file = TRUE))
  }, character(1)),
  stringsAsFactors = FALSE
)
utils::write.table(manifest, file = output_paths[[5L]], sep = "\t", quote = FALSE,
                   row.names = FALSE, na = "NA", fileEncoding = "UTF-8")

cat("\nRecomputed Figure 6E statistics (native prediction scale):\n")
print(statistics[, c("drug_name", "drug_id", "n_high", "median_high", "q1_high", "q3_high", "iqr_high",
                     "n_low", "median_low", "q1_low", "q3_low", "iqr_low",
                     "median_difference_high_minus_low", "p_value_two_sided", "FDR_BH_5drug")], row.names = FALSE)
cat("\nPatient-level records: ", nrow(patient_values), " (5 x 504); all 5 drugs have 504 finite values.\n", sep = "")
cat("Figure exports completed: PNG, PDF, SVG, 600-dpi TIFF.\n")
cat("Figure 6E Agent B run completed.\n")
