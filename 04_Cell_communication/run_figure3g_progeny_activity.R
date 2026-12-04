options(stringsAsFactors = FALSE, warn = 1)
ascii_bridge <- "external_data/KPY_FIG3GH_ASCII_BRIDGE_20261026T153353Z"
task_root <- file.path(ascii_bridge, "KPY_FIG3H_PROGENY_R1_20261026T153353Z")
source_root <- file.path(ascii_bridge, "KPY_FIG3G_CYTOSIG_R1_20261026T153353Z")
task_lib <- "external_data/KPY_FIG3GH_RLIB_20261026T153353Z"
.libPaths(c(task_lib, .libPaths()))
suppressPackageStartupMessages({
  library(progeny)
  library(decoupleR)
  library(ggplot2)
})

input_matrix_path <- file.path(source_root, "02_results", "CYTOSIG_INPUT_LOG2_CPM10_QUANTILE_NORM.tsv.gz")
profile_meta_path <- file.path(source_root, "02_results", "PATIENT_GROUP_CYTOSIG_INPUT_QC.tsv")
cell_roster_path <- file.path(source_root, "01_inputs", "FROZEN_HIGH_LOW_CELL_ROSTER.tsv.gz")
results_dir <- file.path(task_root, "02_results")
input_dir <- file.path(task_root, "01_inputs")
figure_dir <- file.path(task_root, "03_figure")
review_dir <- file.path(task_root, "05_review")
log_dir <- file.path(task_root, "06_logs")
for (p in c(results_dir, input_dir, figure_dir, review_dir, log_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, "run_progeny.log")
log_msg <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), " ", paste0(..., collapse = ""))
  cat(line, "\n")
  cat(line, "\n", file = log_file, append = TRUE)
}

stopifnot(file.exists(input_matrix_path), file.exists(profile_meta_path), file.exists(cell_roster_path))
log_msg("Reading the exact 3G normalized matrix and patient-group profile metadata.")
expr_df <- read.delim(gzfile(input_matrix_path), row.names = 1, check.names = FALSE, quote = "", comment.char = "")
meta <- read.delim(profile_meta_path, check.names = FALSE, quote = "", comment.char = "")
roster <- read.delim(gzfile(cell_roster_path), check.names = FALSE, quote = "", comment.char = "")
expr <- as.matrix(expr_df)
storage.mode(expr) <- "double"
if (!identical(dim(expr), c(17226L, 70L))) stop("Expected frozen 17,226 genes x 70 patient-group profiles; got ", paste(dim(expr), collapse = "x"))
if (anyDuplicated(rownames(expr)) || anyDuplicated(colnames(expr)) || any(!is.finite(expr))) stop("Input expression matrix has duplicate IDs or non-finite values.")
if (!all(c("profile_id", "patient_id", "upkpy_group", "n_cells", "dataset") %in% names(meta))) stop("Profile metadata lacks required frozen fields.")
if (nrow(meta) != 70L || length(unique(meta$patient_id)) != 35L) stop("Expected 70 profiles from 35 patient/donor IDs.")
if (!setequal(colnames(expr), meta$profile_id)) stop("Expression matrix columns do not match frozen profile IDs.")
meta <- meta[match(colnames(expr), meta$profile_id), , drop = FALSE]
if (anyNA(meta$profile_id)) stop("Failed to match one or more frozen profile columns.")
if (!all(c("KPY_HIGH", "KPY_LOW") %in% unique(meta$upkpy_group))) stop("Frozen High/Low groups are incomplete.")
if (!all(table(meta$patient_id, meta$upkpy_group) == 1L)) stop("Each patient/donor must have exactly one profile per frozen group.")
if (nrow(roster) != 18786L || anyDuplicated(roster$cell_id)) stop("Frozen malignant-cell roster fails ID/count audit.")

copy_inputs <- c(input_matrix_path, profile_meta_path, cell_roster_path)
dest_names <- c("CYTOSIG_INPUT_LOG2_CPM10_QUANTILE_NORM.tsv.gz", "PATIENT_GROUP_PROFILE_METADATA.tsv", "FROZEN_HIGH_LOW_CELL_ROSTER.tsv.gz")
for (i in seq_along(copy_inputs)) {
  if (!file.copy(copy_inputs[i], file.path(input_dir, dest_names[i]), overwrite = TRUE)) stop("Could not preserve frozen input copy: ", dest_names[i])
}

log_msg("Building official human PROGENy top-100 model with progeny::getModel.")
net0 <- progeny::getModel(organism = "Human", top = 100, decoupleR = TRUE)
if (!all(c("gene", "variable", "likelihood", "mor") %in% names(net0))) stop("Unexpected progeny getModel(decoupleR=TRUE) format.")
network <- data.frame(
  source = as.character(net0$variable),
  target = as.character(net0$gene),
  likelihood = as.numeric(net0$likelihood),
  mor = as.numeric(net0$mor * net0$likelihood),
  stringsAsFactors = FALSE
)
expected_pathways <- c("Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT", "MAPK", "NFkB", "p53", "PI3K", "TGFb", "TNFa", "Trail", "VEGF", "WNT")
if (!setequal(unique(network$source), expected_pathways)) stop("Official PROGENy top-100 model does not contain all 14 standard pathways: ", paste(sort(unique(network$source)), collapse = ","))
if (anyDuplicated(network[c("source", "target")])) stop("PROGENy network has duplicated pathway-gene pairs.")
if (any(!is.finite(network$mor)) || any(network$mor == 0) || any(network$likelihood <= 0)) stop("PROGENy signed weights were not preserved.")
utils::write.table(network, file.path(results_dir, "PROGENY_HUMAN_TOP100_DECOUPLER_NETWORK.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
coverage <- do.call(rbind, lapply(expected_pathways, function(pw) {
  sub <- network[network$source == pw, , drop = FALSE]
  present <- sub$target %in% rownames(expr)
  data.frame(
    pathway = pw,
    model_genes = length(unique(sub$target)),
    input_overlap_genes = length(unique(sub$target[present])),
    positive_weight_genes = sum(present & sub$mor > 0),
    negative_weight_genes = sum(present & sub$mor < 0),
    stringsAsFactors = FALSE
  )
}))
if (any(coverage$input_overlap_genes < 5L)) stop("At least one PROGENy pathway has fewer than five represented response genes; cannot satisfy decoupleR ULM minimum size.")
utils::write.table(coverage, file.path(results_dir, "PROGENY_PATHWAY_INPUT_COVERAGE.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

log_msg("Running decoupleR ULM once for all pathways and 70 profiles.")
network_for_ulm <- network[, c("source", "target", "mor"), drop = FALSE]
ulm <- decoupleR::run_ulm(
  mat = expr,
  network = network_for_ulm,
  .source = "source",
  .target = "target",
  .mor = "mor",
  minsize = 5
)
ulm <- as.data.frame(ulm)
if (!all(c("statistic", "source", "condition", "score", "p_value") %in% names(ulm))) stop("Unexpected decoupleR ULM output fields.")
if (any(ulm$statistic != "ulm")) stop("Unexpected statistic returned by decoupleR.")
if (length(unique(ulm$source)) != 14L || length(unique(ulm$condition)) != 70L || nrow(ulm) != 980L) stop("Expected 14 pathways x 70 profiles; received ", nrow(ulm), " rows.")
if (any(!is.finite(ulm$score))) stop("PROGENy activity scores contain non-finite values.")
utils::write.table(ulm, gzfile(file.path(results_dir, "PROGENY_ULM_ACTIVITY_ALL14.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)

pathway_order <- expected_pathways
profile_ids <- colnames(expr)
activity <- matrix(NA_real_, nrow = length(pathway_order), ncol = length(profile_ids), dimnames = list(pathway_order, profile_ids))
for (i in seq_len(nrow(ulm))) activity[ulm$source[i], ulm$condition[i]] <- ulm$score[i]
if (anyNA(activity)) stop("Activity matrix is incomplete after wide conversion.")
utils::write.table(activity, file.path(results_dir, "PROGENY_PATIENT_GROUP_ACTIVITY_MATRIX.tsv"), sep = "\t", quote = FALSE, col.names = NA)

patients <- unique(meta$patient_id)
contrast_rows <- lapply(pathway_order, function(pw) {
  high_ids <- meta$profile_id[meta$upkpy_group == "KPY_HIGH"]
  low_ids <- meta$profile_id[meta$upkpy_group == "KPY_LOW"]
  high_patient <- meta$patient_id[match(high_ids, meta$profile_id)]
  low_patient <- meta$patient_id[match(low_ids, meta$profile_id)]
  high_by_patient <- setNames(activity[pw, high_ids], high_patient)
  low_by_patient <- setNames(activity[pw, low_ids], low_patient)
  common <- intersect(patients, intersect(names(high_by_patient), names(low_by_patient)))
  common <- sort(common)
  h <- as.numeric(high_by_patient[common])
  l <- as.numeric(low_by_patient[common])
  d <- h - l
  wt <- wilcox.test(h, l, paired = TRUE, alternative = "two.sided", exact = FALSE)
  data.frame(
    pathway = pw,
    n_paired_patients = length(common),
    high_activity_mean = mean(h),
    low_activity_mean = mean(l),
    high_activity_median = median(h),
    low_activity_median = median(l),
    delta_high_minus_low_mean = mean(d),
    delta_high_minus_low_median = median(d),
    paired_wilcoxon_statistic = unname(wt$statistic),
    paired_wilcoxon_p = wt$p.value,
    effective_response_genes = coverage$input_overlap_genes[match(pw, coverage$pathway)],
    stringsAsFactors = FALSE
  )
})
contrast <- do.call(rbind, contrast_rows)
if (any(contrast$n_paired_patients != 35L)) stop("Not all PROGENy pathway tests use the 35 frozen pairs.")
contrast$paired_wilcoxon_fdr_bh <- p.adjust(contrast$paired_wilcoxon_p, method = "BH")
contrast$significance <- ifelse(contrast$paired_wilcoxon_fdr_bh < 0.001, "***", ifelse(contrast$paired_wilcoxon_fdr_bh < 0.01, "**", ifelse(contrast$paired_wilcoxon_fdr_bh < 0.05, "*", "")))
contrast <- contrast[match(pathway_order, contrast$pathway), , drop = FALSE]
utils::write.table(contrast, file.path(results_dir, "PROGENY_PAIRED_HIGH_LOW_COMPARISON.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

long <- merge(ulm, meta[, c("profile_id", "patient_id", "dataset", "upkpy_group", "n_cells")], by.x = "condition", by.y = "profile_id", all.x = TRUE, sort = FALSE)
utils::write.table(long, gzfile(file.path(results_dir, "PROGENY_ACTIVITY_WITH_PROFILE_METADATA.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)

score_z <- t(scale(t(activity)))
score_z[!is.finite(score_z)] <- 0
row_cluster <- hclust(dist(score_z), method = "average")
clustered_pathways <- rownames(score_z)[row_cluster$order]
group_mean <- sapply(c("KPY_LOW", "KPY_HIGH"), function(grp) {
  ids <- meta$profile_id[meta$upkpy_group == grp]
  rowMeans(score_z[, ids, drop = FALSE])
})
plot_data <- expand.grid(pathway = clustered_pathways, group = c("KPY_LOW", "KPY_HIGH"), stringsAsFactors = FALSE)
plot_data$z_activity <- mapply(function(pw, grp) group_mean[pw, grp], plot_data$pathway, plot_data$group)
contrast_map <- setNames(contrast$significance, contrast$pathway)
label_map <- c("Androgen" = "Androgen", "EGFR" = "EGFR", "Estrogen" = "Estrogen", "Hypoxia" = "Hypoxia", "JAK-STAT" = "JAK-STAT", "MAPK" = "MAPK", "NFkB" = "NF-kB", "p53" = "p53", "PI3K" = "PI3K", "TGFb" = "TGF-beta", "TNFa" = "TNF-alpha", "Trail" = "TRAIL", "VEGF" = "VEGF", "WNT" = "WNT")
display_labels <- setNames(paste0(label_map[clustered_pathways], " ", ifelse(contrast_map[clustered_pathways] == "", "", contrast_map[clustered_pathways])), clustered_pathways)
plot_data$pathway_label <- factor(display_labels[plot_data$pathway], levels = display_labels[clustered_pathways])
plot_data$group <- factor(plot_data$group, levels = c("KPY_LOW", "KPY_HIGH"), labels = c("Low-upKpy", "High-upKpy"))
fig <- ggplot(plot_data, aes(x = group, y = pathway_label, fill = z_activity)) +
  geom_tile(color = "white", linewidth = 0.45) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-2, 2), name = "PROGENy activity\n(z across 70 profiles)") +
  labs(title = "Signaling pathway activity in malignant epithelial cells", x = "Frozen patient-level upKpy group", y = NULL, caption = "Asterisks denote paired patient-level Wilcoxon tests after BH correction across 14 pathways.\nPROGENy scores are expression-derived pathway response estimates, not direct pathway measurements.") +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(panel.grid = element_blank(), axis.text.y = element_text(color = "#222222", size = 10), axis.text.x = element_text(color = "#222222", size = 10), axis.title.x = element_text(margin = margin(t = 8)), plot.title = element_text(face = "bold", hjust = 0.5), plot.caption = element_text(size = 8, color = "#475467", hjust = 0), legend.title = element_text(size = 9), legend.text = element_text(size = 8), plot.margin = margin(10, 16, 8, 10))
for (ext in c("pdf", "png", "svg")) {
  device_fun <- switch(ext, pdf = grDevices::pdf, png = grDevices::png, svg = grDevices::svg)
  ggsave(file.path(figure_dir, paste0("Figure3G_PROGENy_heatmap.", ext)), fig, device = device_fun, width = 8.6, height = 6.6, units = "in", dpi = if (ext == "png") 600 else 300, bg = "white")
}
utils::write.table(plot_data, file.path(results_dir, "FIGURE3G_PLOTTING_DATA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(data.frame(pathway = clustered_pathways, display_label = display_labels[clustered_pathways], cluster_order = seq_along(clustered_pathways)), file.path(results_dir, "PROGENY_FIGURE_PATHWAY_ORDER.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

config <- data.frame(
  key = c("input_matrix", "input_dimensions", "profile_count", "paired_patient_donor_count", "method", "progeny_organism", "top_genes_per_pathway", "pathways", "decoupleR_method", "minsize", "normal_reference", "group_contrast", "multiple_testing", "task_R_library", "progeny_version", "decoupleR_version"),
  value = c("3G exact CPM/10 quantile-normalized patient-group profiles", paste(dim(expr), collapse = "x"), "70", "35", "PROGENy human response model + decoupleR ULM", "Human", "100", "14 standard pathways", "Signed PROGENy weight reconstructed as mor multiplied by likelihood and passed through the ULM mor column", "5", "not included", "paired two-sided Wilcoxon on patient/donor scores", "BH across 14 pathways", task_lib, as.character(packageVersion("progeny")), as.character(packageVersion("decoupleR"))),
  stringsAsFactors = FALSE
)
utils::write.table(config, file.path(review_dir, "PROGENY_RUN_CONFIG.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(review_dir, "R_SESSION_INFO.txt"))
log_msg("Completed all 14 PROGENy activities and 35-pair group contrasts; Figure 3G outputs saved.")
cat("PATHWAYS\t", paste(contrast$pathway, collapse = "|"), "\n", sep = "")
cat("FDR_LT_0_05\t", sum(contrast$paired_wilcoxon_fdr_bh < 0.05), "\n", sep = "")
cat("PROFILE_SHAPE\t", paste(dim(activity), collapse = "x"), "\n", sep = "")
cat("NETWORK_COVERAGE\t", paste(coverage$pathway, coverage$input_overlap_genes, sep = ":", collapse = "|"), "\n", sep = "")
