ROOT <- "external_data/KPY_FIG3F_R1_RUN"
R2 <- "external_data/KPY_FIG3E_R2_RUN"
TASK_LIB <- "external_data/KPY_FIG3F_RLIB_20261026T093007Z"
.libPaths(c(TASK_LIB, .libPaths()))

for (d in c("01_inputs", "02_results", "03_figure", "04_code", "05_review", "06_logs")) {
  dir.create(file.path(ROOT, d), recursive = TRUE, showWarnings = FALSE)
}
log_path <- file.path(ROOT, "06_logs", "RUN_LOG.txt")
log_con <- file(log_path, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
cat("KPY-FIG3F-R1 | Receiver L3 transcription-factor activity\n")
cat("UTC start:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
cat("R:", R.version.string, "\n")
cat("Task library:", TASK_LIB, "\n")

stopifnot(requireNamespace("dorothea", quietly = TRUE))
stopifnot(requireNamespace("decoupleR", quietly = TRUE))
stopifnot(requireNamespace("ggplot2", quietly = TRUE))
cat("dorothea:", as.character(packageVersion("dorothea")), "\n")
cat("decoupleR:", as.character(packageVersion("decoupleR")), "\n")
cat("ggplot2:", as.character(packageVersion("ggplot2")), "\n")

read_tsv <- function(path, gz = FALSE) {
  con <- if (gz) gzfile(path, open = "rt") else path
  on.exit(if (gz) close(con), add = TRUE)
  read.delim(con, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
}
write_tsv <- function(x, path, gz = FALSE) {
  con <- if (gz) gzfile(path, open = "wt") else path
  on.exit(if (gz) close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

deg_path <- file.path(R2, "02_results", "l3_receiver_state_DEG.tsv.gz")
sum_path <- file.path(R2, "02_results", "l3_analysis_summary.tsv")
label_path <- file.path(R2, "02_results", "l3_figure_column_label_map.tsv")
nichenet_path <- file.path(R2, "02_results", "l3_figure3e_selected_targets_with_function.tsv")
stopifnot(file.exists(deg_path), file.exists(sum_path), file.exists(label_path), file.exists(nichenet_path))

deg <- read_tsv(deg_path, gz = TRUE)
summary_r2 <- read_tsv(sum_path)
label_map <- read_tsv(label_path)
nichenet_targets <- read_tsv(nichenet_path)
required_deg <- c("gene_symbol", "logFC", "FDR", "analysis_id", "n_paired_patients", "n_target_cells", "n_comparator_cells")
stopifnot(all(required_deg %in% names(deg)))
deg$logFC <- suppressWarnings(as.numeric(deg$logFC))
deg$FDR <- suppressWarnings(as.numeric(deg$FDR))

states <- data.frame(
  analysis_id = c("MAC_01", "MAC_05", "MAC_04", "DC_01", "DC_04", "DC_03", "CAF_01", "CAF_03", "CAF_09"),
  receiver_family = c("Macrophage", "Macrophage", "Macrophage", "DC", "DC", "DC", "CAF", "CAF", "CAF"),
  module = c(rep("MIF-to-Macrophage", 3), rep("MIF-to-Dendritic cell", 3), rep("MDK-to-Fibroblast / CAF", 3)),
  ligand = c(rep("MIF", 6), rep("MDK", 3)),
  expected_L3 = c(
    "SPP1+ TREM2+ tumor-associated macrophages",
    "APOE+ GPNMB+ lipid-associated tumor macrophages",
    "SELENOP+ FOLR2+ resident-like macrophages",
    "CCL17+ activated cDC2-like cells",
    "LAMP3+ CCR7+ mature migratory dendritic cells",
    "GZMB+ LILRA4+ plasmacytoid dendritic cells",
    "COL11A1+ CTHRC1+ matrix-remodeling CAF-like cells",
    "PI16+ OGN+ adventitial fibroblasts",
    "DCN+ LUM+ COL1A2+ fibroblasts"
  ),
  stringsAsFactors = FALSE
)

idx <- match(states$analysis_id, summary_r2$analysis_id)
stopifnot(!anyNA(idx))
states$L1_final_display <- label_map$L1_final_display[match(states$analysis_id, label_map$analysis_id)]
states$L2_final_display <- summary_r2$L2_final_display[idx]
states$L3_final_display <- summary_r2$L3_final_display[idx]
states$plot_label <- label_map$plot_label[match(states$analysis_id, label_map$analysis_id)]
states$paired_patients <- summary_r2$paired_patients[idx]
states$cells_all <- summary_r2$cells_all[idx]
states$genes_tested_R2 <- summary_r2$genes_tested[idx]
stopifnot(identical(states$L3_final_display, states$expected_L3))
stopifnot(all(summary_r2$DE_status[idx] == "PASS"))

write_tsv(states, file.path(ROOT, "01_inputs", "fixed_nine_L3_states.tsv"))
cat("Verified exact R2 analysis_id-to-L3 mapping for all nine prescribed states.\n")

input_manifest <- data.frame(
  asset = c("Figure 3D-R2 full DEG table", "Figure 3D-R2 L3 summary", "Figure 3D-R2 display-label map", "Figure 3D-R2 selected NicheNet targets", "Figure 3D-R2 audit ZIP", "Figure 3E concept-match ZIP named by instruction", "REF01-V2 H5AD", "REF01-V2 frozen annotation"),
  declared_path = c(
    "external_data/KPY_FIG3E_NICHENET_R2_L3_HIERARCHY_20261026T005903Z/02_results/l3_receiver_state_DEG.tsv.gz",
    "external_data/KPY_FIG3E_NICHENET_R2_L3_HIERARCHY_20261026T005903Z/02_results/l3_analysis_summary.tsv",
    "external_data/KPY_FIG3E_NICHENET_R2_L3_HIERARCHY_20261026T005903Z/02_results/l3_figure_column_label_map.tsv",
    "external_data/KPY_FIG3E_NICHENET_R2_L3_HIERARCHY_20261026T005903Z/02_results/l3_figure3e_selected_targets_with_function.tsv",
    "external_data/KPY_FIG3E_NICHENET_R2_L3_HIERARCHY_20261026T005903Z_UPLOAD_PACKAGE.zip",
    "external_data/KPY_FIG3E_CONCEPT_MATCH_20261026_UPLOAD_PACKAGE.zip",
    "external_data/KPY_FGHI_IO_20261023T181424Z/integration/objects/LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad",
    "external_data/KPY_FGHI_IO_20261023T181424Z/ref01v2/inputs/v2_source_package_files/REF01_V2_ANALYSIS_CELL_ANNOTATION_252271.tsv.gz"
  ),
  used_or_status = c("READ_FROM_R2_FROZEN_WORKDIR", "READ_FROM_R2_FROZEN_WORKDIR", "READ_FROM_R2_FROZEN_WORKDIR", "READ_FROM_R2_FROZEN_WORKDIR", "AVAILABLE_BUT_WORKDIR_TABLES_USED", "NOT_FOUND_IN_E_REVIEW_ROOTS; EXPLICIT_USER_STATE_LIST_USED", "NOT_ACCESSED_NOT_REQUIRED", "NOT_ACCESSED_NOT_REQUIRED"),
  role = c("Full finite gene logFC and DE statistics", "Exact tested gene/patient counts", "Frozen L1-L3 names and display order check", "Descriptive TF-regulon target overlap", "Source package availability", "Would confirm final display; instruction itself provides exact nine states/order", "Not read because R2 DEG is sufficient", "Not read because R2 frozen mappings are sufficient"),
  stringsAsFactors = FALSE
)
write_tsv(input_manifest, file.path(ROOT, "01_inputs", "input_manifest.tsv"))

# Preserve all finite gene-level logFCs actually tested by the existing R2 models.
deg9 <- deg[deg$analysis_id %in% states$analysis_id & is.finite(deg$logFC) & !is.na(deg$gene_symbol) & nzchar(deg$gene_symbol), , drop = FALSE]
deg9$gene_symbol <- trimws(deg9$gene_symbol)
stopifnot(!anyDuplicated(paste(deg9$analysis_id, deg9$gene_symbol, sep = "\r")))
tested_check <- data.frame(analysis_id = states$analysis_id, stringsAsFactors = FALSE)
tested_check$finite_logFC_genes <- vapply(states$analysis_id, function(id) sum(deg9$analysis_id == id), integer(1))
tested_check$R2_genes_tested <- states$genes_tested_R2
tested_check$all_finite_logFC_match_R2_tested <- tested_check$finite_logFC_genes == tested_check$R2_genes_tested
tested_check$paired_patients <- states$paired_patients
tested_check$target_cells_all <- states$cells_all
stopifnot(all(tested_check$all_finite_logFC_match_R2_tested))
write_tsv(tested_check, file.path(ROOT, "01_inputs", "all_tested_logFC_completeness_check.tsv"))
write_tsv(deg9, file.path(ROOT, "01_inputs", "nine_L3_full_gene_level_DEG.tsv.gz"), gz = TRUE)
cat("All nine states retain every R2 tested gene with finite logFC; counts match genes_tested exactly.\n")

# Construct the full gene-by-state logFC matrix, retaining NA where the R2 model did not test a gene.
all_symbols <- sort(unique(deg9$gene_symbol))
logfc_matrix <- matrix(NA_real_, nrow = length(all_symbols), ncol = nrow(states), dimnames = list(all_symbols, states$analysis_id))
for (id in states$analysis_id) {
  d <- deg9[deg9$analysis_id == id, c("gene_symbol", "logFC")]
  logfc_matrix[match(d$gene_symbol, all_symbols), id] <- d$logFC
}
logfc_out <- data.frame(gene_symbol = rownames(logfc_matrix), logfc_matrix, check.names = FALSE)
write_tsv(logfc_out, file.path(ROOT, "02_results", "gene_logFC_by_L3_state.tsv.gz"), gz = TRUE)

# Load the official human DoRothEA package dataset and retain signed A/B/C regulons.
data("dorothea_hs", package = "dorothea", envir = environment())
net_full <- as.data.frame(dorothea_hs, stringsAsFactors = FALSE)
stopifnot(all(c("tf", "confidence", "target", "mor") %in% names(net_full)))
net_abc <- net_full[net_full$confidence %in% c("A", "B", "C") & is.finite(net_full$mor) & net_full$mor != 0 & !is.na(net_full$tf) & !is.na(net_full$target), , drop = FALSE]
net_abc$confidence <- factor(net_abc$confidence, levels = c("A", "B", "C"), ordered = TRUE)
net_abc <- net_abc[order(net_abc$confidence, net_abc$tf, net_abc$target), , drop = FALSE]
duplicate_pair_count <- sum(duplicated(net_abc[c("tf", "target")]))
net_abc <- net_abc[!duplicated(net_abc[c("tf", "target")]), , drop = FALSE]
net_abc$confidence <- as.character(net_abc$confidence)
names(net_abc)[names(net_abc) == "tf"] <- "source"
net_abc <- net_abc[, c("source", "target", "mor", "confidence"), drop = FALSE]
write_tsv(net_abc, file.path(ROOT, "02_results", "dorothea_human_ABC_signed_regulons.tsv.gz"), gz = TRUE)
cat("DoRothEA human A/B/C edges:", nrow(net_abc), "unique TF-target pairs; duplicate pairs removed:", duplicate_pair_count, "\n")
cat("DoRothEA mode of regulation counts:\n")
print(table(net_abc$mor))

# Include exact R2 NicheNet-selected targets only for descriptive TF-target correspondence.
selected9 <- nichenet_targets[nichenet_targets$analysis_id %in% states$analysis_id, , drop = FALSE]
overlap_rows <- list()
for (id in states$analysis_id) {
  s_targets <- unique(selected9$target[selected9$analysis_id == id])
  edges <- net_abc[net_abc$target %in% s_targets, , drop = FALSE]
  if (nrow(edges)) {
    d <- deg9[deg9$analysis_id == id, c("gene_symbol", "logFC", "FDR")]
    m <- merge(edges, d, by.x = "target", by.y = "gene_symbol", all = FALSE)
    n <- selected9[selected9$analysis_id == id, c("target", "weight", "ligand"), drop = FALSE]
    m <- merge(m, n, by = "target", all = FALSE)
    m$analysis_id <- id
    overlap_rows[[id]] <- m
  }
}
overlap <- if (length(overlap_rows)) do.call(rbind, overlap_rows) else data.frame()
if (nrow(overlap)) {
  overlap <- merge(overlap, states[, c("analysis_id", "receiver_family", "L3_final_display", "ligand")], by = "analysis_id", suffixes = c("", "_module"), all.x = TRUE)
  overlap$ligand <- overlap$ligand_module
  overlap$ligand_module <- NULL
  overlap <- overlap[order(match(overlap$analysis_id, states$analysis_id), overlap$source, overlap$target), , drop = FALSE]
}
write_tsv(overlap, file.path(ROOT, "02_results", "tf_regulon_overlap_with_FIG3D_selected_targets.tsv"))

# Run signed ULM separately per L3 so each state uses exactly its own tested-gene universe.
activity_parts <- list()
target_support_parts <- list()
for (id in states$analysis_id) {
  cat("ULM state:", id, "\n")
  d <- deg9[deg9$analysis_id == id, , drop = FALSE]
  gene_set <- unique(d$gene_symbol)
  nstate <- net_abc[net_abc$target %in% gene_set, , drop = FALSE]
  target_counts <- as.data.frame(table(nstate$source), stringsAsFactors = FALSE)
  names(target_counts) <- c("source", "n_regulon_targets_tested")
  target_counts$n_regulon_targets_tested <- as.integer(target_counts$n_regulon_targets_tested)
  nstate <- nstate[nstate$source %in% target_counts$source[target_counts$n_regulon_targets_tested >= 10], , drop = FALSE]
  if (!nrow(nstate)) stop("No TF regulons with >=10 tested targets for state ", id)
  mat <- matrix(d$logFC, ncol = 1, dimnames = list(d$gene_symbol, id))
  ulm <- as.data.frame(decoupleR::run_ulm(
    mat = mat,
    network = nstate,
    .source = "source",
    .target = "target",
    .mor = "mor",
    minsize = 10
  ), stringsAsFactors = FALSE)
  if (!"p_value" %in% names(ulm)) ulm$p_value <- NA_real_
  ulm$analysis_id <- id
  ulm$receiver_family <- states$receiver_family[match(id, states$analysis_id)]
  ulm$module <- states$module[match(id, states$analysis_id)]
  ulm$ligand <- states$ligand[match(id, states$analysis_id)]
  ulm$L1_final_display <- states$L1_final_display[match(id, states$analysis_id)]
  ulm$L2_final_display <- states$L2_final_display[match(id, states$analysis_id)]
  ulm$L3_final_display <- states$L3_final_display[match(id, states$analysis_id)]
  ulm$plot_label <- states$plot_label[match(id, states$analysis_id)]
  ulm$paired_patients <- states$paired_patients[match(id, states$analysis_id)]
  ulm$n_regulon_targets_tested <- target_counts$n_regulon_targets_tested[match(ulm$source, target_counts$source)]
  ulm$activity_direction <- ifelse(ulm$score > 0, "positive_relative_activity", ifelse(ulm$score < 0, "negative_relative_activity", "zero"))

  aligned_n <- integer(nrow(ulm))
  significant_n <- integer(nrow(ulm))
  aligned_symbols <- character(nrow(ulm))
  overlap_n <- integer(nrow(ulm))
  for (i in seq_len(nrow(ulm))) {
    ed <- nstate[nstate$source == ulm$source[i], , drop = FALSE]
    joined <- merge(ed, d[, c("gene_symbol", "logFC", "FDR")], by.x = "target", by.y = "gene_symbol", all = FALSE)
    sig <- !is.na(joined$FDR) & joined$FDR < 0.05 & is.finite(joined$logFC)
    significant_n[i] <- length(unique(joined$target[sig]))
    expected_sign <- sign(joined$mor) * sign(ulm$score[i])
    agree <- sig & expected_sign != 0 & sign(joined$logFC) == expected_sign
    ag <- sort(unique(joined$target[agree]))
    aligned_n[i] <- length(ag)
    aligned_symbols[i] <- paste(ag, collapse = ";")
    overlap_n[i] <- length(intersect(unique(ed$target), unique(selected9$target[selected9$analysis_id == id])))
  }
  ulm$n_significant_regulon_targets <- significant_n
  ulm$n_direction_concordant_DE_regulon_targets <- aligned_n
  ulm$direction_concordant_DE_target_symbols <- aligned_symbols
  ulm$n_targets_overlapping_FIG3D_selected_targets <- overlap_n
  activity_parts[[id]] <- ulm

  counts_for_all <- data.frame(source = sort(unique(net_abc$source)), stringsAsFactors = FALSE)
  counts_for_all$n_regulon_targets_tested <- target_counts$n_regulon_targets_tested[match(counts_for_all$source, target_counts$source)]
  counts_for_all$n_regulon_targets_tested[is.na(counts_for_all$n_regulon_targets_tested)] <- 0L
  counts_for_all$analysis_id <- id
  counts_for_all$receiver_family <- states$receiver_family[match(id, states$analysis_id)]
  target_support_parts[[id]] <- counts_for_all
}

activity <- do.call(rbind, activity_parts)
activity$q_value_global_BH <- p.adjust(activity$p_value, method = "BH")
activity$available_status <- "ULM_COMPUTED"
support <- do.call(rbind, target_support_parts)
all_grid <- expand.grid(source = sort(unique(net_abc$source)), analysis_id = states$analysis_id, stringsAsFactors = FALSE)
full <- merge(all_grid, support, by = c("source", "analysis_id"), all.x = TRUE, suffixes = c("", "_support"))
full$receiver_family <- NULL
activity_core <- activity[, c("source", "analysis_id", "statistic", "condition", "score", "p_value", "q_value_global_BH", "activity_direction", "n_significant_regulon_targets", "n_direction_concordant_DE_regulon_targets", "direction_concordant_DE_target_symbols", "n_targets_overlapping_FIG3D_selected_targets"), drop = FALSE]
full <- merge(full, activity_core, by = c("source", "analysis_id"), all.x = TRUE)
full$available_status <- ifelse(is.finite(full$score), "ULM_COMPUTED", ifelse(full$n_regulon_targets_tested >= 10, "ULM_RESULT_MISSING", "FEWER_THAN_10_TESTED_TARGETS"))
full <- merge(full, states[, c("analysis_id", "receiver_family", "module", "ligand", "L1_final_display", "L2_final_display", "L3_final_display", "plot_label", "paired_patients")], by = "analysis_id", all.x = TRUE, sort = FALSE)
full <- full[order(match(full$analysis_id, states$analysis_id), full$source), , drop = FALSE]

write_tsv(activity, file.path(ROOT, "02_results", "tf_activity_all_computed_long.tsv.gz"), gz = TRUE)
write_tsv(full, file.path(ROOT, "02_results", "tf_activity_complete_L3_matrix_long.tsv.gz"), gz = TRUE)

activity_matrix <- reshape(full[, c("source", "analysis_id", "score")], idvar = "source", timevar = "analysis_id", direction = "wide")
names(activity_matrix) <- sub("^score\\.", "", names(activity_matrix))
names(activity_matrix)[1] <- "TF"
write_tsv(activity_matrix, file.path(ROOT, "02_results", "L3_RECEIVER_TF_ACTIVITY_MATRIX.tsv"))

# The ULM score is t-like; BH is across all TF-by-state tests. This is a target-regression statistic,
# not an independent donor-level test. Select only empirically supported TFs; never pad the count.
tf_rank <- aggregate(
  cbind(abs_score = abs(activity$score), aligned = activity$n_direction_concordant_DE_regulon_targets,
        nichenet_overlap = activity$n_targets_overlapping_FIG3D_selected_targets) ~ source,
  data = activity,
  FUN = max,
  na.rm = TRUE
)
tf_min_q <- aggregate(q_value_global_BH ~ source, data = activity, FUN = min, na.rm = TRUE)
tf_sig_states <- aggregate(q_value_global_BH ~ source, data = activity, FUN = function(x) sum(x < 0.05, na.rm = TRUE))
names(tf_min_q)[2] <- "minimum_global_q"
names(tf_sig_states)[2] <- "states_global_q_lt_0_05"
tf_summary <- Reduce(function(x, y) merge(x, y, by = "source", all = TRUE), list(tf_rank, tf_min_q, tf_sig_states))
names(tf_summary)[names(tf_summary) == "source"] <- "TF"
tf_summary$has_clear_ULM_signal <- tf_summary$states_global_q_lt_0_05 > 0 & tf_summary$abs_score >= 2
tf_summary <- tf_summary[order(!tf_summary$has_clear_ULM_signal, tf_summary$minimum_global_q, -tf_summary$abs_score, -tf_summary$aligned, -tf_summary$nichenet_overlap), , drop = FALSE]
candidate <- tf_summary[tf_summary$has_clear_ULM_signal, , drop = FALSE]
if (nrow(candidate) > 20) candidate <- candidate[seq_len(20), , drop = FALSE]
selected_tfs <- candidate$TF
write_tsv(tf_summary, file.path(ROOT, "02_results", "tf_selection_rank_all.tsv"))
write_tsv(candidate, file.path(ROOT, "02_results", "selected_TFs_and_selection_evidence.tsv"))

plot_data <- full[full$source %in% selected_tfs, , drop = FALSE]
plot_data$TF <- plot_data$source
plot_data$state_order <- match(plot_data$analysis_id, states$analysis_id)
plot_data$state_plot_label <- states$plot_label[match(plot_data$analysis_id, states$analysis_id)]
plot_data$module <- states$module[match(plot_data$analysis_id, states$analysis_id)]
plot_data$display_activity <- ifelse(is.finite(plot_data$score), plot_data$score, NA_real_)
plot_data$dot_size_concordant_targets <- ifelse(is.finite(plot_data$score), plot_data$n_direction_concordant_DE_regulon_targets, NA_real_)
plot_data <- plot_data[order(match(plot_data$TF, selected_tfs), plot_data$state_order), , drop = FALSE]
write_tsv(plot_data, file.path(ROOT, "02_results", "Figure3F_dotplot_data.tsv"))

# Exact per-state tested-gene counts, regulon support and expression-direction provenance.
regulon_counts <- do.call(rbind, lapply(states$analysis_id, function(id) {
  s <- support[support$analysis_id == id, , drop = FALSE]
  data.frame(analysis_id = id, n_TFs_with_ge10_targets = sum(s$n_regulon_targets_tested >= 10),
             min_targets_among_eligible_TFs = min(s$n_regulon_targets_tested[s$n_regulon_targets_tested >= 10]),
             max_targets = max(s$n_regulon_targets_tested), stringsAsFactors = FALSE)
}))
write_tsv(regulon_counts, file.path(ROOT, "02_results", "regulon_coverage_by_L3.tsv"))

# Figure: one dot plot, nine frozen L3 states under the three L2-family modules.
library(ggplot2)
state_levels <- states$plot_label
tf_levels <- rev(selected_tfs)
module_col <- c("MIF-to-Macrophage" = "#F4C7C3", "MIF-to-Dendritic cell" = "#E7C8E4", "MDK-to-Fibroblast / CAF" = "#C7DFF2")
header <- data.frame(state_plot_label = factor(states$plot_label, levels = state_levels),
                     module = factor(states$module, levels = names(module_col)),
                     y_header = "MODULE", stringsAsFactors = FALSE)
module_header <- header[match(c(2, 5, 8), seq_len(nrow(header))), , drop = FALSE]
if (length(selected_tfs)) {
  plot_data$TF <- factor(plot_data$TF, levels = tf_levels)
  plot_data$state_plot_label <- factor(plot_data$state_plot_label, levels = state_levels)
  p <- ggplot() +
    geom_tile(data = header, aes(x = state_plot_label, y = y_header, fill = module), color = "white", linewidth = 0.5, height = 0.86) +
    geom_text(data = module_header, aes(x = state_plot_label, y = y_header, label = module), fontface = "bold", size = 2.4, color = "#222222") +
    geom_point(data = plot_data, aes(x = state_plot_label, y = TF, color = display_activity, size = dot_size_concordant_targets), alpha = 0.95, na.rm = TRUE) +
    geom_vline(xintercept = c(3.5, 6.5), color = "#6B7280", linewidth = 0.45) +
    scale_fill_manual(values = module_col, guide = "none") +
    scale_color_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, name = "Signed ULM\nactivity statistic") +
    scale_size_area(max_size = 6, breaks = pretty(c(0, max(plot_data$dot_size_concordant_targets, na.rm = TRUE)), n = 4),
                    name = "Direction-concordant\nFDR-significant regulon targets") +
    scale_y_discrete(limits = c(tf_levels, "MODULE"), labels = function(x) ifelse(x == "MODULE", "", x), drop = FALSE) +
    scale_x_discrete(limits = state_levels, labels = function(x) vapply(x, function(z) paste(strwrap(z, width = 16), collapse = "\n"), character(1))) +
    labs(title = "Figure 3F | Transcription-factor activity in frozen L3 receiver states",
         subtitle = paste0("DoRothEA A–C signed regulons + ULM; selected TFs: ", length(selected_tfs),
                           ". Activity is relative to each state’s R2 same-lineage comparator."),
         x = NULL, y = NULL,
         caption = "Color: signed ULM t-statistic on the full tested-gene logFC vector. Dot size: FDR<0.05 tested regulon targets directionally concordant with the inferred activity. Scores are model-based relative activity, not measured TF protein activity or ligand causality.") +
    theme_minimal(base_size = 10, base_family = "sans") +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5, size = 8.2, color = "#20242A"),
          axis.text.y = element_text(size = 8.8, color = "#20242A"), plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 9), plot.caption = element_text(size = 7.4, hjust = 0),
          legend.position = "right", panel.spacing = grid::unit(0.2, "lines"), plot.margin = margin(12, 14, 14, 12),
          axis.ticks = element_blank())
} else {
  header$y_header <- "No TF passed selection"
  p <- ggplot(header, aes(x = state_plot_label, y = y_header, fill = module)) +
    geom_tile(color = "white") + geom_text(aes(label = "No TF passed prespecified ULM selection"), size = 3) +
    scale_fill_manual(values = module_col) + labs(title = "Figure 3F | No TF met the prespecified evidence rule", x = NULL, y = NULL) + theme_minimal()
}

fig_png <- file.path(ROOT, "03_figure", "Figure3F_TF_activity_dotplot.png")
fig_pdf <- file.path(ROOT, "03_figure", "Figure3F_TF_activity_dotplot.pdf")
fig_svg <- file.path(ROOT, "03_figure", "Figure3F_TF_activity_dotplot.svg")
fig_h <- max(6.5, 3.2 + length(selected_tfs) * 0.28)
png_type <- if (capabilities("cairo")) "cairo" else "windows"
grDevices::png(filename = fig_png, width = 16, height = fig_h, units = "in", res = 320, type = png_type, bg = "white")
print(p)
invisible(grDevices::dev.off())
stopifnot(file.exists(fig_png), file.info(fig_png)$size > 0)
ggsave(fig_pdf, p, width = 16, height = fig_h, device = grDevices::cairo_pdf, bg = "white")
ggsave(fig_svg, p, width = 16, height = fig_h, device = grDevices::svg, bg = "white")

cat("All ULM TF-state results:", nrow(activity), "\n")
cat("Unique DoRothEA TFs in full matrix:", length(unique(full$source)), "\n")
cat("Selected TFs:", length(selected_tfs), "\n")
cat("Selected TF names:", if (length(selected_tfs)) paste(selected_tfs, collapse = ", ") else "NONE", "\n")
cat("3E selected target-overlap rows:", nrow(overlap), "\n")
cat("Figure files written:\n", fig_png, "\n", fig_pdf, "\n", fig_svg, "\n")

env_lines <- c(
  "# Environment and resource provenance",
  "",
  paste0("R runtime: ", R.version.string),
  paste0("Bioconductor: ", as.character(BiocManager::version())),
  paste0("DoRothEA package: ", as.character(packageVersion("dorothea"))),
  paste0("decoupleR package: ", as.character(packageVersion("decoupleR"))),
  paste0("ggplot2 package: ", as.character(packageVersion("ggplot2"))),
  paste0("Task-specific isolated R library: ", TASK_LIB),
  "Human regulon resource: dorothea::dorothea_hs packaged dataset.",
  "Retained confidence levels A, B, C; signed mor directions used; zero/invalid mor excluded; duplicate TF-target pairs retain highest confidence.",
  "decoupleR::get_dorothea() was not used because its current wrapper requires optional OmnipathR; the official dorothea_hs dataset from the same installed DoRothEA package was used directly.",
  "ULM was run separately per L3 on the complete finite logFC vector for genes actually tested by the original R2 edgeR model; only state-specific intersections with regulon targets were used.",
  "TFs required at least 10 tested regulon targets. Global BH was applied across all computed TF-by-state ULM p-values for display selection.",
  "Activity scores are the ULM t-statistics. They are not TF protein measurements, per-cell active fractions, or proof that MIF/MDK directly activates a TF.",
  "The concept-match ZIP named in the user instruction was not found in the specified E: roots. The nine exact states, analysis IDs, and order were taken from the explicit instruction and verified against the frozen R2 hierarchy/label map.",
  "No H5AD, clinical outcome, new clustering, relabeling, NicheNet, CellChat, or LIANA analysis was performed."
)
writeLines(env_lines, file.path(ROOT, "05_review", "ENVIRONMENT_AND_RESOURCES.md"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(ROOT, "05_review", "SESSION_INFO.txt"), useBytes = TRUE)
cat("UTC end:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
sink(type = "message")
sink()
close(log_con)
