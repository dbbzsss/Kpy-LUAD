# KPY-PLK4-VKO publication-style figures. All figures use frozen outputs only.
# Run through external_data/AI_global_env/run_Rscript.ps1.

options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(grid))

args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
script_arg <- gsub("\\\\", "/", script_arg)
script_dir <- dirname(script_arg)
task_root <- dirname(script_dir)
response_dir <- file.path(task_root, "04_KPY_RESPONSE", "RESULTS")
state_dir <- file.path(task_root, "05_STATE_COMPARISON", "DERIVED_SUMMARIES")
figure_dir <- file.path(task_root, "06_FIGURES")
plotdata_dir <- file.path(figure_dir, "plotting_data")
dir.create(plotdata_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) {
  if (!file.exists(path)) stop("Required frozen result missing: ", path)
  read.delim(path, check.names = FALSE, na.strings = c("", "NA"), quote = "")
}
read_tsv_gz <- function(path) {
  if (!file.exists(path)) stop("Required frozen result missing: ", path)
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.delim(con, check.names = FALSE, na.strings = c("", "NA"), quote = "")
}
write_plot_data <- function(x, name) {
  write.table(x, file.path(plotdata_dir, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
}
theme_paper <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = base_size + 1,
                                    margin = margin(b = 5)),
          plot.subtitle = element_text(size = base_size - 1, color = "#505050",
                                       margin = margin(b = 6)),
          axis.title = element_text(size = base_size),
          axis.text = element_text(size = base_size - 1, color = "#202020"),
          strip.background = element_rect(fill = "#F2F4F6", colour = NA),
          strip.text = element_text(face = "bold", size = base_size - 1),
          legend.title = element_text(size = base_size - 1),
          legend.text = element_text(size = base_size - 2),
          plot.margin = margin(8, 10, 8, 8))
}
save_formats <- function(plot, stem, width = 190, height = 125) {
  devices <- list(
    png = function(path) grDevices::png(path, width = width, height = height,
      units = "mm", res = 600, bg = "white"),
    pdf = function(path) grDevices::cairo_pdf(path, width = width/25.4,
      height = height/25.4, family = "sans", bg = "white"),
    svg = function(path) grDevices::svg(path, width = width/25.4,
      height = height/25.4, family = "sans", bg = "white"),
    tiff = function(path) grDevices::tiff(path, width = width, height = height,
      units = "mm", res = 600, compression = "lzw", bg = "white")
  )
  for (ext in names(devices)) {
    path <- file.path(figure_dir, paste0(stem, ".", ext))
    devices[[ext]](path)
    print(plot)
    grDevices::dev.off()
  }
}

# A — Full-genome network perturbation distances; never label FC as expression FC.
all_gene <- read_tsv_gz(file.path(response_dir, "RESULT_MAPPING_ALL_GENES.tsv.gz"))
stopifnot(all(c("analysis", "seed", "distance") %in% names(all_gene)))
if (!"gene_symbol" %in% names(all_gene)) all_gene$gene_symbol <- all_gene$gene
if (!"KPY313_member" %in% names(all_gene)) all_gene$KPY313_member <- FALSE
all_a <- all_gene[all_gene$analysis == "MAIN_ALL", ]
all_a$distance <- as.numeric(all_a$distance)
agg_cols <- intersect(c("KPY313_member", "special_gene", "PLK4_KO_target"), names(all_a))
gene_ids <- unique(all_a$gene_symbol)
ranked <- do.call(rbind, lapply(gene_ids, function(g) {
  z <- all_a[all_a$gene_symbol == g, ]
  out <- data.frame(gene_symbol = g,
                    distance_mean_3seed = mean(z$distance, na.rm = TRUE),
                    seed_n = sum(is.finite(z$distance)))
  for (nm in agg_cols) out[[nm]] <- z[[nm]][1]
  out
}))
ranked <- ranked[order(ranked$distance_mean_3seed, decreasing = TRUE), ]
ranked$rank <- seq_len(nrow(ranked))
positive_distances <- ranked$distance_mean_3seed[is.finite(ranked$distance_mean_3seed) &
                                                   ranked$distance_mean_3seed > 0]
if (!length(positive_distances)) stop("No positive network distances to plot")
zero_floor <- min(positive_distances) / 10
ranked$distance_zero_for_plot <- !is.finite(ranked$distance_mean_3seed) |
                                  ranked$distance_mean_3seed <= 0
ranked$distance_plot <- ifelse(ranked$distance_zero_for_plot, zero_floor,
                               ranked$distance_mean_3seed)
ranked$highlight <- ifelse(ranked$gene_symbol == "PLK4", "PLK4 target",
  ifelse(ranked$gene_symbol %in% c("HAT1", "EP300", "SIRT3"), "Kpy regulator",
  ifelse(ranked$KPY313_member %in% TRUE, "Frozen KPY313", "Other genes")))
ranked$highlight <- factor(ranked$highlight,
  levels = c("Other genes", "Frozen KPY313", "Kpy regulator", "PLK4 target"))
write_plot_data(ranked, "VKO_A_ranked_network_distance.tsv")
pA <- ggplot(ranked, aes(rank, distance_plot, colour = highlight)) +
  geom_point(size = 0.75, alpha = 0.72) +
  scale_colour_manual(values = c("Other genes" = "#C7CDD3",
    "Frozen KPY313" = "#2686A5", "Kpy regulator" = "#D9902F",
    "PLK4 target" = "#8B2C3B"), drop = FALSE) +
  scale_y_log10(breaks = scales::breaks_log(n = 5),
                labels = scales::label_scientific(digits = 1)) +
  labs(title = "PLK4 virtual knockout: predicted network perturbation",
       subtitle = "Three-seed mean scTenifoldKnk distance; not expression fold change",
       x = "Genes ranked by predicted network distance",
       y = "Mean network perturbation distance (log scale)", colour = NULL,
       caption = if (any(ranked$distance_zero_for_plot))
         paste0("Zero-distance genes are shown at the plotting floor (", format(zero_floor, scientific = TRUE), ")")
       else NULL) +
  theme_paper(9) + theme(legend.position = "top")
save_formats(pA, "VKO_A", 190, 112)

# B — Matched gene-set null distributions for frozen KPY313.
null_dist <- read_tsv_gz(file.path(response_dir, "MATCHED_RANDOM_SET_DISTRIBUTION.tsv.gz"))
null_compare <- read_tsv(file.path(response_dir, "MATCHED_RANDOM_SET_COMPARISON.tsv"))
null_plot <- null_dist[null_dist$analysis %in% c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW"), ]
null_plot$mean_distance <- as.numeric(null_plot$mean_distance)
observed <- null_compare[null_compare$analysis %in% c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW") &
                           null_compare$metric == "mean_distance", ]
observed$KPY313_observed_value <- as.numeric(observed$KPY313_observed_value)
observed$analysis <- factor(observed$analysis,
  levels = c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW"),
  labels = c("All malignant epithelial", "High-upKpy", "Low-upKpy"))
null_plot$analysis <- factor(null_plot$analysis,
  levels = c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW"),
  labels = c("All malignant epithelial", "High-upKpy", "Low-upKpy"))
write_plot_data(null_plot, "VKO_B_matched_null_distribution.tsv")
write_plot_data(observed, "VKO_B_observed_statistics.tsv")
pB <- ggplot(null_plot, aes(mean_distance)) +
  geom_histogram(bins = 35, fill = "#BFC8D0", colour = "white", linewidth = 0.2) +
  geom_vline(data = observed, aes(xintercept = KPY313_observed_value),
             colour = "#9B3342", linewidth = 0.8) +
  facet_wrap(~analysis, scales = "free", nrow = 1) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
                     labels = scales::label_scientific(digits = 2)) +
  labs(title = "KPY313 network perturbation versus matched gene-set nulls",
       subtitle = "Each null set matches evaluable gene count and prespecified gene/network properties; 1,000 sets",
       x = "Mean network perturbation distance (three-seed average)",
       y = "Matched sets", caption = "Red line: observed KPY313 mean; gene-set null comparison.") +
  theme_paper(8.5) + theme(legend.position = "none", strip.text = element_text(size = 8))
save_formats(pB, "VKO_B", 190, 106)

# C — Predicted direction counts and frozen pathway rank tests.
set_sum <- read_tsv(file.path(response_dir, "KPY313_SET_SUMMARY_PER_SEED.tsv"))
direction <- do.call(rbind, lapply(unique(set_sum$analysis), function(a) {
  z <- set_sum[set_sum$analysis == a, ]
  data.frame(analysis = a,
             direction = c("Predicted down", "Predicted up", "Unassigned"),
             n = c(mean(as.numeric(z$software_direction_down_count)),
                   mean(as.numeric(z$software_direction_up_count)),
                   mean(as.numeric(z$software_direction_assigned_count -
                                     z$software_direction_down_count -
                                     z$software_direction_up_count))))
}))
direction$analysis <- factor(direction$analysis,
  levels = c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW", "STUDY_GSE189357_HIGH",
             "STUDY_GSE189357_LOW", "STUDY_KAP241022_HIGH", "STUDY_KAP241022_LOW"),
  labels = c("Pooled all", "Pooled High", "Pooled Low", "GSE189357 High",
             "GSE189357 Low", "KAP241022 High", "KAP241022 Low"))
pathways <- read_tsv(file.path(response_dir, "FROZEN_PATHWAY_RANKED_DISTANCE_3SEED.tsv"))
pathways <- pathways[pathways$seed == "MEAN_3_SEEDS" &
  pathways$analysis %in% c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW"), ]
pathways$rank_AUC <- as.numeric(pathways$rank_AUC)
pathways$q_BH_global_all_analysis_pathway_tests <- as.numeric(pathways$q_BH_global_all_analysis_pathway_tests)
pathways$analysis <- factor(pathways$analysis,
  levels = c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW"),
  labels = c("All malignant epithelial", "High-upKpy", "Low-upKpy"))
write_plot_data(direction, "VKO_C_direction_counts.tsv")
write_plot_data(pathways, "VKO_C_frozen_pathway_tests.tsv")
pC1 <- ggplot(direction[direction$analysis %in% c("Pooled all", "Pooled High", "Pooled Low"), ],
              aes(analysis, n, fill = direction)) +
  geom_col(width = 0.67) +
  scale_fill_manual(values = c("Predicted down" = "#347DA2", "Predicted up" = "#C75A55",
                               "Unassigned" = "#C8CDD2")) +
  labs(x = NULL, y = NULL, fill = NULL,
       title = "Predicted direction across three seeds") + theme_paper(8) +
  theme(legend.position = "top", axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.margin = margin(7, 10, 2, 18))
pC2 <- ggplot(pathways, aes(rank_AUC, reorder(pathway_label, rank_AUC),
                             colour = q_BH_global_all_analysis_pathway_tests)) +
  geom_vline(xintercept = 0.5, colour = "#AAB1B7", linetype = 2) +
  geom_point(size = 2.4) +
  facet_wrap(~analysis, nrow = 1) +
  scale_colour_gradient(low = "#A8434F", high = "#4C78A8",
                        name = "Global BH q") +
  labs(x = "Rank AUC (higher = greater relative network distance)", y = NULL,
       title = "Frozen metabolic and cell-cycle pathway ranks") + theme_paper(7.5) +
  theme(legend.position = "right", strip.text = element_text(size = 7),
        axis.text.y = element_text(size = 6.5))
save_compositeC <- function() {
  for (ext in c("png", "pdf", "svg", "tiff")) {
    dest <- file.path(figure_dir, paste0("VKO_C.", ext))
    if (ext == "png") grDevices::png(dest, width = 190, height = 158, units = "mm", res = 600, bg = "white")
    if (ext == "pdf") grDevices::cairo_pdf(dest, width = 190/25.4, height = 158/25.4, family = "sans", bg = "white")
    if (ext == "svg") grDevices::svg(dest, width = 190/25.4, height = 158/25.4, family = "sans", bg = "white")
    if (ext == "tiff") grDevices::tiff(dest, width = 190, height = 158, units = "mm", res = 600, compression = "lzw", bg = "white")
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 1,
      heights = unit(c(0.95, 1.65), "null"))))
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1)); print(pC1, newpage = FALSE); popViewport()
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1)); print(pC2, newpage = FALSE); popViewport(2)
    grDevices::dev.off()
  }
}
save_compositeC()

# D — State/study-specific enrichment relative to each matched background.
matched <- read_tsv(file.path(state_dir, "PLK4_KPY313_MATCHED_BACKGROUND.tsv"))
matched$mean_observed_over_null <- as.numeric(matched$mean_observed_over_null)
matched$mean_BH_q_primary_14_tests <- as.numeric(matched$mean_BH_q_primary_14_tests)
matched <- matched[matched$analysis %in% c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW",
  "STUDY_GSE189357_HIGH", "STUDY_GSE189357_LOW",
  "STUDY_KAP241022_HIGH", "STUDY_KAP241022_LOW"), ]
matched$state_label <- factor(matched$analysis, levels = c("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW",
  "STUDY_GSE189357_HIGH", "STUDY_GSE189357_LOW",
  "STUDY_KAP241022_HIGH", "STUDY_KAP241022_LOW"),
  labels = c("Pooled: all", "Pooled: High", "Pooled: Low",
             "GSE189357: High", "GSE189357: Low",
             "KAP241022: High", "KAP241022: Low"))
matched$log2_ratio <- log2(matched$mean_observed_over_null)
matched$enrichment_label <- ifelse(matched$mean_BH_q_primary_14_tests < 0.05,
                                   "BH q < 0.05", "Not below q = 0.05")
write_plot_data(matched, "VKO_D_state_matched_background.tsv")
pD <- ggplot(matched, aes(log2_ratio, state_label, colour = enrichment_label)) +
  geom_vline(xintercept = 0, colour = "#666666", linetype = 2, linewidth = 0.5) +
  geom_segment(aes(x = 0, xend = log2_ratio, y = state_label, yend = state_label),
               colour = "#CDD2D7", linewidth = 0.6) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("BH q < 0.05" = "#A8424F", "Not below q = 0.05" = "#557A95")) +
  labs(title = "KPY313 perturbation by upKpy state and study",
       x = "log2(observed / matched-null mean distance)", y = NULL, colour = NULL) +
  theme_paper(9) + theme(legend.position = "top")
save_formats(pD, "VKO_D", 190, 115)

message("Created VKO-A/B/C/D PNG, PDF, SVG and TIFF plus plotting data in ", figure_dir)
