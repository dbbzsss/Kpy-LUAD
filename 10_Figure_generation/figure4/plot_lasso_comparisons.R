CODE_DIR <- "external_data/KPY_FIG4_D2_R1_LASSO_ML_SURVIVAL_20261103T092240Z/08_CODE"
OUT <- "external_data/KPY_FIG4_D2_R1_LASSO_ML_SURVIVAL_20261103T092240Z"
source(file.path(CODE_DIR, "analysis_common.R"))
stopifnot(requireNamespace("ggplot2", quietly = TRUE), requireNamespace("svglite", quietly = TRUE), requireNamespace("ragg", quietly = TRUE))

summary_df <- read_tab(file.path(OUT, "06_COMPARISON/ALL_MODEL_CINDEX_COMPARISON.tsv"))
fold_df <- read_tab(file.path(OUT, "06_COMPARISON/ALL_MODEL_FOLD_PERFORMANCE.tsv"))
fold_df <- fold_df[fold_df$split == "OUTER_HELDOUT_VALIDATION", , drop = FALSE]
model_order <- c("D2_RSF_222", "D2_GBM_222", "D2_CoxBoost_222", "LASSO_Cox_lambda.min", "LASSO_Cox_lambda.1se", "LASSO_RSF_lambda.min", "LASSO_RSF_lambda.1se", "LASSO_GBM_lambda.min", "LASSO_GBM_lambda.1se")
model_labels <- c(
  D2_RSF_222 = "D2 RSF | 222 genes",
  D2_GBM_222 = "D2 GBM | 222 genes",
  D2_CoxBoost_222 = "D2 CoxBoost | 222 genes",
  LASSO_Cox_lambda.min = "LASSO-Cox | lambda.min",
  LASSO_Cox_lambda.1se = "LASSO-Cox | lambda.1se",
  LASSO_RSF_lambda.min = "LASSO + RSF | lambda.min",
  LASSO_RSF_lambda.1se = "LASSO + RSF | lambda.1se",
  LASSO_GBM_lambda.min = "LASSO + GBM | lambda.min",
  LASSO_GBM_lambda.1se = "LASSO + GBM | lambda.1se"
)
model_groups <- c(D2_RSF_222 = "D2 baseline", D2_GBM_222 = "D2 baseline", D2_CoxBoost_222 = "D2 baseline",
                  LASSO_Cox_lambda.min = "LASSO-Cox", LASSO_Cox_lambda.1se = "LASSO-Cox",
                  LASSO_RSF_lambda.min = "LASSO + RSF", LASSO_RSF_lambda.1se = "LASSO + RSF",
                  LASSO_GBM_lambda.min = "LASSO + GBM", LASSO_GBM_lambda.1se = "LASSO + GBM")
palette <- c("D2 baseline" = "#59636E", "LASSO-Cox" = "#2F78A8", "LASSO + RSF" = "#C77C35", "LASSO + GBM" = "#7A68A6")
fold_df$model_id <- factor(fold_df$model_id, levels = rev(model_order))
fold_df$model_label <- factor(unname(model_labels[as.character(fold_df$model_id)]), levels = unname(model_labels[rev(model_order)]))
fold_df$model_group <- unname(model_groups[as.character(fold_df$model_id)])
fold_df$fold <- factor(fold_df$fold, levels = c(1, 2, 3))
fold_df <- fold_df[is.finite(fold_df$cindex), , drop = FALSE]

summary_plot <- summary_df[match(model_order, summary_df$model_id), , drop = FALSE]
summary_plot$model_label <- factor(unname(model_labels[summary_plot$model_id]), levels = unname(model_labels[rev(model_order)]))
summary_plot$model_group <- unname(model_groups[summary_plot$model_id])
summary_plot$metric_complete <- ifelse(summary_plot$n_cindex_folds == 3L, "all 3 folds", "observed folds only")
summary_plot$mean_plot <- ifelse(summary_plot$n_cindex_folds == 3L, summary_plot$mean_fold_cindex, summary_plot$mean_observed_fold_cindex)
summary_plot$sd_plot <- vapply(model_order, function(mid) {
  z <- fold_df[as.character(fold_df$model_id) == mid, "cindex", drop = TRUE]
  if (length(z) > 1L) stats::sd(z) else if (length(z) == 1L) 0 else NA_real_
}, numeric(1))
summary_plot$fold_label <- paste0(summary_plot$n_cindex_folds, "/3 folds")
plot_source_c <- fold_df[, c("model_id", "model_label", "model_group", "fold", "cindex", "auc_y3", "n_selected_genes", "status"), drop = FALSE]
plot_source_c <- merge(plot_source_c, summary_plot[, c("model_id", "mean_plot", "sd_plot", "metric_complete", "fold_label")], by = "model_id", all.x = TRUE, sort = FALSE)
plot_source_c$model_label <- factor(unname(model_labels[as.character(plot_source_c$model_id)]), levels = unname(model_labels[rev(model_order)]))
write_tab(plot_source_c, file.path(OUT, "07_FIGURES/FIGURE_SOURCE_DATA/CINDEX_PLOT_SOURCE.tsv"))
plot_source_auc <- fold_df[, c("model_id", "model_label", "model_group", "fold", "cindex", "auc_y3", "n_selected_genes", "status"), drop = FALSE]
plot_source_auc$plot_metric <- plot_source_auc$auc_y3
plot_source_auc <- merge(plot_source_auc, summary_plot[, c("model_id", "n_auc3_folds", "mean_fold_auc3", "mean_observed_fold_auc3")], by = "model_id", all.x = TRUE, sort = FALSE)
plot_source_auc$complete_label <- ifelse(plot_source_auc$n_auc3_folds == 3L, "all 3 folds", "observed folds only")
write_tab(plot_source_auc, file.path(OUT, "07_FIGURES/FIGURE_SOURCE_DATA/AUC3_PLOT_SOURCE.tsv"))

theme_pub <- ggplot2::theme_classic(base_size = 7.2, base_family = "sans") +
  ggplot2::theme(
    axis.text = ggplot2::element_text(colour = "#222222", size = 7.1),
    axis.title = ggplot2::element_text(colour = "#222222", size = 7.8),
    axis.line = ggplot2::element_line(linewidth = 0.35, colour = "#333333"),
    axis.ticks = ggplot2::element_line(linewidth = 0.3, colour = "#333333"),
    legend.position = "bottom", legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = 6.8),
    legend.key.width = grid::unit(9, "pt"),
    plot.title = ggplot2::element_text(size = 8.5, face = "bold", hjust = 0),
    plot.subtitle = ggplot2::element_text(size = 7, colour = "#555555"),
    plot.caption = ggplot2::element_text(size = 6.3, hjust = 0, colour = "#555555", margin = ggplot2::margin(t = 5)),
    plot.margin = ggplot2::margin(6, 8, 5, 6)
  )

make_plot <- function(metric, metric_label, file_stub) {
  col <- if (metric == "cindex") "cindex" else "auc_y3"
  mean_col <- if (metric == "cindex") "mean_fold_cindex" else "mean_fold_auc3"
  observed_mean_col <- if (metric == "cindex") "mean_observed_fold_cindex" else "mean_observed_fold_auc3"
  n_metric_col <- if (metric == "cindex") "n_cindex_folds" else "n_auc3_folds"
  dd <- fold_df[is.finite(fold_df[[col]]), , drop = FALSE]
  dd$plot_value <- dd[[col]]
  ss <- summary_plot
  ss$mean_plot <- ifelse(ss[[n_metric_col]] == 3L, ss[[mean_col]], ss[[observed_mean_col]])
  ss$sd_plot <- vapply(model_order, function(mid) {
    z <- dd[as.character(dd$model_id) == mid, col, drop = TRUE]
    if (length(z) > 1L) stats::sd(z) else if (length(z) == 1L) 0 else NA_real_
  }, numeric(1))
  ss <- ss[is.finite(ss$mean_plot), , drop = FALSE]
  ss$complete_label <- ifelse(ss[[n_metric_col]] == 3L, "all 3 folds", "observed folds only")
  ss$label <- factor(unname(model_labels[ss$model_id]), levels = unname(model_labels[rev(model_order)]))
  dd$label <- factor(unname(model_labels[as.character(dd$model_id)]), levels = unname(model_labels[rev(model_order)]))
  dd$group <- unname(model_groups[as.character(dd$model_id)])
  ss$group <- unname(model_groups[ss$model_id])
  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.35, colour = "#A7ADB4") +
    ggplot2::geom_point(data = dd, ggplot2::aes(x = label, y = plot_value, colour = group, shape = fold),
                        position = ggplot2::position_jitter(width = 0.08, height = 0), size = 1.65, alpha = 0.9, stroke = 0.25) +
    ggplot2::geom_errorbar(data = ss, ggplot2::aes(x = label, ymin = mean_plot - sd_plot, ymax = mean_plot + sd_plot),
                           width = 0.13, linewidth = 0.45, colour = "#23272B") +
    ggplot2::geom_point(data = ss, ggplot2::aes(x = label, y = mean_plot, fill = complete_label),
                        shape = 23, size = 2.55, colour = "#23272B", stroke = 0.55, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = palette, drop = FALSE) +
    ggplot2::scale_shape_manual(values = c("1" = 21, "2" = 22, "3" = 24), name = "Outer fold") +
    ggplot2::scale_fill_manual(values = c("all 3 folds" = "#23272B", "observed folds only" = "white")) +
    ggplot2::scale_y_continuous(limits = c(0.35, 0.82), breaks = seq(0.4, 0.8, by = 0.1), expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::labs(title = paste0("TCGA three-fold held-out ", metric_label),
                  x = NULL, y = metric_label,
                  colour = "Method", shape = "Outer fold",
                  caption = "Fold markers: outer-fold estimates; diamonds: mean (SD); open = incomplete.\nEmpty LASSO sets use constant LASSO-Cox risk; RSF/GBM were not fit.") +
    theme_pub
  base <- file.path(OUT, "07_FIGURES", file_stub)
  ggplot2::ggsave(paste0(base, ".pdf"), p, device = grDevices::cairo_pdf, width = 7.2, height = 4.7, units = "in", bg = "white")
  ggplot2::ggsave(paste0(base, ".svg"), p, device = svglite::svglite, width = 7.2, height = 4.7, units = "in", bg = "white")
  grDevices::png(paste0(base, ".png"), width = 7.2, height = 4.7, units = "in", res = 600, type = "cairo", bg = "white")
  print(p)
  grDevices::dev.off()
  grDevices::tiff(paste0(base, ".tiff"), width = 7.2, height = 4.7, units = "in", res = 600, compression = "lzw", bg = "white")
  print(p)
  grDevices::dev.off()
  p
}

plot_c <- make_plot("cindex", "Harrell C-index", "LASSO_ML_CINDEX_COMPARISON")
plot_auc <- make_plot("auc3", "3-year IPCW AUC", "LASSO_ML_3YEAR_AUC_COMPARISON")
log_msg("FIGURES_CREATED_IN_R", "C-index", "3-year-IPCW-AUC")
