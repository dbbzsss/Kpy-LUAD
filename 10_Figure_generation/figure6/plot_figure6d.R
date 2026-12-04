args <- commandArgs(trailingOnly = TRUE)
root <- "external_data/KPY_FIG6_DEF_MULTIAGENT_FINAL_ANALYSIS_20261105T104019Z/01_AGENT_A_FIG6D"
if (!dir.exists(root)) root <- sub("^external_data/多模态数据探索/", "external_data/input_path_required", root)
if (!dir.exists(root)) stop("Assigned output root is not accessible.")

input_file <- file.path(root, "results", "FIG6D_PLOTTING_DATA.tsv")
fig_dir <- file.path(root, "figures")
log_dir <- file.path(root, "logs")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "FIG6D_PLOT_RENDER.log")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)
cat("FIG6D plot render started:", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("Output root:", normalizePath(root, winslash = "/", mustWork = TRUE), "\n")
cat("R:", R.version.string, "\n")

required <- c("ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required task runtime package(s) unavailable: ", paste(missing, collapse = ", "))

plot_data <- read.delim(input_file, check.names = FALSE, stringsAsFactors = FALSE)
required_cols <- c("drug_name", "drug_id", "spearman_rho", "p_value_two_sided", "fdr_bh", "n_valid_patients")
if (!all(required_cols %in% names(plot_data))) stop("Plot data missing required fields.")
plot_data$rho <- plot_data$spearman_rho
plot_data$p_value <- plot_data$p_value_two_sided
plot_data$p_adjusted <- plot_data$fdr_bh
plot_data$n <- plot_data$n_valid_patients
expected_ids <- c(1086L, 1007L, 1917L, 1179L, 1936L)
expected_names <- c("BI-2536", "Docetaxel", "AZD6738", "MK-1775", "Savolitinib")
if (nrow(plot_data) != 5L || !identical(as.integer(plot_data$drug_id), expected_ids) ||
    !identical(as.character(plot_data$drug_name), expected_names)) {
  stop("Plot data do not match the frozen five-drug roster/order.")
}
if (any(plot_data$n != 504L) || any(!is.finite(plot_data$rho)) || any(!is.finite(plot_data$p_adjusted))) {
  stop("Invalid n or non-finite association statistics in plot data.")
}
outputs <- file.path(fig_dir, c("FIGURE6D.png", "FIGURE6D.pdf", "FIGURE6D.svg", "FIGURE6D.tiff"))
replace_existing <- "--replace-agent-figures" %in% args
if (any(file.exists(outputs)) && !replace_existing) stop("Refusing to overwrite an existing figure output.")
if (any(file.exists(outputs)) && replace_existing) {
  cat("Replacing prior partial exports produced by this script's first failed render attempt.\n")
}

plot_data$drug_label <- factor(paste0(plot_data$drug_name, " (", plot_data$drug_id, ")"),
                               levels = rev(paste0(expected_names, " (", expected_ids, ")")))
plot_data$bh_label <- ifelse(plot_data$p_adjusted < 0.001, "BH FDR < 0.001", "BH FDR ≥ 0.001")
plot_data$bh_label <- factor(plot_data$bh_label, levels = c("BH FDR < 0.001", "BH FDR ≥ 0.001"))
x_limits <- c(min(-0.50, min(plot_data$rho) - 0.15), 0.05)
x_breaks <- pretty(x_limits, n = 6)
p <- ggplot2::ggplot(plot_data, ggplot2::aes(y = drug_label, x = rho)) +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.55, colour = "#6B7280", linetype = "dashed") +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = rho, yend = drug_label),
                        linewidth = 1.05, colour = "#8C9299", lineend = "round") +
  ggplot2::geom_point(ggplot2::aes(colour = bh_label, shape = bh_label), size = 3.25, stroke = 0.65) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("rho = %.3f", rho)),
                     hjust = ifelse(plot_data$rho < 0, 1.12, -0.12),
                     size = 3.15, colour = "#202124", show.legend = FALSE) +
  ggplot2::scale_colour_manual(values = c("BH FDR < 0.001" = "#0072B2", "BH FDR ≥ 0.001" = "#595959"),
                               name = "Multiple-testing status") +
  ggplot2::scale_shape_manual(values = c("BH FDR < 0.001" = 16, "BH FDR ≥ 0.001" = 17),
                              name = "Multiple-testing status") +
  ggplot2::scale_x_continuous(limits = x_limits,
                              breaks = x_breaks,
                              expand = ggplot2::expansion(mult = c(0, 0))) +
  ggplot2::labs(title = "Predicted drug-response association",
                subtitle = "Spearman rho with KpySig score; n = 504 per drug; BH across all 198 drugs",
                x = "Spearman correlation (rho)", y = NULL,
                caption = "Predicted response values; association is not clinical efficacy.") +
  ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3.2)),
                  shape = "none") +
  ggplot2::theme_minimal(base_size = 10.5, base_family = "sans") +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 14, face = "bold", colour = "#17212B", margin = ggplot2::margin(b = 4)),
    plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#374151", margin = ggplot2::margin(b = 12)),
    axis.title.x = ggplot2::element_text(size = 10, face = "bold", margin = ggplot2::margin(t = 8)),
    axis.text.x = ggplot2::element_text(size = 9, colour = "#30343B"),
    axis.text.y = ggplot2::element_text(size = 10, colour = "#202124", margin = ggplot2::margin(r = 8)),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_line(colour = "#E4E7EB", linewidth = 0.45),
    legend.position = "bottom",
    legend.title = ggplot2::element_text(size = 8.7, face = "bold"),
    legend.text = ggplot2::element_text(size = 8.5),
    plot.caption = ggplot2::element_text(size = 8, colour = "#4B5563", hjust = 0, margin = ggplot2::margin(t = 10)),
    plot.margin = ggplot2::margin(12, 16, 10, 12)
  )

width_mm <- 183
height_mm <- 92
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
bitmap_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType")
grDevices::png(outputs[1], width = width_mm, height = height_mm, units = "mm", res = 600,
               bg = "white", type = bitmap_type)
print(p)
grDevices::dev.off()
if (capabilities("cairo")) {
  ggplot2::ggsave(outputs[2], plot = p, device = grDevices::cairo_pdf, width = width_in, height = height_in,
                  units = "in", bg = "white")
} else {
  ggplot2::ggsave(outputs[2], plot = p, device = grDevices::pdf, width = width_in, height = height_in,
                  units = "in", useDingbats = FALSE, bg = "white")
}
ggplot2::ggsave(outputs[3], plot = p, device = grDevices::svg, width = width_in, height = height_in,
                units = "in", bg = "white")
grDevices::tiff(outputs[4], width = width_mm, height = height_mm, units = "mm", res = 600,
                compression = "lzw", bg = "white", type = bitmap_type)
print(p)
grDevices::dev.off()

sizes <- file.info(outputs)$size
if (any(is.na(sizes) | sizes <= 0)) stop("One or more figure exports are empty.")
cat("Export devices: base grDevices::png 600 dpi; Cairo/base PDF; grDevices::svg; base grDevices::tiff 600 dpi LZW\n")
cat("Canvas: ", width_mm, " x ", height_mm, " mm (", sprintf("%.4f", width_in), " x ",
    sprintf("%.4f", height_in), " in)\n", sep = "")
cat("Outputs (bytes):\n")
print(data.frame(file = basename(outputs), bytes = sizes))
cat("Roster IDs:", paste(plot_data$drug_id, collapse = ", "), "\n")
cat("FIG6D plot render completed:", format(Sys.time(), tz = "UTC"), "UTC\n")
