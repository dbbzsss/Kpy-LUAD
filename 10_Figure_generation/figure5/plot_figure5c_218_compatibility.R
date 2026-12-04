.libPaths(c("external_data/KPY_FIG4_D2_20261103T031620Z", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
})

root <- "external_data/KPY_FIG5_D2_IMMUNOTHERAPY_RESPONSE_COHORTS_20261104T034517Z"
out <- file.path(root, "09_218_FEATURE_COMPATIBILITY")
fig_dir <- file.path(out, "FIGURE5C_218_FEATURE_MODEL")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
read_tsv <- function(path) fread(path, sep = "\t", data.table = FALSE, check.names = FALSE,
                                 na.strings = c("", "NA"))
write_tsv <- function(x, path) fwrite(x, path, sep = "\t", na = "", quote = FALSE)

gse <- read_tsv(file.path(out, "RSF_218_SHARED_FEATURE_PATIENT_PREDICTIONS.tsv"))
gse <- gse[gse$cohort == "GSE126044", , drop = FALSE]
prj <- read_tsv(file.path(root, "04_RSF_PROJECTION/PRJEB23709_RSF_PREDICTIONS.tsv.gz"))
prj <- prj[prj$sample_timing == "pre-treatment" & prj$prediction_status == "PROJECTED_FROZEN_RSF", , drop = FALSE]
if (nrow(gse) != 16L || nrow(prj) != 73L || anyDuplicated(gse$patient_id) || anyDuplicated(prj$patient_id)) {
  stop("Figure5C panel rosters failed patient-level uniqueness/count checks")
}

gse$panel_title <- "GSE126044 | NSCLC\n218-gene TCGA refit"
gse$model_caption <- "218-gene compatibility refit"
prj$panel_title <- "PRJEB23709 | melanoma\nfrozen 222-gene RSF"
prj$model_caption <- "Frozen 222-gene RSF"
plot_dat <- rbind(
  gse[, c("cohort", "patient_id", "response_group", "RSF_risk_score", "panel_title", "model_caption"), drop = FALSE],
  prj[, c("cohort", "patient_id", "response_group", "RSF_risk_score", "panel_title", "model_caption"), drop = FALSE]
)
if (any(!is.finite(plot_dat$RSF_risk_score)) || any(!plot_dat$response_group %in% c("R", "NR"))) stop("Nonfinite score or unresolved response in figure input")
plot_dat$response_group <- factor(plot_dat$response_group, levels = c("NR", "R"))
plot_dat$panel_title <- factor(plot_dat$panel_title,
                               levels = c("GSE126044 | NSCLC\n218-gene TCGA refit", "PRJEB23709 | melanoma\nfrozen 222-gene RSF"))

auc_delong <- function(score, response) {
  pos <- score[response == "NR"]; neg <- score[response == "R"]
  phi <- outer(pos, neg, function(a, b) ifelse(a > b, 1, ifelse(a == b, .5, 0)))
  auc <- mean(phi); v10 <- rowMeans(phi); v01 <- colMeans(phi)
  se <- sqrt(max(stats::var(v10) / length(pos) + stats::var(v01) / length(neg), 0))
  c(auc = auc, lower = max(0, auc - qnorm(.975) * se), upper = min(1, auc + qnorm(.975) * se))
}
anno <- do.call(rbind, lapply(split(plot_dat, plot_dat$panel_title), function(d) {
  nr <- sum(d$response_group == "NR"); r <- sum(d$response_group == "R")
  p <- stats::wilcox.test(d$RSF_risk_score[d$response_group == "NR"],
                          d$RSF_risk_score[d$response_group == "R"], exact = FALSE, correct = TRUE)$p.value
  ac <- auc_delong(d$RSF_risk_score, as.character(d$response_group))
  rr <- diff(range(d$RSF_risk_score)); if (!is.finite(rr) || rr == 0) rr <- 1
  data.frame(panel_title = d$panel_title[1],
             label = sprintf("NR AUC %.2f\n95%% CI %.2f-%.2f\nWilcoxon P = %.3f\nn = %d NR, %d R",
                             ac["auc"], ac["lower"], ac["upper"], p, nr, r),
             y = max(d$RSF_risk_score) + .12 * rr, stringsAsFactors = FALSE)
}))
counts <- as.data.frame(table(plot_dat$panel_title, plot_dat$response_group), stringsAsFactors = FALSE)
names(counts) <- c("panel_title", "response_group", "n")
counts$n <- as.integer(counts$n)
write_tsv(plot_dat, file.path(fig_dir, "FIGURE5C_R1_PANEL_SOURCE_DATA.tsv"))
write_tsv(anno, file.path(fig_dir, "FIGURE5C_R1_PANEL_ANNOTATIONS.tsv"))
write_tsv(counts, file.path(fig_dir, "FIGURE5C_R1_GROUP_COUNTS.tsv"))

fill_pal <- c(NR = "#AFC6DF", R = "#E5B2C1")
point_pal <- c(NR = "#456A8A", R = "#9E526A")
p <- ggplot(plot_dat, aes(x = response_group, y = RSF_risk_score, fill = response_group)) +
  geom_boxplot(width = .52, linewidth = .45, colour = "#252525", outlier.shape = NA,
               alpha = .94, median.linewidth = .55) +
  geom_point(aes(colour = response_group),
             position = position_jitter(width = .09, height = 0, seed = 20261104),
             size = 1.45, alpha = .76, stroke = 0) +
  geom_text(data = anno, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE,
            family = "Arial", size = 2.55, lineheight = .98, colour = "#30343A", vjust = 0) +
  facet_wrap(~panel_title, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = fill_pal, guide = "none") +
  scale_colour_manual(values = point_pal, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(.06, .25))) +
  labs(x = NULL, y = "Model-specific risk score") +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 8.1, face = "bold", colour = "#242A30", margin = margin(b = 4)),
    axis.title.y = element_text(size = 8, margin = margin(r = 5)),
    axis.text = element_text(size = 7.3, colour = "#252525"),
    axis.line = element_line(linewidth = .38, colour = "#252525"),
    axis.ticks = element_line(linewidth = .35, colour = "#252525"),
    panel.spacing = grid::unit(12, "mm"),
    plot.margin = margin(6, 8, 6, 8)
  )

stem <- file.path(fig_dir, "Figure5C_R1_MODEL_SPECIFIC_EXPLORATORY")
w <- 190 / 25.4; h <- 88 / 25.4
svglite::svglite(paste0(stem, ".svg"), width = w, height = h); print(p); grDevices::dev.off()
grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = "Arial"); print(p); grDevices::dev.off()
grDevices::png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 600, type = "cairo"); print(p); grDevices::dev.off()
grDevices::tiff(paste0(stem, ".tiff"), width = w, height = h, units = "in", res = 600,
                compression = "lzw", type = "cairo"); print(p); grDevices::dev.off()

writeLines(c(
  "Figure 5C-R1 is an exploratory, model-specific two-panel display.",
  "A: GSE126044 scored by a separately retrained 218-gene compatibility RSF; not the frozen 222-gene model.",
  "B: PRJEB23709 scored by the original frozen 222-gene RSF.",
  "The panels use different model versions and free y-scales; absolute scores must not be compared across panels.",
  "Each point is one unique pretreatment patient; NR is the positive class for the displayed AUC.",
  "The GSE126044 panel has only 16 patients (11 NR, 5 R); all response associations are exploratory and do not establish treatment-benefit prediction."
), file.path(fig_dir, "FIGURE5C_R1_CAPTION_AND_LIMITATIONS.txt"), useBytes = TRUE)
message("Exploratory model-specific Figure 5C panels exported (GSE 218-feature refit; PRJEB frozen 222-feature model).")
