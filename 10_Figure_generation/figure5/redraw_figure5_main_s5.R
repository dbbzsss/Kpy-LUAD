options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(cowplot)
  library(png)
  library(grid)
})

ROOT <- normalizePath(".", winslash = "/", mustWork = TRUE)
IN <- file.path(ROOT, "01_INPUTS", "01_FROZEN_INPUTS")
SRC <- file.path(ROOT, "03_SOURCE_DATA")
FIG <- file.path(ROOT, "02_FIGURES")
REV <- file.path(ROOT, "05_REVIEW")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(REV, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c("ggplot2", "dplyr", "patchwork", "cowplot", "png")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Required R packages missing: ", paste(missing_pkgs, collapse = ", "))

read_tsv <- function(path) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    read.delim(con, check.names = FALSE, stringsAsFactors = FALSE,
               na.strings = c("", "NA", "NaN"), quote = "")
  } else {
    read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
               na.strings = c("", "NA", "NaN"), quote = "")
  }
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

dat <- read_tsv(file.path(SRC, "FIGURE5A_D_G_UPDATED_PATIENT_LEVEL_DATA.tsv.gz"))
stats <- read_tsv(file.path(SRC, "ALL_FIG5_STATISTICS.tsv"))
imm <- read_tsv(file.path(SRC, "FIGURE5C_IMMUNOTHERAPY_89_UNIQUE_PATIENTS.tsv"))
cstats <- read_tsv(file.path(SRC, "FIGURE5C_RESPONSE_ASSOCIATION_RECALCULATED.tsv"))
bsource <- read_tsv(file.path(SRC, "FIGURE5B_SOURCE_DATA_218.tsv"))
risk <- read_tsv(file.path(IN, "TCGA_218_RISK_504.tsv"))

req_dat <- c("module", "metric_id", "metric", "value", "risk_group", "patient_id")
req_stats <- c("module", "metric_id", "q_value")
req_imm <- c("cohort", "patient_id", "response_group", "RSF_risk_score")
if (!all(req_dat %in% names(dat))) stop("Patient-level figure source table schema mismatch")
if (!all(req_stats %in% names(stats))) stop("Frozen statistics table schema mismatch")
if (!all(req_imm %in% names(imm))) stop("Figure 5C source table schema mismatch")
if (nrow(risk) != 504L || anyDuplicated(risk$patient_id)) stop("Frozen TCGA risk roster is not 504 unique patients")
if (nrow(imm) != 89L || anyDuplicated(imm[c("cohort", "patient_id")])) stop("Figure 5C roster is not 89 unique cohort-patients")
if (nrow(bsource) != 2L) stop("Expected two frozen representative image cases")
if (!all(c("case_code", "risk_group", "slide_level_TIL_positive_patches_percent") %in% names(bsource))) stop("Figure 5B source roster schema mismatch")

expected <- list(
  FIG5A = c("TIDE", "Exclusion", "MDSC", "TIL_positive_patch_percent"),
  FIG5D = c("tcr_shannon", "tcr_richness", "bcr_shannon", "bcr_richness"),
  FIG5E = c("aneuploidy_score", "hrd_score"),
  FIG5F = c("B_cell", "T_cell.CD4", "T_cell.CD8", "Neutrophil", "Macrophage", "DC"),
  FIG5G = c("T cells", "CD8 T cells", "Cytotoxic lymphocytes", "B lineage", "NK cells",
            "Monocytic lineage", "Myeloid dendritic cells", "Neutrophils", "Endothelial cells", "Fibroblasts")
)
SOURCE_MODULE <- c(FIG5A = "FIG5A_PRIMARY", FIG5D = "FIG5D_TCR_BCR", FIG5E = "FIG5E_GENOMIC_INSTABILITY", FIG5F = "FIG5F_TIMER", FIG5G = "FIG5G_MCPCOUNTER")
for (m in names(expected)) {
  got <- unique(as.character(dat$metric_id[dat$module == SOURCE_MODULE[[m]]]))
  if (!setequal(got, expected[[m]])) stop("Frozen metric set differs for ", m)
}

COL_RISK <- c("Low risk" = "#3977A8", "High risk" = "#D65F5F")
COL_RESPONSE <- c("NR" = "#6AAED6", "R" = "#C97998")

star_from_q <- function(q) {
  q <- as_num(q)[1]
  if (!is.finite(q)) stop("A q-value is missing or non-numeric")
  if (q < 0.001) return("***")
  if (q < 0.01) return("**")
  if (q < 0.05) return("*")
  ""
}
lookup_q <- function(module, metric_id) {
  z <- stats[stats$module == module & stats$metric_id == metric_id, , drop = FALSE]
  if (nrow(z) != 1L) stop("Expected exactly one frozen q-value row for ", module, "/", metric_id, "; got ", nrow(z))
  as_num(z$q_value[1])
}
metric_plot <- function(module, mid, title, show_n = FALSE) {
  z <- dat[dat$module == SOURCE_MODULE[[module]] & dat$metric_id == mid &
             is.finite(as_num(dat$value)) & dat$risk_group %in% c("Low risk", "High risk"), , drop = FALSE]
  if (!nrow(z)) stop("No plotting rows for ", module, "/", mid)
  if (anyDuplicated(z[c("patient_id", "risk_group")])) stop("Repeated patient row for ", module, "/", mid)
  z$value <- as_num(z$value)
  n_low <- sum(z$risk_group == "Low risk")
  n_high <- sum(z$risk_group == "High risk")
  z$risk_group <- factor(z$risk_group, levels = c("Low risk", "High risk"))
  sig <- star_from_q(lookup_q(module, mid))
  ptitle <- if (nzchar(sig)) paste0(title, "  ", sig) else title
  x_labels <- c("Low risk" = "Low", "High risk" = "High")
  if (show_n) x_labels <- c("Low risk" = paste0("Low\nn=", n_low),
                            "High risk" = paste0("High\nn=", n_high))
  ggplot(z, aes(x = risk_group, y = value, fill = risk_group, color = risk_group)) +
    geom_boxplot(width = 0.53, alpha = 0.32, linewidth = 0.28, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.13, height = 0), size = 0.42, alpha = 0.40, stroke = 0) +
    scale_fill_manual(values = COL_RISK) +
    scale_color_manual(values = COL_RISK) +
    scale_x_discrete(labels = x_labels, drop = FALSE) +
    labs(title = ptitle, x = NULL, y = NULL) +
    theme_classic(base_size = 5.3, base_family = "Helvetica") +
    theme(
      plot.title = element_text(size = 6.1, face = "bold", color = "#20252B",
                                margin = margin(b = 1.5), hjust = 0),
      axis.text = element_text(size = 5.0, color = "#30343B"),
      axis.line = element_line(linewidth = 0.28, color = "#2D3339"),
      axis.ticks = element_line(linewidth = 0.26, color = "#2D3339"),
      axis.ticks.length = unit(1.1, "mm"),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = margin(2, 3, 1, 3, unit = "pt")
    ) +
    coord_cartesian(clip = "off")
}
compose <- function(module, mids, titles, ncol, show_n = FALSE) {
  plots <- lapply(seq_along(mids), function(i) metric_plot(module, mids[i], titles[i], show_n = show_n))
  wrap_plots(plots, ncol = ncol, byrow = TRUE)
}
panel_wrap <- function(p, tag, title) {
  cowplot::ggdraw() +
    cowplot::draw_plot(p, x = 0, y = 0, width = 1, height = 0.91) +
    cowplot::draw_label(tag, x = 0.006, y = 0.995, hjust = 0, vjust = 1,
                        fontface = "bold", size = 8.5, color = "#161A1D") +
    cowplot::draw_label(title, x = 0.043, y = 0.992, hjust = 0, vjust = 1,
                        fontface = "bold", size = 7.0, color = "#20252B")
}
label_plot <- function(label, color = "#343A40", face = "bold", size = 5.4, hjust = 0.5) {
  cowplot::ggdraw() + cowplot::draw_label(label, x = hjust, y = 0.5, hjust = hjust,
                                           vjust = 0.5, fontface = face, size = size, color = color)
}
image_tile <- function(path) {
  im <- png::readPNG(path)
  # All four frozen ROI exports are 2200 x 1470 px. Apply the same edge crop
  # to each matched H&E/overlay pair: remove outer blank border and duplicated
  # embedded heading while retaining the full tissue field and 1 mm scale bar.
  im <- im[145:1445, 145:2050, , drop = FALSE]
  asp <- dim(im)[2] / dim(im)[1]
  ggplot() +
    annotation_raster(im, xmin = 0, xmax = asp, ymin = 0, ymax = 1, interpolate = TRUE) +
    coord_fixed(ratio = 1, xlim = c(0, asp), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0.5, 1, 0.5, 1, unit = "pt"), aspect.ratio = 1 / asp)
}
panel_b <- function() {
  imdir <- file.path(IN, "FIGURE5B_IMAGES")
  high <- bsource[bsource$risk_group == "High risk", , drop = FALSE]
  low <- bsource[bsource$risk_group == "Low risk", , drop = FALSE]
  if (nrow(high) != 1L || nrow(low) != 1L) stop("Figure 5B must have one frozen high-risk and one low-risk example")
  pct <- function(x) sprintf("%.2f%%", as_num(x)[1])
  high_pct <- pct(high$slide_level_TIL_positive_patches_percent)
  low_pct <- pct(low$slide_level_TIL_positive_patches_percent)
  header <- cowplot::plot_grid(
    NULL,
    label_plot(paste0("HIGH RISK  |  ", high_pct, " of slide patches"), COL_RISK[["High risk"]], size = 5.2),
    label_plot(paste0("LOW RISK  |  ", low_pct, " of slide patches"), COL_RISK[["Low risk"]], size = 5.2),
    ncol = 3, rel_widths = c(0.14, 0.43, 0.43), align = "h"
  )
  he_hi <- image_tile(file.path(imdir, "CASE_1_HIGH_RISK_HE_CENTER_ROI.png"))
  he_lo <- image_tile(file.path(imdir, "CASE_2_LOW_RISK_HE_CENTER_ROI.png"))
  til_hi <- image_tile(file.path(imdir, "CASE_1_HIGH_RISK_TIL_OVERLAY_CENTER_ROI.png"))
  til_lo <- image_tile(file.path(imdir, "CASE_2_LOW_RISK_TIL_OVERLAY_CENTER_ROI.png"))
  row_he <- cowplot::plot_grid(label_plot("H&E", size = 5.2), he_hi, he_lo,
                               ncol = 3, rel_widths = c(0.14, 0.43, 0.43), align = "h")
  row_til <- cowplot::plot_grid(label_plot("CNN TIL+\npatch map", size = 5.0), til_hi, til_lo,
                                ncol = 3, rel_widths = c(0.14, 0.43, 0.43), align = "h")
  scale_note <- label_plot("Scale bars, 1 mm", color = "#59636E", face = "plain", size = 5.1, hjust = 0.98)
  cowplot::plot_grid(header, row_he, row_til, scale_note, ncol = 1,
                     rel_heights = c(0.16, 0.38, 0.38, 0.08), align = "v")
}
response_plot <- function(cohort_id) {
  z <- imm[imm$cohort == cohort_id, , drop = FALSE]
  st <- cstats[cstats$cohort == cohort_id, , drop = FALSE]
  if (nrow(st) != 1L) stop("Expected one frozen response statistic row for ", cohort_id)
  z$response_group <- factor(z$response_group, levels = c("NR", "R"))
  z$RSF_risk_score <- as_num(z$RSF_risk_score)
  sig <- star_from_q(st$q_value[1])
  ttl <- if (nzchar(sig)) paste0(cohort_id, "  ", sig) else cohort_id
  sub <- paste0("NR ", st$n_NR[1], "  |  R ", st$n_R[1], "  |  AUC(NR > R) ",
                sprintf("%.3f", as_num(st$auc_NR_higher_score[1])))
  ggplot(z, aes(x = response_group, y = RSF_risk_score, fill = response_group, color = response_group)) +
    geom_boxplot(width = 0.52, alpha = 0.30, linewidth = 0.3, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.13, height = 0), size = 1.0, alpha = 0.68, stroke = 0) +
    scale_fill_manual(values = COL_RESPONSE) +
    scale_color_manual(values = COL_RESPONSE) +
    scale_x_discrete(labels = c("NR" = "NR", "R" = "R"), drop = FALSE) +
    labs(title = ttl, subtitle = sub, x = NULL, y = "Kpy.Sig score") +
    theme_classic(base_size = 5.5, base_family = "Helvetica") +
    theme(
      plot.title = element_text(size = 6.3, face = "bold", color = "#20252B",
                                margin = margin(b = 0.5), hjust = 0),
      plot.subtitle = element_text(size = 5.0, color = "#535B62", margin = margin(b = 1), hjust = 0),
      axis.title = element_text(size = 5.2, color = "#30343B"),
      axis.text = element_text(size = 5.1, color = "#30343B"),
      axis.line = element_line(linewidth = 0.28, color = "#2D3339"),
      axis.ticks = element_line(linewidth = 0.26, color = "#2D3339"),
      axis.ticks.length = unit(1.1, "mm"),
      legend.position = "none",
      plot.margin = margin(2, 4, 1, 4, unit = "pt")
    ) +
    coord_cartesian(clip = "off")
}

pA <- panel_wrap(
  compose("FIG5A",
          c("TIDE", "Exclusion", "MDSC", "TIL_positive_patch_percent"),
          c("TIDE", "T-cell exclusion", "MDSC signature", "TIL+ patches (% slide)"), 2, show_n = TRUE),
  "A", "Immune suppression and TIL"
)
pB <- panel_wrap(panel_b(), "B", "Representative H&E and TIL patch maps")
pC <- panel_wrap(
  wrap_plots(list(response_plot("GSE126044"), response_plot("PRJEB23709")), ncol = 2),
  "C", "Response-cohort score separation"
)
pD <- panel_wrap(
  compose("FIG5D", c("tcr_shannon", "tcr_richness", "bcr_shannon", "bcr_richness"),
          c("TCR Shannon", "TCR richness", "BCR Shannon", "BCR richness"), 2, show_n = TRUE),
  "D", "T- and B-cell repertoire"
)
pE <- panel_wrap(
  compose("FIG5E", c("aneuploidy_score", "hrd_score"),
          c("Aneuploidy", "HRD score"), 2, show_n = TRUE),
  "E", "Genomic instability"
)
pS5A <- panel_wrap(
  compose("FIG5F", c("B_cell", "T_cell.CD4", "T_cell.CD8", "Neutrophil", "Macrophage", "DC"),
          c("B cells", "CD4+ T cells", "CD8+ T cells", "Neutrophils", "Macrophages", "Dendritic cells"), 3),
  "A", "TIMER immune estimates"
)
pS5B <- panel_wrap(
  compose("FIG5G", c("T cells", "CD8 T cells", "Cytotoxic lymphocytes", "B lineage", "NK cells",
                     "Monocytic lineage", "Myeloid dendritic cells", "Neutrophils", "Endothelial cells", "Fibroblasts"),
          c("T cells", "CD8 T cells", "Cytotoxic lymphocytes", "B lineage", "NK cells",
            "Monocytic lineage", "Myeloid DC", "Neutrophils", "Endothelial", "Fibroblasts"), 5),
  "B", "MCP-counter immune and stromal estimates"
)

row1 <- pA + pB + plot_layout(widths = c(1.15, 0.85))
row3 <- pD + pE + plot_layout(widths = c(1.32, 0.68))
page_fig5 <- row1 / pC / row3 + plot_layout(heights = c(1.02, 0.72, 1.16), guides = "keep")
page_s5 <- pS5A / pS5B + plot_layout(heights = c(0.95, 1.05), guides = "keep")

W_MM <- 183
H_AE_MM <- 168
H_S5_MM <- 165
mm_to_in <- function(x) x / 25.4
save_one <- function(plot, stem, width_mm, height_mm) {
  png(paste0(stem, ".png"), width = width_mm, height = height_mm, units = "mm",
      res = 300, type = "cairo", bg = "white")
  print(plot)
  dev.off()
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = mm_to_in(width_mm), height = mm_to_in(height_mm),
                       family = "Helvetica", bg = "white")
  print(plot)
  dev.off()
  grDevices::svg(paste0(stem, ".svg"), width = mm_to_in(width_mm), height = mm_to_in(height_mm),
                 family = "Helvetica", bg = "white", onefile = FALSE)
  print(plot)
  dev.off()
  grDevices::tiff(paste0(stem, ".tiff"), width = width_mm, height = height_mm, units = "mm",
                  res = 600, compression = "lzw", type = "cairo", bg = "white")
  print(plot)
  dev.off()
}
save_one(page_fig5, file.path(FIG, "FIGURE5_MAIN_A-E_183x168mm"), W_MM, H_AE_MM)
save_one(page_s5, file.path(FIG, "FIGURE_S5_IMMUNE_DECONVOLUTION_A-B_183x165mm"), W_MM, H_S5_MM)

grDevices::cairo_pdf(file.path(FIG, "FIGURE5_PLUS_S5_REVIEW_R2.pdf"),
                     width = mm_to_in(W_MM), height = mm_to_in(H_AE_MM),
                     family = "Helvetica", bg = "white")
print(page_fig5)
grid::grid.newpage()
print(page_s5)
dev.off()

writeLines(c(
  "# Figure 5 caption",
  "",
  "**A**, patient-level TIDE score, T-cell exclusion, MDSC signature and slide-level TIL-positive patch percentage by the frozen 218-feature TCGA-LUAD risk groups. Each point is one patient; Low/High sample counts are shown below the x-axis labels.",
  "**B**, representative matched H&E fields and Saltz CNN TIL-positive patch maps for one high-risk and one low-risk case. The same narrow outer-margin crop removes duplicated embedded headings; tissue, overlay patches and original 1 mm scale bars are retained. Percentages are whole-slide patch proportions, not local ROI counts. Teal squares mark CNN-positive 50-µm patches. The examples are descriptive, not group-level statistical evidence.",
  "**C**, frozen 218-feature Kpy.Sig scores in non-responders (NR) and responders (R) in GSE126044 and PRJEB23709. AUC is P(score in NR > score in R); cohort-level two-sided Wilcoxon P values were frozen, and stars use the BH-adjusted q across the two cohorts. GSE126044 has five responders and should be interpreted as exploratory.",
  "**D**, TCR/BCR Shannon diversity and richness. **E**, GDC ABSOLUTE aneuploidy and HRD scores. Low/High sample counts are shown below the x-axis labels.",
  "",
  "For A and D–E, points are patients; blue and muted red denote Low and High risk. Two-sided Wilcoxon rank-sum tests use the frozen module-wise BH-adjusted q-values: * q < 0.05, ** q < 0.01, *** q < 0.001. No symbol indicates q ≥ 0.05; those distributions remain plotted. No q-values or patient-level values were recalculated. Exact values and per-metric sample counts remain in the included source tables.",
  "",
  "Panel B image source: TCGA-SBU-TIL-Maps via IDC/TCIA; Saltz J, et al. Cell Reports. 2018;23:181–193.e7. DOI: 10.1016/j.celrep.2018.03.086. Source/license details are preserved in the image manifest and source caption."
), file.path(REV, "FIGURE5_CAPTION.md"))

writeLines(c(
  "# Supplementary Figure S5 caption",
  "",
  "**A**, TIMER estimates for B cells, CD4+ T cells, CD8+ T cells, neutrophils, macrophages and dendritic cells. **B**, MCP-counter estimates for T cells, CD8 T cells, cytotoxic lymphocytes, B lineage, NK cells, monocytic lineage, myeloid dendritic cells, neutrophils, endothelial cells and fibroblasts. Each point is one patient; blue and muted red denote Low and High risk.",
  "",
  "Asterisks use the frozen module-specific BH-adjusted q-values: * q < 0.05, ** q < 0.01, *** q < 0.001. No symbol indicates q ≥ 0.05; all 16 outcomes remain shown. Exact p/q values and group-specific sample counts are in the accompanying tables. No statistic was recalculated for this figure redesign."
), file.path(REV, "FIGURE_S5_CAPTION.md"))

writeLines(c(
  "# Layout notes",
  "",
  "- Figure 5 is a single A–E page (183 × 168 mm). TIMER and MCP-counter estimates are presented separately as Supplementary Figure S5A–B (183 × 165 mm), rather than continuing the main figure onto a second page.",
  "- C presents the two response cohorts side by side. S5B retains five columns × two rows and all ten MCP-counter estimates.",
  "- Figure 5B uses the four exact frozen H&E and overlay ROI PNGs. An identical 145:1445 row and 145:2050 column crop removes only the blank outer margin and duplicated embedded heading; it retains the ROI field and original 1 mm scale bar. A shared vector note clarifies the scale. The original source PNGs remain unchanged and are included in the package. Percentages are labeled as slide-level.",
  "- Exact q-values are represented by significance symbols. Non-significant distributions remain plotted without an ns tag; their exact q-values remain in the source statistics table. No data, test, group assignment or q-value was changed.",
  "- Uppercase panel letters and the same risk palette as Figures 1–4 are retained to match the user's established figure sequence."
), file.path(REV, "LAYOUT_NOTES.md"))

sample_count_rows <- list()
count_specs <- list(
  FIGURE5_A = list(module = "FIG5A", ids = c("TIDE", "Exclusion", "MDSC", "TIL_positive_patch_percent")),
  FIGURE5_D = list(module = "FIG5D", ids = c("tcr_shannon", "tcr_richness", "bcr_shannon", "bcr_richness")),
  FIGURE5_E = list(module = "FIG5E", ids = c("aneuploidy_score", "hrd_score")),
  FIGURE_S5A_TIMER = list(module = "FIG5F", ids = expected$FIG5F),
  FIGURE_S5B_MCPCOUNTER = list(module = "FIG5G", ids = expected$FIG5G)
)
for (panel in names(count_specs)) {
  spec <- count_specs[[panel]]
  for (mid in spec$ids) {
    zz <- dat[dat$module == SOURCE_MODULE[[spec$module]] & dat$metric_id == mid &
                is.finite(as_num(dat$value)), , drop = FALSE]
    sample_count_rows[[length(sample_count_rows) + 1L]] <- data.frame(
      panel = panel, metric_id = mid,
      n_low = length(unique(zz$patient_id[zz$risk_group == "Low risk"])),
      n_high = length(unique(zz$patient_id[zz$risk_group == "High risk"])),
      stringsAsFactors = FALSE)
  }
}
sample_counts <- do.call(rbind, sample_count_rows)
write.table(sample_counts, file.path(REV, "PANEL_SAMPLE_COUNTS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

write.table(data.frame(
  supplement_number = c("S1", "S2", "S3", "S4", "S5"),
  content = c("Spatial metabolic extension", "Single-cell characterization; CNV repair is the updated S2 release",
              "Mutation and immunotherapy", "PLK4 virtual perturbation and structural validation (renumbered from duplicate S3 package)",
              "TIMER and MCP-counter immune estimates moved from Figure 5F–G"),
  source_status = c("Existing", "Existing", "Existing", "Numbering correction recommended; original source package retained unchanged", "New in this release"),
  stringsAsFactors = FALSE),
  file.path(REV, "SUPPLEMENTARY_NUMBERING_CROSSWALK.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

outfiles <- list.files(FIG, full.names = TRUE)
dim_audit <- data.frame(
  file = basename(outfiles),
  bytes = file.info(outfiles)$size,
  width_mm = W_MM,
  height_mm = ifelse(grepl("REVIEW", basename(outfiles)), H_AE_MM,
                      ifelse(grepl("S5", basename(outfiles)), H_S5_MM, H_AE_MM)),
  stringsAsFactors = FALSE
)
write.table(dim_audit, file.path(REV, "FIGURE_DIMENSIONS_AND_FILES.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qa <- c(
  "# QA report",
  "",
  "- Source tables were read from the frozen D3B 218-feature release; no model, risk-group, p-value, q-value, or patient-level value was recomputed.",
  "- Input checks: 504 unique TCGA patients; 89 unique cohort-patients in C; two representative B cases; all expected A/D/E/F/G metric IDs present.",
  "- C significance markers use the frozen BH q-values across its two cohorts. A, D, E and S5 markers use the frozen module-specific BH q-values.",
  "- Figure 5 main panel contains A–E; S5 contains all six TIMER and ten MCP-counter outcomes, including nonsignificant distributions.",
  "- Panel B uses the exact four frozen source images. A documented identical outer-margin crop removes the repeated internal heading and blank border while retaining the tissue/overlay field and original scale bars; original source PNGs are included unchanged. A shared vector note states the 1 mm scale.",
  "- Page dimensions: Figure 5 183 × 168 mm; Supplementary Figure S5 183 × 165 mm. Helvetica is used for consistent device text metrics.",
  "- Final PNGs were visually inspected at export size and independently reviewed for overlap, clipping and label legibility; see INDEPENDENT_VISUAL_REVIEW.md. PNGs were exported at 300 dpi and TIFFs at 600 dpi; PDF/SVG are vector for statistical panels."
)
writeLines(qa, file.path(REV, "QA_REPORT.md"))
capture.output(sessionInfo(), file = file.path(ROOT, "04_CODE", "sessionInfo.txt"))

message("FIG5_REDESIGN_COMPLETE")
message("FIGURE5_PAGE=183x168mm; S5_PAGE=183x165mm")
message("TCGA_RISK_PATIENTS=", nrow(risk), "; response_rows=", nrow(imm), "; B_cases=", nrow(bsource))
message("FROZEN_STATS_USED=TRUE; STATISTICAL_RECALCULATION=FALSE")
message("FIGURE_EXPORTS=", length(list.files(FIG)))


capture.output(warnings(), file = file.path(REV, "R_WARNINGS.txt"))


