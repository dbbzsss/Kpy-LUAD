 suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(grid)
})

root <- 'external_data/KPY_FIG2_REPAIR_R4_20261116T125644Z'
datadir <- file.path(root, '02_DATA')
figdir <- file.path(root, '03_FIGURES')
auditdir <- file.path(root, '01_AUDIT')
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(auditdir, recursive = TRUE, showWarnings = FALSE)

read_tab <- function(name) {
  path <- file.path(datadir, name)
  con <- if (grepl('\\.gz$', path, ignore.case = TRUE)) gzfile(path, 'rt') else path
  on.exit(if (inherits(con, 'connection')) close(con), add = TRUE)
  x <- read.delim(con, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c('NA', ''))
  if (identical(name, 'B_FROZEN_314.tsv') && !'gene_id' %in% names(x)) names(x)[1] <- 'gene_id'
  x
}
as_flag <- function(x) {
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c('true', 't', '1', 'yes')
}
clean_id <- function(x) sub('\\.[0-9]+$', '', as.character(x))
star_for <- function(p) ifelse(is.na(p), 'NA', ifelse(p < 1e-4, '****', ifelse(p < 1e-3, '***', ifelse(p < 1e-2, '**', ifelse(p < .05, '*', 'ns')))))
theme_fig <- theme_classic(base_family = 'Arial', base_size = 6.4) +
  theme(
    axis.text = element_text(size = 5.6, colour = '#39454C'),
    axis.title = element_text(size = 6.2, colour = '#20272B'),
    axis.ticks = element_line(linewidth = .35, colour = '#657179'),
    axis.ticks.length = unit(1.2, 'mm'),
    axis.line = element_line(linewidth = .4, colour = '#657179'),
    panel.grid.major.y = element_line(linewidth = .25, colour = '#E8ECEE'),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 7.3, face = 'bold', colour = '#162127',
                              margin = margin(l = 12, b = 1.5), hjust = 0),
    plot.subtitle = element_text(size = 5.4, colour = '#56636B',
                                 margin = margin(l = 12, b = 2), hjust = 0),
    plot.tag = element_text(size = 9.5, face = 'bold', colour = '#111111'),
    plot.tag.position = c(0, 1),
    plot.title.position = 'plot',
    plot.margin = margin(2.5, 2.5, 2.5, 2.5),
    legend.title = element_text(size = 5.4, face = 'plain'),
    legend.text = element_text(size = 5.2),
    legend.key.height = unit(2.5, 'mm'),
    legend.key.width = unit(4.5, 'mm'),
    legend.spacing.x = unit(1.2, 'mm'),
    strip.background = element_blank(),
    strip.text = element_text(size = 5.5, face = 'bold', colour = '#39454C')
  )
write_tab <- function(x, name) write.table(x, file.path(auditdir, name), sep = '\t', quote = TRUE, row.names = FALSE)
add_bracket <- function(p, x1, x2, y, label, height) {
  p + annotate('segment', x = x1, xend = x1, y = y, yend = y + height, linewidth = .34) +
    annotate('segment', x = x1, xend = x2, y = y + height, yend = y + height, linewidth = .34) +
    annotate('segment', x = x2, xend = x2, y = y + height, yend = y, linewidth = .34) +
    annotate('text', x = (x1 + x2) / 2, y = y + height * 1.16, label = label,
             size = 2.65, fontface = 'bold', vjust = 0)
}

## A | TSS-centered Kpy CUT&Tag signal; 1,000 evenly spaced rows as in the source renderer.
A_profile <- read_tab('A_TSS_PROFILE.tsv')
A_order <- read_tab('A_ROW_ORDER.tsv')
A_matrix_con <- gzfile(file.path(datadir, 'A_TSS_MATRIX.tab.gz'), 'rt')
A_matrix <- as.matrix(read.table(A_matrix_con, header = FALSE, skip = 3,
                                 comment.char = '', check.names = FALSE))
close(A_matrix_con)
if (ncol(A_matrix) != 240L || nrow(A_matrix) != nrow(A_order)) stop('TSS matrix dimensions do not match frozen row-order table')
ord <- A_order[order(A_order$display_rank), ]
pos <- unique(floor(seq(0, nrow(ord) - 1, length.out = 1000)) + 1)
rows0 <- as.integer(ord$matrix_row_zero_based[pos])
hm <- A_matrix[rows0 + 1L, , drop = FALSE]
dist120 <- seq(-2975, 2975, by = 50)
to_heat_long <- function(m, replicate_name) {
  data.frame(row = rep(seq_len(nrow(m)), times = ncol(m)),
             distance_bp = rep(dist120[seq_len(ncol(m))], each = nrow(m)),
             signal = log1p(as.numeric(m)), replicate = replicate_name)
}
heat_long <- rbind(to_heat_long(hm[, 1:120, drop = FALSE], 'Replicate 1'),
                   to_heat_long(hm[, 121:240, drop = FALSE], 'Replicate 2'))
heat_cap <- as.numeric(quantile(heat_long$signal, .992, na.rm = TRUE))
profile_long <- rbind(data.frame(distance_bp = A_profile$distance_bp, CPM = A_profile$Rep1_mean_CPM, replicate = 'Replicate 1'),
                      data.frame(distance_bp = A_profile$distance_bp, CPM = A_profile$Rep2_mean_CPM, replicate = 'Replicate 2'))
rep_cols <- c('Replicate 1' = '#365E7A', 'Replicate 2' = '#B65B59')
pAprof <- ggplot(profile_long, aes(distance_bp, CPM, colour = replicate)) +
  geom_hline(yintercept = 0, linewidth = .25, colour = '#D7DEE1') +
  geom_vline(xintercept = 0, linewidth = .35, linetype = 'dashed', colour = '#6C777D') +
  geom_line(linewidth = .72, lineend = 'round') +
  scale_colour_manual(values = rep_cols) +
  scale_x_continuous(breaks = c(-3000, 0, 3000), labels = c('-3 kb', 'TSS', '+3 kb'), expand = expansion(mult = c(.01, .02))) +
  labs(x = NULL, y = 'CPM', colour = NULL) +
  theme_fig + theme(legend.position = 'top', legend.justification = 'right',
                    axis.title.y = element_text(size = 5.8),
                    plot.title = element_text(size = 7.0, face = 'bold', margin = margin(l = 12, b = 1.5)))
pAprof <- pAprof + labs(tag = 'A', title = 'TSS-centred Kpy CUT&Tag signal (HEK293T)')
pAheat <- ggplot(heat_long, aes(distance_bp, -row, fill = signal)) +
  geom_raster(interpolate = FALSE) +
  geom_vline(xintercept = 0, linewidth = .28, colour = 'white', linetype = 'dashed') +
  facet_wrap(~replicate, nrow = 1) +
  scale_x_continuous(breaks = c(-3000, 0, 3000), labels = c('-3 kb', 'TSS', '+3 kb'), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = NULL) +
  scale_fill_gradientn(colours = c('#F6F7F5', '#C5DBD3', '#75AFA3', '#E0C46F', '#B8514E'),
                       limits = c(0, heat_cap), oob = scales::squish, name = 'log(1 + CPM)') +
  labs(x = 'Distance from TSS', y = NULL) +
  theme_fig + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                    axis.title.x = element_text(size = 5.5), axis.text.x = element_text(size = 5.1),
                    legend.position = 'right', legend.key.height = unit(10, 'mm'),
                    panel.spacing.x = unit(2, 'mm'), plot.margin = margin(0, 2.5, 2.5, 2.5))
pA <- (pAprof / pAheat) + plot_layout(heights = c(.72, 1.0))

## B/C | Exact set membership and paired DE source.
B_kpy <- read_tab('B_KPY_LINKED_TARGETS.tsv')
B_frozen <- read_tab('B_FROZEN_314.tsv')
C_de <- read_tab('C_TCGA_FINAL04_ALL_PC.tsv')
id_kpy <- unique(clean_id(B_kpy$gene_id_ensembl))
id_frozen <- unique(clean_id(B_frozen$gene_id))
id_de <- clean_id(C_de$ensembl_gene_id)
if (anyDuplicated(id_de)) stop('Duplicate Ensembl IDs in FINAL04 DE table')
C_de$padj_plot <- suppressWarnings(as.numeric(C_de$padj))
C_de$log2FC <- suppressWarnings(as.numeric(C_de$log2FoldChange))
complete_stat <- is.finite(C_de$padj_plot) & C_de$padj_plot >= 0 & C_de$padj_plot <= 1 & is.finite(C_de$log2FC)
up_flag <- complete_stat & C_de$padj_plot < .05 & C_de$log2FC > .5
down_flag <- complete_stat & C_de$padj_plot < .05 & C_de$log2FC < -.5
id_up <- unique(id_de[up_flag])
id_intersection <- intersect(id_kpy, id_up)
if (length(id_frozen) != 314L || length(id_intersection) != 314L || !setequal(id_frozen, id_intersection)) {
  stop('Frozen 314 membership does not exactly match Kpy-target x FINAL04-upregulated intersection')
}
venn_counts <- data.frame(set = c('Kpy-linked targets', 'TCGA upregulated protein-coding genes', 'Intersection'),
                          n = c(length(id_kpy), length(id_up), length(id_intersection)))
write_tab(venn_counts, 'FIG2B_VENN_COUNTS.tsv')
write_tab(data.frame(n_DE_genes = nrow(C_de), n_up = sum(up_flag), n_down = sum(down_flag),
                     n_frozen_314 = sum(id_de %in% id_frozen), n_overlap = length(id_intersection),
                     n_patients = 58, source = 'TCGA_LUAD_DESEQ2_PATIENT_PAIRED_ALL_PROTEIN_CODING.tsv; FINAL04, 58 paired patients'),
          'FIG2C_VOLCANO_SUMMARY.tsv')
theta <- seq(0, 2 * pi, length.out = 181)
circle_df <- rbind(data.frame(x = .42 + .48 * cos(theta), y = .53 + .43 * sin(theta), set = 'Kpy-linked'),
                   data.frame(x = .91 + .48 * cos(theta), y = .53 + .43 * sin(theta), set = 'TCGA up'))
venn_lab <- data.frame(x = c(.22, .665, 1.11), y = c(.52, .52, .52),
                       label = c(format(length(id_kpy) - length(id_intersection), big.mark = ','),
                                 format(length(id_intersection), big.mark = ','),
                                 format(length(id_up) - length(id_intersection), big.mark = ',')),
                       ink = c('#243039', '#9F3E43', '#243039'))
venn_set_labels <- data.frame(x = c(.29, 1.04), y = c(.84, .84),
                              label = c(paste0('Kpy-linked\n(n = ', format(length(id_kpy), big.mark = ','), ')'),
                                        paste0('TCGA up\n(n = ', format(length(id_up), big.mark = ','), ')')))
pB <- ggplot() +
  geom_polygon(data = circle_df, aes(x, y, group = set, fill = set, colour = set), alpha = .25, linewidth = .4) +
  geom_text(data = venn_lab, aes(x, y, label = label, colour = ink),
            size = 3.0, fontface = 'bold', show.legend = FALSE) +
  geom_text(data = venn_set_labels, aes(x, y, label = label), size = 2.25,
            fontface = 'bold', lineheight = .95) +
  scale_fill_manual(values = c('Kpy-linked' = '#56788E', 'TCGA up' = '#B65B59'), guide = 'none') +
  scale_colour_manual(values = c('Kpy-linked' = '#56788E', 'TCGA up' = '#B65B59',
                                 '#243039' = '#243039', '#9F3E43' = '#9F3E43'), guide = 'none') +
  coord_equal(xlim = c(-.14, 1.47), ylim = c(.02, 1.18), expand = FALSE, clip = 'off') +
  labs(tag = 'B', title = 'Frozen candidate-set intersection') +
  theme_void(base_family = 'Arial', base_size = 6) + theme_fig +
  theme(axis.text = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(size = 7.3, face = 'bold', margin = margin(l = 12, b = 0)),
        plot.margin = margin(2.5, 4, 2.5, 2.5))

C_de$gene_id_clean <- id_de
C_de$mlog10padj <- NA_real_
C_de$mlog10padj[complete_stat] <- -log10(pmax(C_de$padj_plot[complete_stat], .Machine$double.xmin))
C_de$in_frozen314 <- C_de$gene_id_clean %in% id_frozen
C_de$category <- 'Not significant'
C_de$category[down_flag] <- 'Downregulated'
C_de$category[up_flag] <- 'Upregulated'
C_de$category[C_de$in_frozen314] <- 'Frozen 314'
C_plot <- C_de[complete_stat, , drop = FALSE]
C_plot$x_over <- C_plot$log2FC > 8 | C_plot$log2FC < -8
C_plot$y_over <- C_plot$mlog10padj > 130
C_plot$x_plot <- pmax(pmin(C_plot$log2FC, 8), -8)
C_plot$y_plot <- pmin(C_plot$mlog10padj, 130)
C_plot$x_edge <- ifelse(C_plot$log2FC > 8, 8.18, ifelse(C_plot$log2FC < -8, -8.18, C_plot$x_plot))
C_plot$y_edge <- ifelse(C_plot$y_over, 127.2, C_plot$y_plot)
C_plot$category <- factor(C_plot$category, levels = c('Not significant','Downregulated','Upregulated','Frozen 314'))
volcano_cols <- c('Not significant' = '#CAD1D5', 'Downregulated' = '#5D86A3',
                  'Upregulated' = '#D3A34A', 'Frozen 314' = '#B4494E')
volcano_xlim <- c(-8.5, 8.5)
volcano_ylim <- c(0, 130)
label_gene_symbols <- c('GOLM1', 'ALDH18A1', 'ETV4', 'CAV1', 'CLIC5')
label_reason_map <- c(
  GOLM1 = 'Frozen 314 upregulated candidate; among the most statistically supported visible genes',
  ALDH18A1 = 'Frozen 314 upregulated candidate; among the most statistically supported visible genes',
  ETV4 = 'Frozen 314 upregulated candidate; among the most statistically supported visible genes',
  CAV1 = 'Significant downregulated, high-expression representative',
  CLIC5 = 'Significant downregulated, high-expression representative'
)
C_label <- C_plot[C_plot$gene_symbol %in% label_gene_symbols & !C_plot$x_over & !C_plot$y_over, , drop = FALSE]
if (anyDuplicated(C_label$gene_symbol) || !setequal(as.character(C_label$gene_symbol), label_gene_symbols)) {
  stop('Selected volcano labels are missing, duplicated, or outside the displayed range')
}
C_label$label_reason <- unname(label_reason_map[as.character(C_label$gene_symbol)])
C_label <- C_label[match(label_gene_symbols, C_label$gene_symbol), , drop = FALSE]
write_tab(C_label[, c('ensembl_gene_id', 'gene_symbol', 'label_reason', 'log2FC', 'padj_plot',
                      'mlog10padj', 'baseMean', 'category', 'x_plot', 'y_plot')],
          'FIG2C_VOLCANO_LABELS.tsv')
C_within <- C_plot[!C_plot$x_over & !C_plot$y_over, , drop = FALSE]
C_y_over <- C_plot[C_plot$y_over & !C_plot$x_over, , drop = FALSE]
C_x_over <- C_plot[C_plot$x_over, , drop = FALSE]
pC <- ggplot() +
  geom_hline(yintercept = -log10(.05), linewidth = .3, linetype = 'dashed', colour = '#758188') +
  geom_vline(xintercept = c(-.5, .5), linewidth = .3, linetype = 'dashed', colour = '#758188') +
  geom_point(data = C_within, aes(x_plot, y_plot, colour = category), size = .62, alpha = .65) +
  geom_point(data = C_y_over, aes(x_plot, y_edge, colour = category), shape = 24, size = 1.45,
             stroke = .32, fill = 'white', show.legend = FALSE) +
  geom_text(data = C_x_over, aes(x_edge, y_edge, colour = category,
                                 label = ifelse(log2FC > 8, '>', '<')),
            size = 2.2, fontface = 'bold', vjust = .45, show.legend = FALSE) +
  ggrepel::geom_text_repel(data = C_label, aes(x = x_plot, y = y_plot, label = gene_symbol),
                           inherit.aes = FALSE, colour = '#17252B', size = 2.05,
                           fontface = 'bold', box.padding = unit(1.0, 'mm'),
                           point.padding = unit(.45, 'mm'), min.segment.length = 0,
                           segment.colour = '#657179', segment.size = .22,
                           force = 1.15, force_pull = .45, direction = 'both',
                           max.overlaps = Inf, max.iter = 20000, max.time = 1,
                           seed = 20261116, show.legend = FALSE) +
  scale_colour_manual(values = volcano_cols, breaks = names(volcano_cols), name = NULL,
                      drop = FALSE) +
  scale_x_continuous(breaks = c(-8, -4, 0, 4, 8), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100, 125), expand = expansion(mult = c(0, .005))) +
  coord_cartesian(xlim = volcano_xlim, ylim = volcano_ylim, clip = 'on') +
  labs(tag = 'C', title = 'Paired TCGA-LUAD differential expression',
       subtitle = sprintf('58 pairs | %s genes with finite estimates', format(nrow(C_plot), big.mark = ',')),
       caption = sprintf('Edge arrows: %d beyond x = +8; top triangles: %d above y = 130',
                         sum(C_plot$log2FC > 8), sum(C_plot$mlog10padj > 130)),
       x = expression(log[2] * ' fold change'), y = '-log10 FDR') +
  theme_fig + theme(legend.position = 'bottom', legend.direction = 'horizontal',
                    legend.box = 'horizontal', legend.text = element_text(size = 4.8),
                    legend.key.width = unit(3.3, 'mm'),
                    plot.caption = element_text(size = 4.6, colour = '#56636B', hjust = .5,
                                                margin = margin(t = 1.2)),
                    plot.margin = margin(2.5, 2.5, 1.5, 8.0))

# Keep out-of-range estimates and incomplete rows auditable without imputing display values.
C_out <- C_plot[C_plot$x_over | C_plot$y_over, c('ensembl_gene_id','gene_symbol','baseMean',
            'log2FC','padj_plot','mlog10padj','category','x_over','y_over'), drop = FALSE]
write_tab(C_out, 'FIG2C_VOLCANO_OUT_OF_RANGE.tsv')
C_omitted <- C_de[!complete_stat, c('ensembl_gene_id','gene_symbol','log2FoldChange','padj'), drop = FALSE]
C_bad <- !complete_stat
C_omitted$omission_reason <- ifelse(!is.finite(C_de$log2FC[C_bad]) & !is.finite(C_de$padj_plot[C_bad]),
                                    'non-finite log2FC and FDR',
                                    ifelse(!is.finite(C_de$log2FC[C_bad]), 'non-finite log2FC',
                                           ifelse(!is.finite(C_de$padj_plot[C_bad]), 'missing/non-finite FDR',
                                                  'FDR outside [0,1]')))
write_tab(C_omitted, 'FIG2C_VOLCANO_OMITTED_ROWS.tsv')
volcano_audit <- data.frame(
  metric = c('input_genes','finite_log2FC','finite_adjusted_p','plotted_complete_estimates',
             'rows_missing_or_nonfinite_FDR','rows_nonfinite_log2FC',
             'rows_missing_FDR_with_finite_log2FC','rows_nonfinite_log2FC_and_FDR',
             'out_of_range_x_positive','out_of_range_x_negative','out_of_range_y',
             'display_x_min','display_x_max','display_y_min','display_y_max'),
  value = c(nrow(C_de), sum(is.finite(C_de$log2FC)), sum(is.finite(C_de$padj_plot)), sum(complete_stat),
            sum(!is.finite(C_de$padj_plot)), sum(!is.finite(C_de$log2FC)),
            sum(!is.finite(C_de$padj_plot) & is.finite(C_de$log2FC)),
            sum(!is.finite(C_de$padj_plot) & !is.finite(C_de$log2FC)),
            sum(C_plot$log2FC > 8), sum(C_plot$log2FC < -8), sum(C_plot$mlog10padj > 130),
            volcano_xlim[1], volcano_xlim[2], volcano_ylim[1], volcano_ylim[2]),
  stringsAsFactors = FALSE)
write_tab(volcano_audit, 'FIG2C_VOLCANO_DISPLAY_AUDIT.tsv')
## D | Three highest-ranked eligible sections in the frozen section-selection audit.
D_spots <- read_tab('D_SPATIAL_SPOT_SCORES.tsv.gz')
D_select <- read_tab('D_SECTION_SELECTION_CANDIDATES.tsv')
selected_samples <- head(as.character(D_select$sample_id), 3)
if (length(selected_samples) != 3L || any(!selected_samples %in% D_spots$sample_id)) stop('Preselected spatial sections missing from spot roster')
D_spots$qc_ok <- as_flag(D_spots$official_passed_qc)
D_spots$region_ok <- as_flag(D_spots$primary_inference_eligible)
D_spots$score <- as.numeric(D_spots$AUCell_upKpy_314)
D_map <- D_spots[D_spots$sample_id %in% selected_samples & D_spots$qc_ok & D_spots$region_ok &
                   is.finite(D_spots$image_pixel_x) & is.finite(D_spots$image_pixel_y) & is.finite(D_spots$score), ]
D_select <- D_select[match(selected_samples, D_select$sample_id), ]
D_map$patient_id <- as.character(D_map$patient_id)
D_map$map_label <- factor(paste0('P', D_map$patient_id), levels = paste0('P', D_select$patient_id))
write_tab(D_select, 'FIG2D_DISPLAYED_SECTIONS.tsv')
write_tab(data.frame(sample_id = selected_samples, patient_id = D_select$patient_id,
                     n_spots = as.integer(table(factor(D_map$sample_id, levels = selected_samples)))),
          'FIG2D_DISPLAYED_SECTION_COUNTS.tsv')
pD <- ggplot(D_map, aes(image_pixel_x, image_pixel_y, colour = score)) +
  geom_point(size = .68, alpha = .96, shape = 16) +
  facet_wrap(~map_label, nrow = 1) +
  scale_x_continuous(breaks = NULL, expand = expansion(mult = .035)) +
  scale_y_reverse(breaks = NULL, expand = expansion(mult = .035)) +
  scale_colour_gradientn(colours = c('#234C73', '#438E9A', '#9CC7A3', '#E2C96E', '#B94E4D'),
                         limits = range(D_map$score, na.rm = TRUE), name = 'AUCell score') +
  coord_equal() +
  labs(tag = 'D', title = 'Spatial distribution of the frozen 314-gene AUCell score') +
  theme_void(base_family = 'Arial', base_size = 6) +
  theme(plot.title = element_text(size = 7.3, face = 'bold', colour = '#162127',
                                  margin = margin(l = 12, b = 1.5)),
        plot.tag = element_text(size = 9.5, face = 'bold', colour = '#111111'),
        plot.tag.position = c(0, 1), plot.title.position = 'plot',
        strip.text = element_text(size = 5.5, face = 'bold', colour = '#39454C'),
        legend.position = 'bottom', legend.text = element_text(size = 5.2),
        legend.title = element_text(size = 5.4), legend.key.width = unit(15, 'mm'),
        plot.margin = margin(2.5, 2.5, 2.5, 2.5))

## E | Patient-level regional scores.
D_patient <- read_tab('D_PATIENT_REGION_SUMMARY.tsv')
D_tests <- read_tab('D_PATIENT_REGION_TESTS.tsv')
D_patient$patient_id <- as.character(D_patient$patient_id)
D_patient$region <- factor(D_patient$region, levels = c('Stroma', 'Interface', 'Tumor'))
D_patient$score <- as.numeric(D_patient$median_section_AUCell)
if (length(unique(D_patient$patient_id)) != 13L) stop('Expected 13 patient-level regional units')
e_range <- range(D_patient$score, na.rm = TRUE)
e_span <- diff(e_range)
e_y1 <- e_range[2] + .08 * e_span
e_height <- .05 * e_span
region_cols <- c('Stroma' = '#4C8F9A', 'Interface' = '#D1A044', 'Tumor' = '#B85050')
pE <- ggplot(D_patient, aes(region, score, group = patient_id)) +
  geom_line(colour = '#A8B0B4', alpha = .55, linewidth = .38) +
  geom_point(aes(fill = region), shape = 21, colour = 'white', stroke = .25, size = 1.65) +
  stat_summary(aes(group = region), fun = median, geom = 'point', shape = 23,
               size = 2.1, fill = 'white', colour = '#1B252A', stroke = .45) +
  scale_fill_manual(values = region_cols, guide = 'none') +
  scale_y_continuous(expand = expansion(mult = c(.04, .04))) +
  coord_cartesian(ylim = c(e_range[1] - .08 * e_span, e_y1 + .09 * e_span), clip = 'off') +
  labs(tag = 'E', title = 'Patient-level regional score', subtitle = 'n = 13 patients; all 3 regions',
       x = NULL, y = '314-gene AUCell') + theme_fig +
  theme(plot.margin = margin(2.5, 5, 2.5, 2.5), legend.position = 'none')
pair_specs <- list(c(1, 3, 'Tumor_vs_Stroma'))
for (i in seq_along(pair_specs)) {
  q <- as.numeric(D_tests$p_adjust_holm[match(pair_specs[[i]][3], D_tests$test)])
  pE <- add_bracket(pE, as.numeric(pair_specs[[i]][1]), as.numeric(pair_specs[[i]][2]),
                    e_y1, star_for(q), e_height)
}

## F | Signed-distance profile and fixed patient-paired inside/outside comparison.
F_curve <- read_tab('F_DISTANCE_CURVE.tsv')
F_pair <- read_tab('F_PATIENT_BOUNDARY_CONTRAST.tsv')
F_curve$bin_center_um <- as.numeric(F_curve$bin_center_um)
F_curve$median_centered_upkpy <- as.numeric(F_curve$median_centered_upkpy)
F_curve$q1 <- as.numeric(F_curve$q1); F_curve$q3 <- as.numeric(F_curve$q3)
F_curve$side <- factor(ifelse(F_curve$bin_center_um < 0, 'Tumour interior', 'Outside tumour'),
                       levels = c('Tumour interior', 'Outside tumour'))
F_cols <- c('Tumour interior' = '#B85050', 'Outside tumour' = '#4C8F9A')
F_curve_plot <- F_curve[is.finite(F_curve$median_centered_upkpy) & is.finite(F_curve$q1) & is.finite(F_curve$q3), ]
pFline <- ggplot(F_curve_plot, aes(bin_center_um, median_centered_upkpy, colour = side, fill = side, group = side)) +
  geom_ribbon(aes(ymin = q1, ymax = q3), alpha = .17, colour = NA) +
  geom_line(linewidth = .8, na.rm = TRUE) + geom_point(size = 1.1, na.rm = TRUE) +
  geom_vline(xintercept = 0, linewidth = .38, linetype = 'dashed', colour = '#4E5A60') +
  geom_hline(yintercept = 0, linewidth = .3, linetype = 'dotted', colour = '#7A858A') +
  scale_colour_manual(values = F_cols, name = NULL) + scale_fill_manual(values = F_cols, name = NULL) +
  scale_x_continuous(breaks = c(-600, -300, 0, 300, 600), expand = expansion(mult = c(.03, .03))) +
  labs(tag = 'F', title = 'upKpy score across the tumour boundary', x = expression(Signed~distance~(mu*m)),
       y = 'Centered AUCell') +
  theme_fig + theme(legend.position = 'top', legend.justification = 'right',
                    legend.key.width = unit(3, 'mm'), plot.margin = margin(2.5, 2.5, 2.5, 2.5))
F_pair$patient_id <- as.character(F_pair$patient_id)
F_pair$inner_score <- as.numeric(F_pair$inner_score); F_pair$outside_score <- as.numeric(F_pair$outside_score)
F_pair$offset <- seq(-.09, .09, length.out = nrow(F_pair))
F_pair_long <- rbind(data.frame(patient_id = F_pair$patient_id, region = 'Inside', x = 1 + F_pair$offset, score = F_pair$inner_score),
                     data.frame(patient_id = F_pair$patient_id, region = 'Outside', x = 2 + F_pair$offset, score = F_pair$outside_score))
F_pair_stat <- data.frame(x = 1.5, y = max(F_pair_long$score) + .004,
                          label = star_for(as.numeric(F_pair$paired_wilcoxon_p[1])))
pFpair <- ggplot() +
  geom_segment(data = F_pair, aes(x = 1 + offset, xend = 2 + offset, y = inner_score, yend = outside_score),
               colour = '#A9B1B5', alpha = .68, linewidth = .35) +
  geom_point(data = F_pair_long, aes(x, score, fill = region), shape = 21, size = 1.35,
             colour = 'white', stroke = .25) +
  stat_summary(data = F_pair_long, aes(x = ifelse(region == 'Inside', 1, 2), y = score, group = region),
               fun = median, geom = 'point', shape = 95, size = 4, colour = '#1C252A') +
  annotate('text', x = F_pair_stat$x, y = F_pair_stat$y, label = F_pair_stat$label, size = 3, fontface = 'bold') +
  scale_fill_manual(values = c('Inside' = '#B85050', 'Outside' = '#4C8F9A'), guide = 'none') +
  scale_x_continuous(breaks = 1:2, labels = c('Inside', 'Outside'), limits = c(.65, 2.35)) +
  coord_cartesian(ylim = c(min(F_pair_long$score) - .003, F_pair_stat$y + .004)) +
  labs(subtitle = '13 paired patients', x = NULL, y = NULL) + theme_fig +
  theme(plot.subtitle = element_text(size = 5.2, hjust = .5, margin = margin(l = 0, b = 2)),
        axis.text.x = element_text(size = 5.1), axis.text.y = element_text(size = 4.9),
        axis.title.y = element_blank(), panel.grid.major.y = element_line(linewidth = .25, colour = '#E8ECEE'),
        plot.margin = margin(5.5, 2.5, 2.5, 2.5))
pF <- (pFline | pFpair) + plot_layout(widths = c(1.55, .85))

## G/H | Unified V15 scores and frozen integrated UMAP.
V15 <- read_tab('V15_ALL_EPITHELIAL_AUCELL_SCORES.tsv.gz')
if (anyDuplicated(V15$cell_id) || nrow(V15) != 49714L) stop('V15 score table cell roster failed uniqueness/count check')
if (any(!is.finite(V15$UMAP_1)) || any(!is.finite(V15$UMAP_2)) ||
    any(!is.finite(V15$pyruvate_aucell)) || any(!is.finite(V15$upkpy_aucell))) stop('Non-finite V15 coordinates or scores')
V15 <- V15[order(V15$pyruvate_aucell), ]
umap_cols <- c('#243C66', '#357F91', '#7BB6A0', '#E2C96C', '#B64C4D')
umap_plot <- function(d, score, tag, title) {
  lim <- range(d[[score]], finite = TRUE)
  ggplot(d, aes(UMAP_1, UMAP_2, colour = .data[[score]])) +
    geom_point(size = .22, alpha = .86) + coord_equal() +
    scale_colour_gradientn(colours = umap_cols, limits = lim, name = 'AUCell score',
                           guide = guide_colourbar(barheight = unit(16, 'mm'), barwidth = unit(2.2, 'mm'),
                                                   title.position = 'top', title.theme = element_text(size = 5.2),
                                                   label.theme = element_text(size = 5.0))) +
    labs(tag = tag, title = title, subtitle = paste0(format(nrow(d), big.mark = ','), ' epithelial cells'),
         x = 'UMAP 1', y = 'UMAP 2') +
    theme_fig + theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
                      axis.text = element_blank(), legend.position = 'right',
                      plot.margin = margin(2.5, 1.5, 2.5, 1.5))
}
pG <- umap_plot(V15, 'pyruvate_aucell', 'G', 'Pyruvate metabolism AUCell')
pH <- umap_plot(V15, 'upkpy_aucell', 'H', 'upKpy-associated AUCell')

## I/J | Patient is the unit; BH correction across four prespecified comparisons.
P_mal <- read_tab('V15_PATIENT_MALIGNANCY_SUMMARIES.tsv')
P_stage <- read_tab('V15_GSE189357_STAGE_PATIENT_SUMMARIES.tsv')
pair_test_for <- function(score_col) {
  nm <- P_mal[P_mal$malignancy_label == 'Normal epithelial', c('dataset','patient_id',score_col)]
  ml <- P_mal[P_mal$malignancy_label == 'Malignant epithelial', c('dataset','patient_id',score_col)]
  names(nm)[3] <- 'normal'; names(ml)[3] <- 'malignant'
  z <- merge(nm, ml, by = c('dataset','patient_id'))
  if (nrow(z) != 33L) stop('Unexpected paired patient count in V15 malignancy summaries')
  z$pseudo_offset <- seq(-.11, .11, length.out = nrow(z))
  list(data = z, p = wilcox.test(z$malignant, z$normal, paired = TRUE, exact = FALSE)$p.value)
}
stage_test_for <- function(score_col) {
  a <- P_stage[P_stage$pathology_stage == 'AIS', c('patient_id', score_col)]
  i <- P_stage[P_stage$pathology_stage == 'IAC', c('patient_id', score_col)]
  names(a)[2] <- 'score'; names(i)[2] <- 'score'
  if (nrow(a) != 3L || nrow(i) != 3L) stop('Unexpected AIS/IAC patient counts')
  data <- rbind(data.frame(patient_id = a$patient_id, stage = 'AIS', score = as.numeric(a$score)),
                data.frame(patient_id = i$patient_id, stage = 'IAC', score = as.numeric(i$score)))
  list(data = data, p = wilcox.test(i$score, a$score, paired = FALSE, exact = FALSE)$p.value)
}
py_pair <- pair_test_for('pyruvate_patient_median')
uk_pair <- pair_test_for('upkpy_patient_median')
py_stage <- stage_test_for('pyruvate_patient_median')
uk_stage <- stage_test_for('upkpy_patient_median')
tests <- data.frame(score = c('pyruvate','pyruvate','upKpy','upKpy'),
                    comparison = c('Normal vs Malignant','AIS vs IAC','Normal vs Malignant','AIS vs IAC'),
                    unit = 'patient', n = c(33,6,33,6),
                    p_value = c(py_pair$p, py_stage$p, uk_pair$p, uk_stage$p), stringsAsFactors = FALSE)
tests$q_BH_four_tests <- p.adjust(tests$p_value, method = 'BH')
tests$star <- star_for(tests$q_BH_four_tests)
display_decision <- tests
display_decision$displayed_in_main_figure <- display_decision$comparison == 'Normal vs Malignant'
display_decision$display_reason <- ifelse(display_decision$displayed_in_main_figure,
                                          'Shown in Figure 2I/J as a paired patient-level contrast',
                                          'Not displayed in the main figure; exploratory AIS/IAC comparison was non-significant and is retained in the complete result table')
write_tab(display_decision, 'FIG2I_J_DISPLAY_DECISION.tsv')
write_tab(tests, 'FIG2I_J_PATIENT_LEVEL_TESTS.tsv')
write_tab(rbind(data.frame(score='pyruvate', comparison='Normal vs Malignant', patient_id=py_pair$data$patient_id,
                            dataset=py_pair$data$dataset, group1=py_pair$data$normal, group2=py_pair$data$malignant,
                            delta=py_pair$data$malignant-py_pair$data$normal),
                data.frame(score='upKpy', comparison='Normal vs Malignant', patient_id=uk_pair$data$patient_id,
                            dataset=uk_pair$data$dataset, group1=uk_pair$data$normal, group2=uk_pair$data$malignant,
                            delta=uk_pair$data$malignant-uk_pair$data$normal)),
          'FIG2I_J_PAIRED_PATIENT_VALUES.tsv')
write_tab(rbind(data.frame(score='pyruvate', comparison='AIS vs IAC', patient_id=py_stage$data$patient_id,
                            dataset='GSE189357', stage=py_stage$data$stage, score_value=py_stage$data$score),
                data.frame(score='upKpy', comparison='AIS vs IAC', patient_id=uk_stage$data$patient_id,
                            dataset='GSE189357', stage=uk_stage$data$stage, score_value=uk_stage$data$score)),
          'FIG2I_J_STAGE_PATIENT_VALUES.tsv')
paired_panel <- function(obj, score_name, tag, title, ylim) {
  z <- obj$data
  ytop <- ylim[2] - .15 * diff(ylim)
  br_h <- .025 * diff(ylim)
  p <- ggplot(z) +
    geom_segment(aes(x = 1 + pseudo_offset, xend = 2 + pseudo_offset, y = normal, yend = malignant),
                 colour = '#A6AFB3', alpha = .62, linewidth = .34) +
    geom_point(aes(x = 1 + pseudo_offset, y = normal), colour = '#4C8F9A', size = 1.1) +
    geom_point(aes(x = 2 + pseudo_offset, y = malignant), colour = '#B85050', size = 1.1) +
  annotate('segment', x = .78, xend = 1.22, y = median(z$normal), yend = median(z$normal), linewidth = .6, colour = '#1D272C') +
  annotate('segment', x = 1.78, xend = 2.22, y = median(z$malignant), yend = median(z$malignant), linewidth = .6, colour = '#1D252A') +
    scale_x_continuous(breaks = 1:2, labels = c('Normal','Malignant'), limits = c(.65,2.35)) +
    scale_y_continuous(limits = ylim, breaks = scales::pretty_breaks(3)) +
    labs(tag = tag, title = title, subtitle = '33 paired patients', x = NULL,
         y = if (score_name == 'pyruvate') 'Pyruvate AUCell' else 'upKpy AUCell') +
    theme_fig + theme(plot.title = element_text(size = 7.1, face = 'bold', margin = margin(l = 12, b = 1)),
                      plot.subtitle = element_text(size = 5.0, margin = margin(l = 12, b = 1.5)),
                      axis.text.x = element_text(size = 5.0), axis.text.y = element_text(size = 5.0),
                      axis.title.y = element_text(size = 5.6), plot.margin = margin(2.5, 1.2, 2.5, 2.5))
  q <- tests$q_BH_four_tests[tests$score == ifelse(score_name == 'pyruvate','pyruvate','upKpy') & tests$comparison == 'Normal vs Malignant']
  add_bracket(p, 1, 2, ytop - br_h, star_for(q), br_h)
}
stage_panel <- function(obj, score_name, ylim) {
  z <- obj$data
  z$x <- NA_real_
  for (g in c('AIS','IAC')) {
    idx <- which(z$stage == g)
    z$x[idx] <- if (g == 'AIS') 1 + seq(-.055,.055,length.out=length(idx)) else 2 + seq(-.055,.055,length.out=length(idx))
  }
  ytop <- ylim[2] - .15 * diff(ylim); br_h <- .025 * diff(ylim)
  p <- ggplot(z, aes(x, score, colour = stage)) +
    geom_point(size = 1.8) +
    stat_summary(aes(x = ifelse(stage == 'AIS', 1, 2), group = stage), fun = median,
                 geom = 'point', shape = 95, size = 4, colour = '#1D272C') +
    scale_colour_manual(values = c('AIS' = '#4C8F9A', 'IAC' = '#B85050'), guide = 'none') +
    scale_x_continuous(breaks = 1:2, labels = c('AIS','IAC'), limits = c(.65,2.35)) +
    scale_y_continuous(limits = ylim, breaks = scales::pretty_breaks(3)) +
    labs(subtitle = 'AIS vs IAC | 3 patients/group', x = NULL, y = NULL) +
    theme_fig + theme(plot.subtitle = element_text(size = 5.0, hjust = .5, margin = margin(l = 0, b = 1.5)),
                      axis.text.x = element_text(size = 5.0), axis.text.y = element_text(size = 5.0),
                      axis.title.y = element_blank(), plot.margin = margin(6, 2.5, 2.5, 1.2))
  q <- tests$q_BH_four_tests[tests$score == ifelse(score_name == 'pyruvate','pyruvate','upKpy') & tests$comparison == 'AIS vs IAC']
  add_bracket(p, 1, 2, ytop - br_h, star_for(q), br_h)
}
py_ylim <- range(c(py_pair$data$normal, py_pair$data$malignant, py_stage$data$score), finite = TRUE)
py_ylim <- c(py_ylim[1] - .06 * diff(py_ylim), py_ylim[2] + .32 * diff(py_ylim))
uk_ylim <- range(c(uk_pair$data$normal, uk_pair$data$malignant, uk_stage$data$score), finite = TRUE)
uk_ylim <- c(uk_ylim[1] - .06 * diff(uk_ylim), uk_ylim[2] + .32 * diff(uk_ylim))
# R4 removes only the nonsignificant AIS/IAC display panels; original patient-level tests and values remain in the audit tables.
pI <- paired_panel(py_pair, 'pyruvate', 'I', 'Pyruvate metabolism score', py_ylim)
pJ <- paired_panel(uk_pair, 'upKpy', 'J', 'upKpy-associated score', uk_ylim)

## Tall, left-column panel A matches the Figure 1 label style and the original
## Figure 2 hierarchy. B/C/D stack in the right column; lower bands retain E-J.
top_right <- (wrap_elements(full = pB) / wrap_elements(full = pC) / wrap_elements(full = pD)) +
  plot_layout(heights = c(.70, 1.25, 1.02))
top_block <- (wrap_elements(full = pA) | wrap_elements(full = top_right)) +
  plot_layout(widths = c(.62, 1))
row4 <- (pE | wrap_elements(full = pF)) + plot_layout(widths = c(.95, 1.2))
row5 <- (pG | pH) + plot_layout(widths = c(1, 1))
row6 <- (wrap_elements(full = pI) | wrap_elements(full = pJ)) + plot_layout(widths = c(1, 1))
figure2 <- top_block / row4 / row5 / row6 +
  plot_layout(heights = c(3.75, 1, 1.02, 1.12), guides = 'keep') +
  plot_annotation(theme = theme(plot.background = element_rect(fill = 'white', colour = NA)))

stem <- file.path(figdir, 'Figure2_composite_R4')
# The Windows Ragg device cannot write through the task's A: ASCII alias. Export
# vector masters here; export 600-dpi PNG/TIFF from the PDF with Poppler in
# export_rasters.ps1 so raster and vector deliverables share identical layout.
ggsave(paste0(stem, '.pdf'), figure2, width = 183, height = 285, units = 'mm',
       device = grDevices::cairo_pdf, bg = 'white', limitsize = FALSE)
ggsave(paste0(stem, '.svg'), figure2, width = 183, height = 285, units = 'mm',
       device = grDevices::svg, bg = 'white', limitsize = FALSE)
ggsave(file.path(figdir, 'Figure2_C_volcano_R4.pdf'), pC, width = 111, height = 82, units = 'mm',
       device = grDevices::cairo_pdf, bg = 'white', limitsize = FALSE)
ggsave(file.path(figdir, 'Figure2_C_volcano_R4.svg'), pC, width = 111, height = 82, units = 'mm',
       device = grDevices::svg, bg = 'white', limitsize = FALSE)
write_tab(data.frame(panel = LETTERS[1:10], panel_label = LETTERS[1:10],
                     plotted_source = c('TSS CUT&Tag CPM and deepTools matrix','Kpy target x TCGA-up gene intersection',
                                        'FINAL04 58-pair TCGA DESeq2 protein-coding table','Three top-ranked eligible spatial sections',
                                        'Patient-level regional medians, n=13','Patient-summary signed-distance bins and paired contrast',
                                        'V15 all-epithelial integrated UMAP + pyruvate AUCell','V15 all-epithelial integrated UMAP + upKpy AUCell',
                                        'V15 patient-level paired Normal/Malignant pyruvate scores','V15 patient-level upKpy Normal/Malignant and AIS/IAC scores')),
          'FIG2_PANEL_SOURCE_SUMMARY.tsv')
write_tab(as.data.frame(table(V15$dataset, V15$malignancy_label), stringsAsFactors = FALSE),
          'FIG2V15_CELL_COUNTS_BY_DATASET_LABEL.tsv')
write_tab(data.frame(metric = c('TSS matrix genes','TSS heatmap rows displayed per replicate','D representative sections','D displayed spots',
                                'Spatial regional patients','Boundary distance bins','Boundary contrast patients',
                                'V15 epithelial cells','V15 datasets','V15 patients','Normal/Malignant paired patients'),
                     value = c(nrow(A_matrix), length(pos), length(selected_samples), nrow(D_map),
                               length(unique(D_patient$patient_id)), nrow(F_curve), nrow(F_pair), nrow(V15),
                               length(unique(V15$dataset)), length(unique(V15$patient_id)), nrow(py_pair$data))),
          'FIG2_RENDER_QA_COUNTS.tsv')
cat('Figure 2 R4 rendered; nonsignificant AIS-IAC display panels omitted.\n')
cat('Panels A-J; V15 epithelial cells:', nrow(V15), '; patients:', length(unique(V15$patient_id)), '\n')
cat('Venn counts:\n'); print(venn_counts)
cat('Patient-level tests:\n'); print(tests)
cat('Output:', stem, '\n')





