options(stringsAsFactors = FALSE, width = 160)
.libPaths(c("external_data/KPYV2_RLIB", .libPaths()))
suppressPackageStartupMessages(library(AUCell))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(reticulate))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(svglite))
use_python("external_data/ANACONDA/python.exe", required = TRUE)

root <- "external_data/KPY_FGHI_IO_20261023T181424Z"
out <- file.path(root, "out")
figdir <- file.path(out, "03_figures")
tabdir <- file.path(out, "02_tables")
auditdir <- file.path(out, "06_audit")
logdir <- file.path(out, "05_logs")
logf <- file.path(logdir, "RUN_ANALYSIS.txt")
sink(logf, split = TRUE)
cat("KPY_FIG2FGHI_RUN_UTC_START=2026-10-23T18:14:24Z\n")
cat("R_VERSION=", R.version.string, "; AUCell=", as.character(packageVersion("AUCell")), "; Matrix=", as.character(packageVersion("Matrix")), "; data.table=", as.character(packageVersion("data.table")), "; ggplot2=", as.character(packageVersion("ggplot2")), "; patchwork=", as.character(packageVersion("patchwork")), "; svglite=", as.character(packageVersion("svglite")), "\n", sep = "")
stopifnot(as.character(packageVersion("AUCell")) == "1.34.0")

write_plot <- function(p, stem, width, height) {
  png_file <- file.path(figdir, paste0(stem, ".png"))
  grDevices::png(png_file, width = width, height = height, units = "in", res = 360, bg = "white", type = if (capabilities("cairo")) "cairo" else "windows")
  print(p)
  grDevices::dev.off()
  ggsave(file.path(figdir, paste0(stem, ".pdf")), p, width = width, height = height, device = grDevices::cairo_pdf, bg = "white")
  ggsave(file.path(figdir, paste0(stem, ".svg")), p, width = width, height = height, device = svglite::svglite, bg = "white")
}
base_theme <- theme_classic(base_size = 11) + theme(
  plot.title = element_text(face = "bold", size = 12, hjust = 0),
  axis.title = element_text(face = "plain"),
  axis.text = element_text(color = "#222222"),
  legend.title = element_text(face = "plain"),
  legend.key.height = grid::unit(0.45, "cm"),
  plot.margin = margin(8, 10, 8, 10)
)

## Figure 2F: exact-key join, inherited frozen signed distance and eligibility.
f1 <- fread(file.path(root, "fig1f", "01_tables", "FIG1F_SPOT_SIGNED_DISTANCE_METABOLISM.tsv.gz"), showProgress = FALSE)
f2d <- fread(file.path(root, "fig2d", "02_tables", "FIG2D_UPKPY_AUCELL_UCELL_SPOT_SCORES.tsv.gz"), showProgress = FALSE)
f1[, key := paste(sample_id, barcode, sep = "\t")]
f2d[, key := paste(sample_id, spot_barcode, sep = "\t")]
if (anyDuplicated(f1$key) || anyDuplicated(f2d$key)) stop("2F join keys are not unique; refusing ambiguous join")
f2mini <- f2d[, .(key, fig2d_patient_id = patient_id, AUCell_upKpy_314, official_passed_qc, primary_inference_eligible, fig2d_region_eligible = region_eligible)]
f2 <- merge(f1, f2mini, by = "key", all.x = TRUE, sort = FALSE)
if (nrow(f2) != nrow(f1)) stop("2F left join changed FIG1F row count")
f2[, spot_barcode := barcode]
f2[, upkpy_aucell := as.numeric(AUCell_upKpy_314)]
f2[, official_qc := !is.na(official_QC_flag) & official_QC_flag & !is.na(official_passed_qc) & official_passed_qc]
f2[, region_qc := !is.na(region_eligible) & region_eligible & !is.na(fig2d_region_eligible) & fig2d_region_eligible & !is.na(primary_inference_eligible) & primary_inference_eligible]
f2[, analysis_eligible := official_qc & region_qc & !is.na(distance_metric_usable) & distance_metric_usable & is.finite(signed_distance_um) & is.finite(upkpy_aucell)]
f2[, analysis_exclusion_reason := fifelse(!is.finite(upkpy_aucell), "MATCHED_UPKPY_SCORE_MISSING", fifelse(!official_qc, "OFFICIAL_QC_FAIL_OR_MISSING", fifelse(!region_qc, "REGION_OR_PRIMARY_ELIGIBILITY_FAIL", fifelse(!distance_metric_usable, "DISTANCE_METRIC_UNUSABLE", fifelse(!is.finite(signed_distance_um), "SIGNED_DISTANCE_MISSING", "ELIGIBLE")))))]
f2[, curve_range_included := analysis_eligible & signed_distance_um >= -600 & signed_distance_um < 600]
f2[, boundary_window_included := analysis_eligible & (signed_distance_um >= -300 & signed_distance_um < 0 | signed_distance_um > 0 & signed_distance_um <= 300)]
f2[, `:=`(official_qc = as.logical(official_qc), region_qc = as.logical(region_qc), analysis_eligible = as.logical(analysis_eligible), curve_range_included = as.logical(curve_range_included), boundary_window_included = as.logical(boundary_window_included))]
fwrite(f2[, .(sample_id, patient_id, spot_barcode, SpaCET_region, signed_distance_um, upkpy_aucell, distance_metric_usable, official_qc, official_QC_flag, official_passed_qc, region_eligible, fig2d_region_eligible, primary_inference_eligible, analysis_eligible, analysis_exclusion_reason, curve_range_included, boundary_window_included, image_pixel_x, image_pixel_y, pathology_label)], file.path(tabdir, "FIG2F_SPOT_SIGNED_DISTANCE_UPKPY.tsv.gz"), sep = "\t", compress = "gzip", na = "NA")
fwrite(f2[!is.finite(upkpy_aucell), .(sample_id, patient_id, spot_barcode, signed_distance_um, official_qc, region_qc, distance_metric_usable, analysis_exclusion_reason)], file.path(auditdir, "FIG2F_MATCHED_SPOT_SCORE_MISSING.tsv"), sep = "\t", na = "NA")
fwrite(f2d[!key %in% f1$key, .(sample_id, patient_id, spot_barcode, AUCell_upKpy_314, official_passed_qc, primary_inference_eligible, region_eligible)], file.path(auditdir, "FIG2F_SCORE_SPOTS_WITHOUT_FROZEN_DISTANCE.tsv.gz"), sep = "\t", compress = "gzip", na = "NA")
fwrite(data.table(metric = c("FIG1F_distance_rows", "FIG2D_score_rows", "exact_key_matches", "FIG1F_rows_without_score_key", "FIG2D_rows_without_distance_key", "matched_rows_with_missing_score", "analysis_eligible_rows", "curve_range_rows", "unique_sections", "unique_patients"), value = c(nrow(f1), nrow(f2d), sum(f1$key %in% f2d$key), sum(!f1$key %in% f2d$key), sum(!f2d$key %in% f1$key), sum(!is.finite(f2$upkpy_aucell)), sum(f2$analysis_eligible), sum(f2$curve_range_included), uniqueN(f2$sample_id), uniqueN(f2$patient_id))), file.path(auditdir, "FIG2F_JOIN_AND_ELIGIBILITY_SUMMARY.tsv"), sep = "\t")
cat("2F_EXACT_JOIN rows_distance=", nrow(f1), " rows_score=", nrow(f2d), " matched=", sum(f1$key %in% f2d$key), " distance_only=", sum(!f1$key %in% f2d$key), " score_only=", sum(!f2d$key %in% f1$key), " matched_score_missing=", sum(!is.finite(f2$upkpy_aucell)), "\n", sep = "")
cat("2F_ELIGIBLE=", sum(f2$analysis_eligible), " sections=", uniqueN(f2$sample_id), " patients=", uniqueN(f2$patient_id), "\n", sep = "")

curve <- f2[curve_range_included == TRUE]
section_base <- curve[, .(section_baseline = median(upkpy_aucell, na.rm = TRUE)), by = .(sample_id, patient_id)]
curve <- merge(curve, section_base, by = c("sample_id", "patient_id"), all.x = TRUE, sort = FALSE)
curve[, centered_upkpy := upkpy_aucell - section_baseline]
breaks <- seq(-600, 600, by = 100)
curve <- curve[signed_distance_um != 0]
curve[, bin_id := findInterval(signed_distance_um, breaks, rightmost.closed = FALSE)]
curve <- curve[bin_id >= 1L & bin_id < length(breaks)]
curve[, `:=`(bin_lower_um = breaks[bin_id], bin_upper_um = breaks[bin_id + 1L], bin_center_um = (breaks[bin_id] + breaks[bin_id + 1L]) / 2)]
section_bins <- curve[, .(n_spots = .N, n_distinct_positions = uniqueN(paste(format(image_pixel_x, digits = 10), format(image_pixel_y, digits = 10), sep = "|")), centered_score_median = median(centered_upkpy, na.rm = TRUE)), by = .(sample_id, patient_id, bin_id, bin_lower_um, bin_upper_um, bin_center_um)]
section_bins[, reliable_bin := n_spots >= 10L]
fwrite(section_bins, file.path(tabdir, "FIG2F_SECTION_DISTANCE_BINS.tsv"), sep = "\t", na = "NA")
patient_bins <- section_bins[reliable_bin == TRUE, .(n_sections = .N, section_bin_spots = sum(n_spots), centered_upkpy = median(centered_score_median, na.rm = TRUE)), by = .(patient_id, bin_id, bin_lower_um, bin_upper_um, bin_center_um)]
fwrite(patient_bins, file.path(tabdir, "FIG2F_PATIENT_DISTANCE_BINS.tsv"), sep = "\t", na = "NA")
patient_curve_summary <- patient_bins[, .(n_patients = .N, median_centered_upkpy = median(centered_upkpy, na.rm = TRUE), q1 = as.numeric(quantile(centered_upkpy, 0.25, na.rm = TRUE)), q3 = as.numeric(quantile(centered_upkpy, 0.75, na.rm = TRUE))), by = .(bin_id, bin_lower_um, bin_upper_um, bin_center_um)]
all_bins <- data.table(bin_id = seq_len(length(breaks) - 1L), bin_lower_um = breaks[-length(breaks)], bin_upper_um = breaks[-1L], bin_center_um = (breaks[-length(breaks)] + breaks[-1L]) / 2)
patient_curve_summary <- merge(all_bins, patient_curve_summary, by = c("bin_id", "bin_lower_um", "bin_upper_um", "bin_center_um"), all.x = TRUE, sort = TRUE)
fwrite(patient_curve_summary, file.path(tabdir, "FIG2F_DISTANCE_CURVE_PATIENT_SUMMARY.tsv"), sep = "\t", na = "NA")

boundary_rows <- f2[analysis_eligible == TRUE]
section_boundary <- boundary_rows[, {
  inn <- .SD[signed_distance_um >= -300 & signed_distance_um < 0]
  out <- .SD[signed_distance_um > 0 & signed_distance_um <= 300]
  pos_n <- function(z) if (!nrow(z)) 0L else uniqueN(paste(format(z$image_pixel_x, digits = 10), format(z$image_pixel_y, digits = 10), sep = "|"), na.rm = TRUE)
  list(inner_n = nrow(inn), outside_n = nrow(out), inner_n_positions = pos_n(inn), outside_n_positions = pos_n(out), inner_median = if (nrow(inn)) median(inn$upkpy_aucell, na.rm = TRUE) else NA_real_, outside_median = if (nrow(out)) median(out$upkpy_aucell, na.rm = TRUE) else NA_real_)
}, by = .(sample_id, patient_id)]
section_boundary[, section_eligible := inner_n >= 20L & outside_n >= 20L & inner_n_positions >= 2L & outside_n_positions >= 2L]
fwrite(section_boundary, file.path(tabdir, "FIG2F_SECTION_BOUNDARY_QC.tsv"), sep = "\t", na = "NA")
patient_boundary <- section_boundary[section_eligible == TRUE, .(n_eligible_sections = .N, inner_n = sum(inner_n), outside_n = sum(outside_n), inner_score = median(inner_median, na.rm = TRUE), outside_score = median(outside_median, na.rm = TRUE)), by = patient_id]
patient_boundary[, inner_minus_outside := inner_score - outside_score]
boundary_test <- data.table(test = "Two-sided paired Wilcoxon signed-rank; patient-level; fixed windows -300<=d<0 vs 0<d<=300", n_patients = nrow(patient_boundary), median_inner = if (nrow(patient_boundary)) median(patient_boundary$inner_score) else NA_real_, median_outside = if (nrow(patient_boundary)) median(patient_boundary$outside_score) else NA_real_, median_inner_minus_outside = if (nrow(patient_boundary)) median(patient_boundary$inner_minus_outside) else NA_real_, n_positive_differences = sum(patient_boundary$inner_minus_outside > 0, na.rm = TRUE), p_value = NA_real_, test_status = "NOT_RUN")
if (nrow(patient_boundary) >= 6L) {
  wt <- suppressWarnings(wilcox.test(patient_boundary$inner_score, patient_boundary$outside_score, paired = TRUE, exact = FALSE, conf.int = FALSE))
  boundary_test[, `:=`(p_value = wt$p.value, test_status = "RUN; n>=6 fixed F1F gate")]
}
patient_boundary[, `:=`(paired_wilcoxon_p = boundary_test$p_value, test_status = boundary_test$test_status)]
fwrite(patient_boundary, file.path(tabdir, "FIG2F_PATIENT_BOUNDARY_CONTRAST.tsv"), sep = "\t", na = "NA")
fwrite(boundary_test, file.path(tabdir, "FIG2F_BOUNDARY_TEST_SUMMARY.tsv"), sep = "\t", na = "NA")

p2f <- ggplot(patient_curve_summary, aes(x = bin_center_um, y = median_centered_upkpy, group = 1)) +
  geom_ribbon(aes(ymin = q1, ymax = q3), fill = "#E99A92", alpha = 0.28, na.rm = TRUE) +
  geom_line(color = "#C94F4B", linewidth = 0.9, na.rm = TRUE) +
  geom_point(color = "#C94F4B", size = 1.7, na.rm = TRUE) +
  geom_vline(xintercept = 0, color = "#777777", linetype = "dashed", linewidth = 0.55) +
  annotate("text", x = -360, y = Inf, label = "Tumor", vjust = 1.6, color = "#9E3836", fontface = "bold", size = 3.5) +
  annotate("text", x = 360, y = Inf, label = "Outside tumor", vjust = 1.6, color = "#555555", fontface = "bold", size = 3.5) +
  scale_x_continuous(breaks = seq(-600, 600, 200), limits = c(-600, 600), expand = expansion(mult = c(0, 0))) +
  labs(title = "F  upKpy-associated score across the tumor boundary", x = "Distance to tumor boundary (µm)", y = "Centered upKpy-associated AUCell score", caption = "Patient-balanced medians; ribbon = inter-patient IQR. Empty bins remain disconnected.") + base_theme +
  theme(plot.caption = element_text(size = 8, color = "#555555", hjust = 0))
write_plot(p2f, "Fig2F_Boundary_UpKpy", 7.0, 4.7)

## Figure 2G/H: AUCell on the same frozen GSE189357 epithelial cells and UMAP.
roster <- fread(file.path(auditdir, "GSE189357_EPITHELIAL_FROZEN_ROSTER.tsv.gz"), showProgress = FALSE)
cat("2G/H_UMAP_SOURCE=GSE189357 source-specific original X_umap preserved as X_umap_source_original; mapped_source_umap_cells=", sum(is.finite(roster$umap_1) & is.finite(roster$umap_2)), "/", nrow(roster), "\n", sep = "")
gene_map <- fread(file.path(tabdir, "FIG2GH_FROZEN_GENE_SET_MAPPING.tsv"), showProgress = FALSE)
py_features <- unique(gene_map[set == "KEGG_Pyruvate_metabolism" & mapped == TRUE, feature_id])
upkpy_features <- unique(gene_map[set == "upKpy_frozen314" & mapped == TRUE, feature_id])
if (length(py_features) != 37L || length(upkpy_features) != 299L) stop("Frozen gene mapping counts changed from input audit; inspect inputs")
setnames(roster, old = c("global_cell_id", "global_patient_id", "reported_pathology_stage"), new = c("cell_id", "patient_id", "pathology_stage"), skip_absent = TRUE)
setnames(roster, old = c("umap_1", "umap_2"), new = c("UMAP_1", "UMAP_2"), skip_absent = TRUE)
setorder(roster, cell_id)
h5ad <- normalizePath(file.path(root, "integration", "objects", "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"), winslash = "/", mustWork = TRUE)
py_run_string(sprintf("import anndata; adata=anndata.read_h5ad(r'%s', backed='r'); obs_ids=adata.obs_names.astype(str).tolist(); var_ids=adata.var_names.astype(str).tolist(); var_syms=adata.var['gene_symbol'].astype(str).tolist(); nobs,nvar=adata.shape; adata.file.close()", h5ad))
obs_ids <- as.character(py_to_r(py$obs_ids)); var_ids <- as.character(py_to_r(py$var_ids))
cell_index <- match(roster$cell_id, obs_ids)
if (anyNA(cell_index) || anyDuplicated(cell_index)) stop("Frozen epithelial cell IDs cannot be mapped one-to-one into H5AD")
ord <- order(cell_index)
roster <- roster[ord]
cell_index <- cell_index[ord]
n_features <- length(var_ids)
auc_max_rank <- as.integer(ceiling(0.05 * n_features))
cat("2G/H scoring cells=", nrow(roster), " features=", n_features, " aucMaxRank=", auc_max_rank, " pyruvate_genes=", length(py_features), " upKpy_genes=", length(upkpy_features), "\n", sep = "")
if (n_features != 17226L || auc_max_rank != 862L) stop("Feature universe or aucMaxRank differs from frozen AUCell rule")
py_run_string(sprintf("import h5py, numpy as np, scipy.sparse as sp; hf=h5py.File(r'%s','r'); cnt=hf['layers/counts']; n_features=%d", h5ad, n_features))
py_run_string("def read_counts_chunk(start, end):\n    ptr = np.asarray(cnt['indptr'][start:end+1], dtype=np.int64)\n    lo = int(ptr[0]); hi = int(ptr[-1])\n    dat = np.asarray(cnt['data'][lo:hi])\n    idx = np.asarray(cnt['indices'][lo:hi], dtype=np.int64)\n    csr = sp.csr_matrix((dat, idx, ptr - lo), shape=(end-start, n_features))\n    return csr.T.tocsc()")
auc_scores <- matrix(NA_real_, nrow = 2L, ncol = nrow(roster), dimnames = list(c("pyruvate_aucell", "upkpy_aucell"), roster$cell_id))
batch_width <- 1000L
starts <- unique(((cell_index - 1L) %/% batch_width) * batch_width)
set.seed(20261023)
time0 <- Sys.time()
for (bi in seq_along(starts)) {
  lo0 <- starts[[bi]]
  hi0 <- min(lo0 + batch_width, length(obs_ids))
  ii <- which(cell_index > lo0 & cell_index <= hi0)
  if (!length(ii)) next
  xr <- py_to_r(py$read_counts_chunk(as.integer(lo0), as.integer(hi0)))
  if (!inherits(xr, "sparseMatrix")) stop("H5AD chunk did not convert to a sparse matrix")
  local <- cell_index[ii] - lo0
  expr <- xr[, local, drop = FALSE]
  if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")
  rownames(expr) <- var_ids
  colnames(expr) <- roster$cell_id[ii]
  ranks <- AUCell_buildRankings(expr, plotStats = FALSE, splitByBlocks = FALSE, keepZeroesAsNA = FALSE, verbose = FALSE)
  auc <- AUCell_calcAUC(list(Pyruvate_metabolism = py_features, upKpy_314 = upkpy_features), ranks, normAUC = TRUE, aucMaxRank = auc_max_rank, verbose = FALSE)
  sc <- as.matrix(AUCell::getAUC(auc))
  if (!all(c("Pyruvate_metabolism", "upKpy_314") %in% rownames(sc))) stop("AUCell returned unexpected gene set names")
  auc_scores["pyruvate_aucell", ii] <- sc["Pyruvate_metabolism", match(roster$cell_id[ii], colnames(sc))]
  auc_scores["upkpy_aucell", ii] <- sc["upKpy_314", match(roster$cell_id[ii], colnames(sc))]
  if (bi %% 5L == 0L || bi == length(starts)) cat("AUCELL_PROGRESS batch=", bi, "/", length(starts), " scored_cells=", sum(is.finite(auc_scores[1L, ])), " elapsed_min=", round(as.numeric(difftime(Sys.time(), time0, units = "mins")), 2), "\n", sep = "")
  rm(xr, expr, ranks, auc, sc)
  gc(verbose = FALSE)
}
py_run_string("hf.close()")
if (any(!is.finite(auc_scores))) stop("At least one cell did not receive finite AUCell values")
if (any(auc_scores < 0 | auc_scores > 1)) stop("AUCell normalized score out of [0,1]")
scored <- copy(roster)
scored[, `:=`(dataset = source_dataset, malignancy_label = malignancy_final, L1 = cell_type_L1, L2 = cell_type_L2, L3 = cell_type_L3, pathology_stage = pathology_stage, UMAP_1 = as.numeric(UMAP_1), UMAP_2 = as.numeric(UMAP_2), pyruvate_aucell = as.numeric(auc_scores["pyruvate_aucell", ]), upkpy_aucell = as.numeric(auc_scores["upkpy_aucell", ]), n_pyruvate_genes_matched = length(py_features), n_upkpy_genes_matched = length(upkpy_features), AUCell_aucMaxRank = auc_max_rank, AUCell_normAUC = TRUE)]
scored <- scored[, .(dataset, patient_id, cell_id, malignancy_label, L1, L2, L3, pathology_stage, UMAP_1, UMAP_2, pyruvate_aucell, upkpy_aucell, n_pyruvate_genes_matched, n_upkpy_genes_matched, AUCell_aucMaxRank, AUCell_normAUC, global_sample_id, source_sample_id)]
fwrite(scored, file.path(tabdir, "FIG2GH_EPITHELIAL_CELL_SCORES.tsv.gz"), sep = "\t", compress = "gzip", na = "NA")

score_long_summary <- rbindlist(list(scored[, .(score_name = "Pyruvate metabolism AUCell", median = median(pyruvate_aucell), q1 = quantile(pyruvate_aucell, 0.25), q3 = quantile(pyruvate_aucell, 0.75), n_cells = .N), by = .(dataset, malignancy_label, pathology_stage)], scored[, .(score_name = "upKpy 314-gene AUCell", median = median(upkpy_aucell), q1 = quantile(upkpy_aucell, 0.25), q3 = quantile(upkpy_aucell, 0.75), n_cells = .N), by = .(dataset, malignancy_label, pathology_stage)]))
fwrite(score_long_summary, file.path(tabdir, "FIG2GH_SCORE_DISTRIBUTION_SUMMARY.tsv"), sep = "\t", na = "NA")
setorderv(scored, c("pyruvate_aucell", "cell_id"))
umap_common <- theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 12, hjust = 0), legend.title = element_text(size = 9), legend.text = element_text(size = 8), plot.margin = margin(8, 8, 8, 8))
score_palette <- c("#244B9B", "#57A6D8", "#F3D36B", "#D84932")
p2g <- ggplot(scored, aes(UMAP_1, UMAP_2, color = pyruvate_aucell)) + geom_point(size = 0.42, alpha = 0.9) + scale_color_gradientn(colors = score_palette, name = "AUCell score", labels = scales::label_number(accuracy = 0.01)) + coord_equal() + labs(title = "G  Pyruvate metabolism in epithelial cells") + umap_common
p2h <- ggplot(scored, aes(UMAP_1, UMAP_2, color = upkpy_aucell)) + geom_point(size = 0.42, alpha = 0.9) + scale_color_gradientn(colors = score_palette, name = "AUCell score", labels = scales::label_number(accuracy = 0.01)) + coord_equal() + labs(title = "H  upKpy-associated activity in epithelial cells") + umap_common
write_plot(p2g, "Fig2G_Pyruvate_Epithelial_UMAP", 6.6, 5.8)
write_plot(p2h, "Fig2H_upKpy_Epithelial_UMAP", 6.6, 5.8)

## Figure 2I: patient-level inference; cells show distributions only.
i_data <- scored[dataset == "GSE189357" & malignancy_label %in% c("Normal epithelial", "Malignant epithelial") & is.finite(pyruvate_aucell)]
patient_mal <- i_data[, .(n_cells = .N, patient_median_pyruvate = median(pyruvate_aucell), pathology_stages = paste(sort(unique(pathology_stage[!is.na(pathology_stage)])), collapse = ";")), by = .(patient_id, malignancy_label)]
fwrite(patient_mal, file.path(tabdir, "FIG2I_PATIENT_MALIGNANCY_SCORE_SUMMARY.tsv"), sep = "\t", na = "NA")
mal_wide <- dcast(patient_mal, patient_id ~ malignancy_label, value.var = "patient_median_pyruvate")
paired_ids <- if (all(c("Normal epithelial", "Malignant epithelial") %in% names(mal_wide))) mal_wide[is.finite(`Normal epithelial`) & is.finite(`Malignant epithelial`), patient_id] else character()
comparison_design <- if (length(paired_ids) >= 3L) "paired patient-level medians; same patients with both epithelial labels" else "unpaired patient-level medians; insufficient paired patients for the prespecified 3-pair minimum"
mal_p <- NA_real_
median_diff <- NA_real_
if (length(paired_ids) >= 3L) {
  paired_sub <- mal_wide[match(paired_ids, patient_id)]
  mal_p <- suppressWarnings(wilcox.test(paired_sub[["Malignant epithelial"]], paired_sub[["Normal epithelial"]], paired = TRUE, exact = FALSE)$p.value)
  median_diff <- median(paired_sub[["Malignant epithelial"]] - paired_sub[["Normal epithelial"]])
} else {
  g1 <- patient_mal[malignancy_label == "Malignant epithelial", patient_median_pyruvate]
  g0 <- patient_mal[malignancy_label == "Normal epithelial", patient_median_pyruvate]
  if (length(g1) >= 3L && length(g0) >= 3L) {
    mal_p <- suppressWarnings(wilcox.test(g1, g0, paired = FALSE, exact = FALSE)$p.value)
    median_diff <- median(g1) - median(g0)
  }
}
mal_summary <- data.table(comparison = "Malignant epithelial vs Normal epithelial", design = comparison_design, n_malignant_patients = uniqueN(patient_mal[malignancy_label == "Malignant epithelial", patient_id]), n_normal_patients = uniqueN(patient_mal[malignancy_label == "Normal epithelial", patient_id]), n_paired_patients = length(paired_ids), malignant_cells = sum(i_data$malignancy_label == "Malignant epithelial"), normal_cells = sum(i_data$malignancy_label == "Normal epithelial"), median_malignant_patient_score = median(patient_mal[malignancy_label == "Malignant epithelial", patient_median_pyruvate]), median_normal_patient_score = median(patient_mal[malignancy_label == "Normal epithelial", patient_median_pyruvate]), median_patient_level_difference = median_diff, p_value = mal_p, test_status = if (is.finite(mal_p)) "patient-level Wilcoxon performed" else "descriptive only; insufficient patient-level sample size")
fwrite(mal_summary, file.path(tabdir, "FIG2I_MALIGNANCY_COMPARISON.tsv"), sep = "\t", na = "NA")

stage_data <- scored[dataset == "GSE189357" & malignancy_label == "Malignant epithelial" & pathology_stage %in% c("AIS", "MIA", "IAC") & is.finite(pyruvate_aucell)]
patient_stage <- stage_data[, .(n_cells = .N, patient_median_pyruvate = median(pyruvate_aucell)), by = .(patient_id, pathology_stage)]
fwrite(patient_stage, file.path(tabdir, "FIG2I_PATIENT_STAGE_SCORE_SUMMARY.tsv"), sep = "\t", na = "NA")
stage_n <- patient_stage[, .(n_patients = uniqueN(patient_id), n_cells = sum(n_cells), median_patient_score = median(patient_median_pyruvate), q1_patient_score = quantile(patient_median_pyruvate, .25), q3_patient_score = quantile(patient_median_pyruvate, .75)), by = pathology_stage]
stage_n[, pathology_stage := factor(pathology_stage, levels = c("AIS", "MIA", "IAC"))]
setorder(stage_n, pathology_stage)
stage_patient_design <- patient_stage[, .(n_stages = uniqueN(pathology_stage)), by = patient_id]
independent_stages <- all(stage_patient_design$n_stages == 1L)
stage_p <- NA_real_; ais_iac_p <- NA_real_; kw_stat <- NA_real_; stage_test_status <- "descriptive only; insufficient patient counts or non-independent stage groups"
if (independent_stages && nrow(stage_n) == 3L && all(stage_n$n_patients >= 3L)) {
  kw <- kruskal.test(patient_median_pyruvate ~ pathology_stage, data = patient_stage)
  stage_p <- kw$p.value; kw_stat <- unname(kw$statistic)
  if (all(stage_n[pathology_stage %in% c("AIS", "IAC"), n_patients] >= 3L)) ais_iac_p <- suppressWarnings(wilcox.test(patient_median_pyruvate ~ pathology_stage, data = patient_stage[pathology_stage %in% c("AIS", "IAC")], exact = FALSE)$p.value)
  stage_test_status <- "patient-level independent-group Kruskal-Wallis; fixed AIS vs IAC Wilcoxon contrast"
}
stage_summary <- rbindlist(list(stage_n[, .(comparison = "Stage distribution", stage = as.character(pathology_stage), n_patients, n_cells, median_patient_score, q1_patient_score, q3_patient_score, statistic = NA_real_, p_value = NA_real_, design = if (independent_stages) "independent patient-stage groups" else "repeated patient-stage observations")], data.table(comparison = c("AIS-MIA-IAC overall", "AIS vs IAC fixed contrast"), stage = c("ALL", "AIS vs IAC"), n_patients = c(uniqueN(patient_stage$patient_id), uniqueN(patient_stage[pathology_stage %in% c("AIS", "IAC"), patient_id])), n_cells = c(sum(stage_data$pathology_stage %in% c("AIS", "MIA", "IAC")), sum(stage_data$pathology_stage %in% c("AIS", "IAC"))), median_patient_score = c(NA_real_, NA_real_), q1_patient_score = c(NA_real_, NA_real_), q3_patient_score = c(NA_real_, NA_real_), statistic = c(kw_stat, NA_real_), p_value = c(stage_p, ais_iac_p), design = c(stage_test_status, "fixed IAC vs AIS patient-level Wilcoxon; unadjusted planned contrast"))), fill = TRUE)
fwrite(stage_summary, file.path(tabdir, "FIG2I_PATHOLOGY_STAGE_COMPARISON.tsv"), sep = "\t", na = "NA")

cell_mal_counts <- i_data[, .(cells = .N, patients = uniqueN(patient_id)), by = malignancy_label]
cell_stage_counts <- stage_data[, .(cells = .N, patients = uniqueN(patient_id)), by = pathology_stage]
mal_levels <- c("Normal epithelial", "Malignant epithelial")
mal_factor_labels <- setNames(vapply(mal_levels, function(z) sprintf("%s\n(%d patients)", if (z == "Normal epithelial") "Normal" else "Malignant", uniqueN(patient_mal[malignancy_label == z, patient_id])), character(1)), mal_levels)
stage_factor_labels <- setNames(vapply(c("AIS", "MIA", "IAC"), function(z) sprintf("%s\n(%d patients)", z, uniqueN(patient_stage[pathology_stage == z, patient_id])), character(1)), c("AIS", "MIA", "IAC"))
i_data[, malignancy_label := factor(malignancy_label, levels = mal_levels)]
patient_mal[, malignancy_label := factor(malignancy_label, levels = mal_levels)]
paired_plot <- patient_mal[patient_id %in% paired_ids]
score_ylim <- range(i_data$pyruvate_aucell, stage_data$pyruvate_aucell, finite = TRUE)
p_i_left <- ggplot(i_data, aes(x = malignancy_label, y = pyruvate_aucell, fill = malignancy_label)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.65, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6, linewidth = 0.35) +
  geom_line(data = paired_plot, aes(x = malignancy_label, y = patient_median_pyruvate, group = patient_id), inherit.aes = FALSE, color = "#505050", alpha = 0.45, linewidth = 0.4) +
  geom_point(data = patient_mal, aes(x = malignancy_label, y = patient_median_pyruvate), inherit.aes = FALSE, shape = 21, size = 2, stroke = 0.35, fill = "white", color = "#222222", position = position_jitter(width = 0.045, height = 0)) +
  scale_x_discrete(labels = mal_factor_labels) + scale_fill_manual(values = c("Normal epithelial" = "#76A9E8", "Malignant epithelial" = "#E87572"), guide = "none") +
  coord_cartesian(ylim = score_ylim) + labs(title = "Malignancy", x = NULL, y = "Pyruvate metabolism AUCell score") + base_theme + theme(axis.text.x = element_text(size = 9))
stage_data[, pathology_stage := factor(pathology_stage, levels = c("AIS", "MIA", "IAC"))]
patient_stage[, pathology_stage := factor(pathology_stage, levels = c("AIS", "MIA", "IAC"))]
p_i_right <- ggplot(stage_data, aes(x = pathology_stage, y = pyruvate_aucell, fill = pathology_stage)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.65, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6, linewidth = 0.35) +
  geom_point(data = patient_stage, aes(x = pathology_stage, y = patient_median_pyruvate), inherit.aes = FALSE, shape = 21, size = 2.2, stroke = 0.4, fill = "white", color = "#222222", position = position_jitter(width = 0.055, height = 0)) +
  scale_x_discrete(labels = stage_factor_labels) + scale_fill_manual(values = c("AIS" = "#67B897", "MIA" = "#F3AE51", "IAC" = "#DB6259"), guide = "none") +
  coord_cartesian(ylim = score_ylim) + labs(title = "Pathology stage (malignant epithelium)", x = NULL, y = NULL) + base_theme + theme(axis.text.x = element_text(size = 9), axis.title.y = element_blank())
p2i <- (p_i_left | p_i_right) + plot_annotation(title = "I  Pyruvate metabolism score by epithelial malignancy and pathology stage", caption = "Violin/box = cell-level distributions; open points = patient medians. Inference is patient-level.") & theme(plot.title = element_text(face = "bold", size = 12), plot.caption = element_text(size = 8, color = "#555555", hjust = 0))
write_plot(p2i, "Fig2I_Pyruvate_Malignancy_and_Progression", 10.5, 5.2)

## Input, methods, figures and result summaries.
fwrite(data.table(panel = c("2F", "2G", "2H", "2I"), status = "PASS", dataset = c("GSE273378 / frozen semla + FIG2D score", "GSE189357", "GSE189357", "GSE189357"), n_rows_or_cells = c(sum(f2$analysis_eligible), nrow(scored), nrow(scored), nrow(i_data)), n_patients = c(uniqueN(f2[analysis_eligible == TRUE, patient_id]), uniqueN(scored$patient_id), uniqueN(scored$patient_id), uniqueN(i_data$patient_id))), file.path(tabdir, "FIG2FGHI_PANEL_COMPLETION.tsv"), sep = "\t")
fwrite(data.table(metric = c("Epithelial cells scored", "Unique patients", "Valid frozen UMAP coordinates", "Malignant epithelial cells", "Normal epithelial cells", "Other epithelial cells retained in 2G/H", "AIS malignant cells", "MIA malignant cells", "IAC malignant cells", "AUCell_aucMaxRank", "Pyruvate genes mapped", "upKpy genes mapped"), value = c(nrow(scored), uniqueN(scored$patient_id), sum(is.finite(scored$UMAP_1) & is.finite(scored$UMAP_2)), sum(scored$malignancy_label == "Malignant epithelial"), sum(scored$malignancy_label == "Normal epithelial"), sum(scored$malignancy_label == "Other"), sum(scored$malignancy_label == "Malignant epithelial" & scored$pathology_stage == "AIS"), sum(scored$malignancy_label == "Malignant epithelial" & scored$pathology_stage == "MIA"), sum(scored$malignancy_label == "Malignant epithelial" & scored$pathology_stage == "IAC"), auc_max_rank, length(py_features), length(upkpy_features))), file.path(tabdir, "FIG2GH_CELL_AND_SCORE_QA.tsv"), sep = "\t")

report_lines <- c(
  "# Figure 2F–2I: real-data findings", "",
  "## 2F — Boundary distribution", "",
  sprintf("The exact-key join linked %s of %s frozen distance-table spots to the FIG2D score table. There were %s FIG2D rows without a frozen distance key and %s matched rows without a finite upKpy score. The 2F curve included %s score/distance/QC-eligible spots from %s sections and %s patients; the fixed-window patient contrast included %s patients.", format(sum(f1$key %in% f2d$key), big.mark = ","), format(nrow(f1), big.mark = ","), format(sum(!f2d$key %in% f1$key), big.mark = ","), sum(!is.finite(f2$upkpy_aucell)), format(sum(f2$curve_range_included), big.mark = ","), uniqueN(f2[curve_range_included == TRUE, sample_id]), uniqueN(f2[curve_range_included == TRUE, patient_id]), nrow(patient_boundary)),
  sprintf("The median patient-level inner-minus-outside difference was %s (two-sided paired Wilcoxon p=%s; %s). Positive differences occurred in %s patients. The section-centered curve uses 100-µm bins, requires at least 10 spots for a section-bin to contribute, balances multiple sections within patient, and does not interpolate empty bins.", if (is.finite(boundary_test$median_inner_minus_outside)) formatC(boundary_test$median_inner_minus_outside, digits = 4, format = "f") else "not estimable", if (is.finite(boundary_test$p_value)) formatC(boundary_test$p_value, digits = 4, format = "g") else "not tested", boundary_test$test_status, boundary_test$n_positive_differences),
  "", "## 2G–2H — Epithelial AUCell maps", "",
  sprintf("Both scores were computed on the same %s frozen GSE189357 epithelial cells and exact same pre-existing UMAP coordinates, using the H5AD raw-count layer with %s features and aucMaxRank=%s. The frozen 314-gene set uniquely mapped %s genes; the frozen KEGG Pyruvate metabolism set contained %s symbols and uniquely mapped %s. These are RNA-ranking activities, not direct measurements of lysine pyruvylation.", format(nrow(scored), big.mark = ","), n_features, auc_max_rank, length(upkpy_features), length(unique(gene_map[set == "KEGG_Pyruvate_metabolism", gene_symbol])), length(py_features)),
  "The UMAP panels display all eligible epithelial cells without re-clustering or relabeling score-high cells. The score distribution summary is in FIG2GH_SCORE_DISTRIBUTION_SUMMARY.tsv.",
  "", "## 2I — Malignancy and pathology", "",
  sprintf("The malignancy comparison included %s malignant and %s normal epithelial cells across %s patients. Design: %s. Patient-level median scores were %s (malignant) and %s (normal); patient-level median difference was %s (p=%s).", format(sum(i_data$malignancy_label == "Malignant epithelial"), big.mark = ","), format(sum(i_data$malignancy_label == "Normal epithelial"), big.mark = ","), uniqueN(i_data$patient_id), comparison_design, formatC(mal_summary$median_malignant_patient_score, digits = 4, format = "f"), formatC(mal_summary$median_normal_patient_score, digits = 4, format = "f"), if (is.finite(mal_summary$median_patient_level_difference)) formatC(mal_summary$median_patient_level_difference, digits = 4, format = "f") else "not estimable", if (is.finite(mal_p)) formatC(mal_p, digits = 4, format = "g") else "not tested"),
  sprintf("The malignant pathology-stage groups were AIS: %s cells/%s patients; MIA: %s cells/%s patients; IAC: %s cells/%s patients. Stage design was %s. Overall Kruskal–Wallis p=%s; planned AIS-versus-IAC p=%s. No monotonic direction was prespecified.", sum(stage_data$pathology_stage == "AIS"), uniqueN(patient_stage[pathology_stage == "AIS", patient_id]), sum(stage_data$pathology_stage == "MIA"), uniqueN(patient_stage[pathology_stage == "MIA", patient_id]), sum(stage_data$pathology_stage == "IAC"), uniqueN(patient_stage[pathology_stage == "IAC", patient_id]), if (independent_stages) "independent patients by stage" else "repeated patients across stages", if (is.finite(stage_p)) formatC(stage_p, digits = 4, format = "g") else "descriptive only", if (is.finite(ais_iac_p)) formatC(ais_iac_p, digits = 4, format = "g") else "not tested"),
  "", "## Interpretation boundary", "",
  "These panels describe frozen transcript-derived scores and their spatial/cellular distributions. They do not establish direct Kpy protein modification, causal metabolic flux, or a clinical outcome association. No 2J, communications, Figure 3, re-clustering, threshold tuning, bootstrap, or patient-deletion sensitivity analysis was performed."
)
writeLines(report_lines, file.path(out, "FIG2FGHI_SCIENTIFIC_FINDINGS.md"), useBytes = TRUE)
qa_lines <- c(
  "# Figure 2F–2I QA report", "",
  "- Source objects were read-only; no raw source data or frozen H5AD was modified.",
  sprintf("- 2F key uniqueness: FIG1F duplicates=%s; FIG2D duplicates=%s; one-to-one matches=%s.", sum(duplicated(f1$key)), sum(duplicated(f2d$key)), sum(f1$key %in% f2d$key)),
  sprintf("- 2F unmatched audit: %s score-only rows; %s matched rows with missing upKpy score; see 06_audit/.", sum(!f2d$key %in% f1$key), sum(!is.finite(f2$upkpy_aucell))),
  sprintf("- 2F analysis eligibility is the conjunction of both official QC flags, both region/primary eligibility flags, usable frozen distance, finite distance, and finite matched score; eligible=%s.", sum(f2$analysis_eligible)),
  sprintf("- 2G/H genes: upKpy %s/314 uniquely mapped; KEGG Pyruvate metabolism %s/%s uniquely mapped; no gene-set edits.", length(upkpy_features), length(py_features), uniqueN(gene_map[set == "KEGG_Pyruvate_metabolism", gene_symbol])),
  sprintf("- 2G/H same frozen cells and UMAP: %s rows; unique cell IDs=%s; finite coordinate pairs=%s; unique patients=%s.", nrow(scored), uniqueN(scored$cell_id), sum(is.finite(scored$UMAP_1) & is.finite(scored$UMAP_2)), uniqueN(scored$patient_id)),
  sprintf("- 2G/H AUCell normalized scores finite and within [0,1]: pyruvate=%s; upKpy=%s; aucMaxRank=%s.", all(is.finite(scored$pyruvate_aucell) & scored$pyruvate_aucell >= 0 & scored$pyruvate_aucell <= 1), all(is.finite(scored$upkpy_aucell) & scored$upkpy_aucell >= 0 & scored$upkpy_aucell <= 1), auc_max_rank),
  "- 2I statistical unit is the patient; cell-level violin/box distributions are descriptive only.",
  sprintf("- 2I malignancy test design: %s; tested=%s.", comparison_design, is.finite(mal_p)),
  sprintf("- 2I stage test design: %s; tested=%s.", stage_test_status, is.finite(stage_p)),
  "- Four requested figures were exported as PNG (360 dpi), PDF and SVG using R/ggplot2. No Python plotting was used.",
  "- This package is restricted to 2F–2I; no 2J/Figure 3 analysis was run."
)
writeLines(qa_lines, file.path(out, "FIG2FGHI_QA_REPORT.md"), useBytes = TRUE)
cat("FIG2FGHI_ANALYSIS_COMPLETE=TRUE\n")
cat("ANALYSIS_RUNTIME_MIN=", round(as.numeric(difftime(Sys.time(), time0, units = "mins")), 2), "\n", sep = "")
sink()
