lib_root <- "external_data/KPY_ALL_FIGURES_NATURE_SUBMISSION_POLISH_R1_20261108T154401Z"
.libPaths(c(lib_root, .libPaths()))
options(stringsAsFactors = FALSE, encoding = "UTF-8")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(png)
  library(scales)
})

work_root <- "external_data/KPY_FIG1_NATURE_R4_20261111T133204Z"
source_root <- "external_data/KPY_FIG1_NATURE_R4_20261111T133204Z/01_INPUTS/FROZEN_FIG1_DATA"
cnv_root <- "external_data/KPY_FIG1B_COTTRAZM_CNV_20261021T135230Z"
raw_root <- "external_data/spatial"
out_dir <- file.path(work_root, "03_FIGURE")
audit_dir <- file.path(work_root, "02_RESULTS/QA")
source_copy_dir <- file.path(work_root, "02_RESULTS/QA/HE_IMAGE_VERIFICATION")
review_dir <- file.path(work_root, "05_REVIEW")
for (p in c(out_dir, audit_dir, source_copy_dir, review_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

required <- c("ggplot2", "patchwork", "png", "svglite", "digest", "jsonlite", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required task-library package(s) missing: ", paste(missing, collapse = ", "))

ink <- "#202A31"
muted <- "#596871"
rule <- "#D9E0E3"
region_cols <- c(Stroma = "#438E9B", Interface = "#D7A342", Tumor = "#BF5551")
regions <- c("Stroma", "Interface", "Tumor")
pt_to_mm <- function(pt) pt * 25.4 / 72.27
theme_pub <- theme_classic(base_size = 6.2, base_family = "Arial") +
  theme(
    text = element_text(colour = ink, family = "Arial"),
    axis.line = element_line(linewidth = 0.28, colour = ink),
    axis.ticks = element_line(linewidth = 0.25, colour = ink),
    axis.title = element_text(size = 5.8, colour = ink),
    axis.text = element_text(size = 5.5, colour = ink),
    legend.title = element_text(size = 5.2, face = "plain"),
    legend.text = element_text(size = 5.2),
    plot.title = element_text(size = 6.0, face = "bold", colour = ink),
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(1.2, 1.2, 1.2, 1.2, unit = "mm")
  )
theme_map <- theme_void(base_size = 6.2, base_family = "Arial") +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(1.1, 1.1, 1.1, 1.1, unit = "mm"),
    legend.title = element_text(size = 5.2, colour = ink),
    legend.text = element_text(size = 5.0, colour = ink),
    plot.title = element_text(size = 5.5, face = "plain", colour = ink, hjust = 0.5,
                              margin = margin(b = 1.0, unit = "mm"))
  )
panel_head <- function(letter, title) {
  ggplot() +
    annotate("text", x = 0, y = 0.5, label = letter, hjust = 0, vjust = 0.5,
             family = "Arial", fontface = "bold", size = pt_to_mm(7), colour = ink) +
    annotate("text", x = 0.048, y = 0.5, label = title, hjust = 0, vjust = 0.5,
             family = "Arial", fontface = "bold", size = pt_to_mm(6.8), colour = ink) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void(base_family = "Arial") +
    theme(plot.margin = margin(0, 0, 0.6, 0, unit = "mm"))
}
panel <- function(letter, title, body, head_h = 0.115) {
  (panel_head(letter, title) / body) + plot_layout(heights = c(head_h, 1))
}
read_tsv <- function(rel, gz = FALSE) {
  path <- file.path(source_root, "data", rel)
  if (gz) utils::read.delim(gzfile(path), sep = "\t", check.names = FALSE, quote = "\"",
                            comment.char = "")
  else utils::read.delim(path, sep = "\t", check.names = FALSE, quote = "\"",
                         comment.char = "")
}
sha_file <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
A <- read_tsv("FIG1A_SPOT_REGION_ROSTER.tsv.gz", TRUE)
B_pkg <- read_tsv("FIG1B_SPOT_CNV_ROSTER.tsv.gz", TRUE)
C <- read_tsv("FIG1C_KEGG_REGION_SUMMARY.tsv")
T <- read_tsv("FIG1C_SCELLFIE_TASK_REGION_SUMMARY.tsv")
D <- read_tsv("FIG1D_SPOT_PATHWAY_SCORES.tsv.gz", TRUE)
R <- read_tsv("FIG1E_ALL_SPOT_REGIONS.tsv.gz", TRUE)
E <- read_tsv("FIG1E_PATIENT_REGION_SUMMARY.tsv")
F_path <- file.path(source_root, "data", "FIG1F_PATIENT_DISTANCE_BIN_SUMMARY.tsv")
F <- utils::read.delim(F_path, sep = "\t", check.names = FALSE, quote = "\"",
                       comment.char = "")
F_contrast <- utils::read.delim(file.path(source_root, "data", "FIG1F_PATIENT_BOUNDARY_CONTRASTS.tsv"),
                                sep = "\t", check.names = FALSE, quote = "\"", comment.char = "")
B_native_path <- file.path(cnv_root, "04_tables", "FIG1B_SPOT_CNV_ROSTER.tsv.gz")
B_native <- utils::read.delim(gzfile(B_native_path),
                              sep = "\t", check.names = FALSE, quote = "\"", comment.char = "")
B_native_audit_path <- file.path(cnv_root, "FIG1B_CNV_REFERENCE_AUDIT.md")
B_native_audit <- readLines(B_native_audit_path, warn = FALSE, encoding = "UTF-8")
native_audit_verified <- all(vapply(c("COTTRAZM_STCNV_COMPLETED = YES", "SCORES_FROM_COTTRAZM_INFERNCV = YES"),
  function(flag) any(grepl(flag, B_native_audit, fixed = TRUE)), logical(1)))
if (!native_audit_verified || any(as.character(B_native$sample_id) != "GSM8427440") ||
    any(as.character(B_native$patient_id) != "13034")) {
  stop("Original frozen Panel B Cottrazm method/sample provenance could not be verified.")
}
B_native$source_method <- "Cottrazm::STCNV + inferCNV; original frozen result documented in reference audit"
B_extra_paths <- file.path(work_root, "02_RESULTS/CNV_ROSTERS",
  c("GSM8427430_spot_cnv_roster.tsv.gz", "GSM8427434_spot_cnv_roster.tsv.gz"))
if (any(!file.exists(B_extra_paths))) stop("Same-method Cottrazm roster(s) are missing: ", paste(B_extra_paths[!file.exists(B_extra_paths)], collapse = ", "))
B_extra <- lapply(B_extra_paths, function(p) utils::read.delim(gzfile(p), sep = "\t", check.names = FALSE, quote = "\"", comment.char = ""))
expected_extra_method <- "Cottrazm::STCNV / inferCNV HMM i6 rand_trees subclusters; original raw UMI; Figure 1A frozen spatial regions"
if (any(!vapply(B_extra, function(z) "source_method" %in% names(z) &&
             all(as.character(z$source_method) == expected_extra_method), logical(1)))) {
  stop("New Panel B roster source_method does not match the frozen Cottrazm execution method.")
}
B_runner_paths <- c(
  NA_character_,
  file.path(work_root, "04_CODE", "run_cottrazm_resume_attempt2.R"),
  file.path(work_root, "04_CODE", "run_cottrazm_resume_attempt3_GSM8427434_20261111T234657Z.R")
)
B_run_log_paths <- c(
  NA_character_,
  file.path(work_root, "06_LOGS", "GSM8427430_Cottrazm_resume_attempt2.log"),
  file.path(work_root, "06_LOGS", "GSM8427434_Cottrazm_resume_attempt3_20261111T234657Z.log")
)
if (any(!file.exists(B_runner_paths[-1])) || any(!file.exists(B_run_log_paths[-1]))) {
  stop("Per-sample Cottrazm runner or execution log is missing from Panel B provenance.")
}
runner_method_claims <- vapply(B_runner_paths[-1], function(p) {
  txt <- readLines(p, warn = FALSE, encoding = "UTF-8")
  all(vapply(c("Cottrazm", "STCNV", "infercnv"), function(term)
    any(grepl(term, txt, fixed = TRUE, ignore.case = TRUE)), logical(1)))
}, logical(1))
roster_method_matches <- vapply(B_extra, function(z) "source_method" %in% names(z) &&
  all(as.character(z$source_method) == expected_extra_method), logical(1))
extra_method_verified <- runner_method_claims & roster_method_matches & file.exists(B_run_log_paths[-1])
B_method_verified <- c(native_audit_verified, extra_method_verified)
B_source_provenance <- data.frame(
  sample_id = c("GSM8427440", "GSM8427430", "GSM8427434"),
  patient_id = c("13034", "21448", "611"),
  score_roster = c(B_native_path, B_extra_paths),
  score_roster_sha256 = vapply(c(B_native_path, B_extra_paths), sha_file, character(1)),
  source_method = c(unique(B_native$source_method), rep(expected_extra_method, 2)),
  method_evidence_file = c(B_native_audit_path, B_runner_paths[-1]),
  method_evidence_sha256 = c(sha_file(B_native_audit_path), vapply(B_runner_paths[-1], sha_file, character(1))),
  run_log_file = B_run_log_paths,
  run_log_sha256 = c(NA_character_, vapply(B_run_log_paths[-1], sha_file, character(1))),
  runner_method_claims_cottrazm_stcnv_infercnv = c(native_audit_verified, runner_method_claims),
  roster_method_field_matches = c(TRUE, roster_method_matches),
  method_verified = B_method_verified, stringsAsFactors = FALSE
)
if (any(!B_source_provenance$method_verified)) stop("A Panel B method provenance row could not be verified from its sample-specific evidence.")
utils::write.table(B_source_provenance, file.path(audit_dir, "FIG1B_METHOD_PROVENANCE.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
B_column_keep <- c("spot_barcode", "sample_id", "patient_id", "image_pixel_x", "image_pixel_y", "region", "cottrazm_CNV_score", "CNV_score_valid", "cottrazm_CNVLabel", "source_method")
B_all <- do.call(rbind, lapply(c(list(B_native), B_extra), function(z) {
  miss <- setdiff(B_column_keep, names(z)); if (length(miss)) stop("Panel B roster missing columns: ", paste(miss, collapse = ", "))
  z <- z[, B_column_keep, drop = FALSE]
  z$sample_id <- as.character(z$sample_id); z$patient_id <- as.character(z$patient_id)
  z$spot_barcode <- as.character(z$spot_barcode); z$region <- as.character(z$region)
  z$cottrazm_CNV_score <- as.numeric(z$cottrazm_CNV_score); z$CNV_score_valid <- as.logical(z$CNV_score_valid)
  z
}))
B_all <- B_all[B_all$sample_id %in% c("GSM8427440", "GSM8427430", "GSM8427434"), , drop = FALSE]
if (nrow(B_all) != 9558L || anyDuplicated(B_all[c("sample_id", "spot_barcode")])) stop("Panel B must contain 9,558 unique spots across three sections")

need_cols <- function(x, cols, label) {
  missing_cols <- setdiff(cols, names(x))
  if (length(missing_cols)) stop(label, " missing columns: ", paste(missing_cols, collapse = ", "))
}
need_cols(A, c("spot_barcode", "sample_id", "patient_id", "image_pixel_x", "image_pixel_y", "region"), "FIG1A")
need_cols(B_pkg, c("spot_barcode", "sample_id", "patient_id", "image_pixel_x", "image_pixel_y",
                   "region", "cottrazm_CNV_score", "CNV_score_valid", "cottrazm_CNVLabel"), "FIG1B package")
need_cols(B_native, c("spot_barcode", "sample_id", "image_pixel_x", "image_pixel_y",
                      "region", "cottrazm_CNV_score", "CNV_score_valid", "cottrazm_CNVLabel"), "FIG1B original")
need_cols(R, c("sample_id", "patient_id", "spot_barcode", "region_eligible", "SpaCET_region",
               "image_pixel_x", "image_pixel_y"), "FIG1E roster")
need_cols(D, c("sample_id", "spot_barcode", "image_pixel_x", "image_pixel_y",
               "score_pyruvate_metabolism", "score_glycolysis_gluconeogenesis",
               "score_citrate_cycle_tca"), "FIG1D")
need_cols(C, c("feature", "region", "median"), "FIG1C KEGG")
need_cols(T, c("feature", "region", "median"), "FIG1C tasks")
need_cols(E, c("pathway", "patient_id", "region", "patient_region_median"), "FIG1E")
need_cols(F, c("pathway", "patient_id", "bin_mid_um", "patient_median_centered_score",
               "median_patient_centered_score", "q1_patient_centered_score", "q3_patient_centered_score"), "FIG1F")
need_cols(F_contrast, c("patient_id", "pathway", "window_um", "patient_delta", "direction"), "FIG1F contrast")

if (nrow(A) != 3604L || anyDuplicated(A$spot_barcode)) stop("Frozen Figure 1A roster is not 3,604 unique spots.")
if (nrow(B_pkg) != 3604L || anyDuplicated(B_pkg$spot_barcode)) stop("Frozen Figure 1B table is not 3,604 unique spots.")
if (!setequal(A$spot_barcode, B_pkg$spot_barcode) || !setequal(A$spot_barcode, D$spot_barcode)) {
  stop("A/B/D barcode sets differ; refusing to render.")
}

# Panel B audit: original Cottrazm run table and frozen figure input must agree spot-by-spot.
bn <- B_native[match(A$spot_barcode, B_native$spot_barcode), , drop = FALSE]
bp <- B_pkg[match(A$spot_barcode, B_pkg$spot_barcode), , drop = FALSE]
if (anyNA(bn$spot_barcode) || anyNA(bp$spot_barcode)) stop("Panel B barcode join is incomplete.")
b_audit <- data.frame(
  check = c("n_unique_spots", "all_scores_finite", "all_valid_flag_true",
            "native_vs_package_score_identical", "native_vs_package_region_identical",
            "A_map_coordinate_x_identical", "A_map_coordinate_y_identical",
            "normal_label_score_zero"),
  result = c(as.character(nrow(B_pkg)),
    as.character(all(is.finite(as.numeric(bp$cottrazm_CNV_score)))),
    as.character(all(as.logical(bp$CNV_score_valid))),
    as.character(isTRUE(all.equal(as.numeric(bn$cottrazm_CNV_score),
                                  as.numeric(bp$cottrazm_CNV_score), tolerance = 0,
                                  check.attributes = FALSE))),
    as.character(identical(as.character(bn$region), as.character(bp$region))),
    as.character(isTRUE(all.equal(as.numeric(A$image_pixel_x), as.numeric(bp$image_pixel_x), tolerance = 0))),
    as.character(isTRUE(all.equal(as.numeric(A$image_pixel_y), as.numeric(bp$image_pixel_y), tolerance = 0))),
    as.character(all(as.numeric(bp$cottrazm_CNV_score[as.character(bp$cottrazm_CNVLabel) == "Normal"]) == 0))
  ),
  stringsAsFactors = FALSE
)
utils::write.table(b_audit, file.path(audit_dir, "FIG1B_SPOT_LEVEL_VALIDATION.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
if (any(b_audit$result[2:8] == "FALSE")) stop("Panel B source consistency audit failed.")

# Restore each original GEO Space Ranger hires H&E and verify coordinates against raw positions/scalefactors.
sample_specs <- data.frame(
  sample_id = c("GSM8427440", "GSM8427430", "GSM8427434"),
  patient_id = c("13034", "21448", "611"),
  geo_title = c("LM_SD_1216_12", "LM_SD_11", "LM_SD_5"),
  block_id = c("13034", "21448_1", "611"),
  tissue_sample_id = c("11", "2A", "5"),
  slide_id = c("SNV10N16-323-D", "SNV10N16-323-C", "SNV10N16-321-A"),
  stringsAsFactors = FALSE
)
he_data <- vector("list", nrow(sample_specs))
he_manifest <- vector("list", nrow(sample_specs))
coord_manifest <- vector("list", nrow(sample_specs))
write_gzip_payload <- function(src, dest) {
  con_in <- gzfile(src, open = "rb")
  con_out <- file(dest, open = "wb")
  on.exit({ try(close(con_in), silent = TRUE); try(close(con_out), silent = TRUE) }, add = TRUE)
  repeat {
    z <- readBin(con_in, what = "raw", n = 1024L * 1024L)
    if (!length(z)) break
    writeBin(z, con_out)
  }
  close(con_in)
  close(con_out)
  invisible(dest)
}
for (i in seq_len(nrow(sample_specs))) {
  sid <- sample_specs$sample_id[i]
  d <- R[as.character(R$sample_id) == sid & as.logical(R$region_eligible), , drop = FALSE]
  d$region <- as.character(d$SpaCET_region)
  d <- d[d$region %in% regions, , drop = FALSE]
  if (anyDuplicated(d$spot_barcode) || nrow(d) == 0L) stop("Invalid eligible region map for ", sid)
  if (length(unique(as.character(d$patient_id))) != 1L ||
      as.character(unique(d$patient_id)) != sample_specs$patient_id[i]) stop("Patient/sample mapping mismatch for ", sid)
  img_gz <- list.files(file.path(raw_root, sid), pattern = "tissue_hires_image\\.png\\.gz$", full.names = TRUE)
  pos_gz <- list.files(file.path(raw_root, sid), pattern = "tissue_positions_list\\.csv\\.gz$", full.names = TRUE)
  sf_gz <- list.files(file.path(raw_root, sid), pattern = "scalefactors_json\\.json\\.gz$", full.names = TRUE)
  if (length(img_gz) != 1L || length(pos_gz) != 1L || length(sf_gz) != 1L) stop("Raw GEO image/positions/scalefactor not uniquely found: ", sid)
  image_copy <- file.path(source_copy_dir, paste0(sid, "_original_tissue_hires_image.png"))
  write_gzip_payload(img_gz, image_copy)
  img <- png::readPNG(image_copy)
  h <- dim(img)[1]; w <- dim(img)[2]
  sf <- jsonlite::fromJSON(gzfile(sf_gz))
  pos <- utils::read.csv(gzfile(pos_gz), header = FALSE, stringsAsFactors = FALSE)
  if (ncol(pos) != 6L) stop("Unexpected Space Ranger positions schema for ", sid)
  names(pos) <- c("barcode", "in_tissue", "array_row", "array_col", "pxl_row_fullres", "pxl_col_fullres")
  match_i <- match(d$spot_barcode, pos$barcode)
  if (anyNA(match_i)) stop("Raw positions barcode match incomplete for ", sid)
  dx <- max(abs(as.numeric(d$image_pixel_x) - as.numeric(pos$pxl_col_fullres[match_i]) * sf$tissue_hires_scalef))
  dy <- max(abs(as.numeric(d$image_pixel_y) - as.numeric(pos$pxl_row_fullres[match_i]) * sf$tissue_hires_scalef))
  if (any(as.numeric(pos$in_tissue[match_i]) != 1) || dx > 1e-6 || dy > 1e-6) {
    stop("Raw Space Ranger coordinate validation failed for ", sid, " (dx=", dx, ", dy=", dy, ").")
  }
  if (sum(as.numeric(pos$in_tissue) == 1) != nrow(d)) stop("In-tissue spot count mismatch for ", sid)
  if (min(d$image_pixel_x) <= 0 || max(d$image_pixel_x) >= w ||
      min(d$image_pixel_y) <= 0 || max(d$image_pixel_y) >= h) stop("Frozen coordinates outside original H&E dimensions for ", sid)
  xlim <- range(as.numeric(d$image_pixel_x)) + c(-0.055, 0.055) * diff(range(as.numeric(d$image_pixel_x)))
  ylim <- range(as.numeric(d$image_pixel_y)) + c(-0.055, 0.055) * diff(range(as.numeric(d$image_pixel_y)))
  xlim[1] <- max(0, floor(xlim[1])); xlim[2] <- min(w, ceiling(xlim[2]))
  ylim[1] <- max(0, floor(ylim[1])); ylim[2] <- min(h, ceiling(ylim[2]))
  xidx <- seq.int(max(1L, floor(xlim[1]) + 1L), min(w, ceiling(xlim[2])))
  yidx <- seq.int(max(1L, floor(ylim[1]) + 1L), min(h, ceiling(ylim[2])))
  crop <- img[yidx, xidx, seq_len(min(3L, dim(img)[3])), drop = FALSE]
  if (dim(crop)[3] == 1L) crop <- array(rep(crop, 3L), dim = c(dim(crop)[1:2], 3L))
  he_data[[i]] <- list(data = d, image = crop, crop_x = xlim, crop_y = ylim, width = w, height = h)
  he_manifest[[i]] <- data.frame(
    sample_id = sid, geo_title = sample_specs$geo_title[i], patient_id = sample_specs$patient_id[i],
    block_id = sample_specs$block_id[i], tissue_sample_id = sample_specs$tissue_sample_id[i],
    slide_id = sample_specs$slide_id[i], sample_type = "FFPE LUAD", passed_qc = TRUE,
    source_archive = paste0("GEO ", sid, " / ", basename(img_gz)),
    GEO_sample_url = paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", sid),
    raw_gzip_path = paste0("external_data/spatial", sid, "/", basename(img_gz)),
    raw_gzip_sha256 = sha_file(img_gz),
    decompressed_png = paste0("01_SOURCE_COPIES/ORIGINAL_GEO_HE/", basename(image_copy)),
    decompressed_png_sha256 = sha_file(image_copy), width_px = w, height_px = h,
    n_region_spots = nrow(d), stringsAsFactors = FALSE
  )
    coord_manifest[[i]] <- data.frame(
    sample_id = sid, patient_id = sample_specs$patient_id[i], raw_position_rows = nrow(pos),
    raw_in_tissue_spots = sum(as.numeric(pos$in_tissue) == 1), mapped_region_spots = nrow(d),
    exact_barcode_matches = sum(!is.na(match_i)), hires_scalef = sf$tissue_hires_scalef,
    max_abs_x_error_px = dx, max_abs_y_error_px = dy,
    within_image_bounds = min(as.numeric(d$image_pixel_x)) > 0 && max(as.numeric(d$image_pixel_x)) < w &&
      min(as.numeric(d$image_pixel_y)) > 0 && max(as.numeric(d$image_pixel_y)) < h,
    stringsAsFactors = FALSE
  )
}
he_manifest <- do.call(rbind, he_manifest)
coord_manifest <- do.call(rbind, coord_manifest)
utils::write.table(he_manifest, file.path(audit_dir, "FIG1A_ORIGINAL_GEO_HE_MANIFEST.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
utils::write.table(coord_manifest, file.path(audit_dir, "FIG1A_RAW_COORDINATE_VALIDATION.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
sample_count_audit <- data.frame(
  sample_id = he_manifest$sample_id,
  patient_id = he_manifest$patient_id,
  geo_title = he_manifest$geo_title,
  raw_spaceranger_in_tissue = coord_manifest$raw_in_tissue_spots,
  frozen_region_roster = he_manifest$n_region_spots,
  counts_identical = coord_manifest$raw_in_tissue_spots == he_manifest$n_region_spots,
  stringsAsFactors = FALSE
)
if (any(!sample_count_audit$counts_identical)) stop("Raw GEO and frozen region roster spot counts differ.")
utils::write.table(sample_count_audit, file.path(audit_dir, "FIG1A_SAMPLE_COUNT_RECONCILIATION.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
geo_source_audit <- data.frame(
  sample_id = he_manifest$sample_id,
  GEO_title = he_manifest$geo_title,
  patient_id = he_manifest$patient_id,
  block_id = he_manifest$block_id,
  tissue_sample_id = he_manifest$tissue_sample_id,
  slide_id = he_manifest$slide_id,
  sample_type = he_manifest$sample_type,
  passed_qc = he_manifest$passed_qc,
  GEO_status = "Public",
  GEO_series = "GSE273378; GSE273528",
  GEO_record_url = he_manifest$GEO_sample_url,
  supplementary_image = basename(he_manifest$raw_gzip_path),
  image_sha256 = he_manifest$raw_gzip_sha256,
  checked_date = "2026-11-10",
  stringsAsFactors = FALSE
)
utils::write.table(geo_source_audit, file.path(audit_dir, "FIG1A_GEO_SOURCE_METADATA_AUDIT.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)

make_he_plot <- function(obj, pid) {
  im <- obj$image
  # Space Ranger hires image rows and pixel_row coordinates are top-origin.
  # Keep raster rows in source order; scale_y_reverse maps smaller y to the top.
  raster <- as.raster(im)
  ggplot() +
    annotation_raster(raster, xmin = obj$crop_x[1], xmax = obj$crop_x[2],
                      ymin = obj$crop_y[1], ymax = obj$crop_y[2], interpolate = TRUE) +
    scale_x_continuous(limits = obj$crop_x, expand = c(0, 0)) +
    scale_y_reverse(limits = obj$crop_y, expand = c(0, 0)) +
    coord_fixed(clip = "on") + labs(title = paste0("H&E | P", pid)) + theme_map
}
make_region_plot <- function(obj, pid) {
  d <- obj$data
  d$region <- factor(d$region, levels = regions)
  ggplot(d, aes(x = as.numeric(image_pixel_x), y = as.numeric(image_pixel_y), fill = region)) +
    geom_point(shape = 21, size = 0.58, stroke = 0.035, colour = "#FFFFFF", alpha = 0.98) +
    scale_fill_manual(values = region_cols, limits = regions, drop = FALSE) +
    scale_x_continuous(limits = obj$crop_x, expand = c(0, 0)) +
    scale_y_reverse(limits = obj$crop_y, expand = c(0, 0)) +
    coord_fixed(clip = "on") + labs(title = paste0("Frozen regions | P", pid)) +
    theme_map + theme(legend.position = "none")
}
he_plots <- lapply(seq_len(nrow(sample_specs)), function(i) make_he_plot(he_data[[i]], sample_specs$patient_id[i]))
region_plots <- lapply(seq_len(nrow(sample_specs)), function(i) make_region_plot(he_data[[i]], sample_specs$patient_id[i]))
make_orientation_overlay <- function(obj, pid, flip_raster, transform_label) {
  im <- obj$image
  if (flip_raster) im <- im[dim(im)[1]:1, , , drop = FALSE]
  raster <- as.raster(im)
  d <- obj$data
  d$region <- factor(d$region, levels = regions)
  ggplot() +
    annotation_raster(raster, xmin = obj$crop_x[1], xmax = obj$crop_x[2],
                      ymin = obj$crop_y[1], ymax = obj$crop_y[2], interpolate = TRUE) +
    geom_point(data = d, aes(x = as.numeric(image_pixel_x), y = as.numeric(image_pixel_y),
                             fill = region),
               shape = 21, size = 0.88, stroke = 0.12, colour = "#FFFFFF", alpha = 0.62) +
    scale_fill_manual(values = region_cols, limits = regions, drop = FALSE) +
    scale_x_continuous(limits = obj$crop_x, expand = c(0, 0)) +
    scale_y_reverse(limits = obj$crop_y, expand = c(0, 0)) +
    coord_fixed(clip = "on") +
    labs(title = paste0("P", pid, " | ", transform_label)) +
    theme_map + theme(legend.position = "none", plot.title = element_text(size = 5.6, hjust = 0.5))
}
orientation_current <- lapply(seq_len(nrow(sample_specs)), function(i)
  make_orientation_overlay(he_data[[i]], sample_specs$patient_id[i], FALSE,
                           "raw top-origin coordinate orientation"))
orientation_alternative <- lapply(seq_len(nrow(sample_specs)), function(i)
  make_orientation_overlay(he_data[[i]], sample_specs$patient_id[i], TRUE,
                           "vertically mirrored alternative"))
orientation_qa <- (wrap_plots(orientation_current, ncol = 3) /
                   wrap_plots(orientation_alternative, ncol = 3)) +
  plot_layout(heights = c(1, 1))
orientation_qa_path <- file.path(review_dir, "FIG1A_HE_SPOT_REGISTRATION_QA.png")
grDevices::png(orientation_qa_path, width = 183 / 25.4, height = 120 / 25.4,
               units = "in", res = 240, type = "cairo", bg = "white")
print(orientation_qa); grDevices::dev.off()
if (!file.exists(orientation_qa_path) || file.info(orientation_qa_path)$size <= 0) {
  stop("Could not save the H&E and spot registration QA diagnostic.")
}
sample_patch_metrics <- function(im, x, y, mirrored = FALSE, radius = 5L) {
  h <- dim(im)[1]; w <- dim(im)[2]
  cx <- pmin(w, pmax(1L, round(x) + 1L))
  cy <- pmin(h, pmax(1L, if (mirrored) h - round(y) else round(y) + 1L))
  lum <- sat <- numeric(length(cx))
  for (j in seq_along(cx)) {
    xx <- seq.int(max(1L, cx[j] - radius), min(w, cx[j] + radius))
    yy <- seq.int(max(1L, cy[j] - radius), min(h, cy[j] + radius))
    px <- im[yy, xx, seq_len(min(3L, dim(im)[3])), drop = FALSE]
    lum[j] <- mean(px)
    sat[j] <- mean(apply(px, c(1, 2), max) - apply(px, c(1, 2), min))
  }
  data.frame(luminance = lum, saturation = sat)
}
orientation_metrics <- list()
for (i in seq_len(nrow(sample_specs))) {
  obj <- he_data[[i]]
  d <- obj$data
  full_im <- png::readPNG(file.path(source_copy_dir,
    paste0(sample_specs$sample_id[i], "_original_tissue_hires_image.png")))
  direct <- sample_patch_metrics(full_im, as.numeric(d$image_pixel_x), as.numeric(d$image_pixel_y), FALSE)
  mirror <- sample_patch_metrics(full_im, as.numeric(d$image_pixel_x), as.numeric(d$image_pixel_y), TRUE)
  orientation_metrics[[length(orientation_metrics) + 1L]] <- data.frame(
    sample_id = sample_specs$sample_id[i], patient_id = sample_specs$patient_id[i],
    orientation = c("raw_y_direct", "y_mirrored"), n_spots = nrow(d),
    median_center_patch_luminance = c(median(direct$luminance), median(mirror$luminance)),
    fraction_luminance_lt_0.96 = c(mean(direct$luminance < 0.96), mean(mirror$luminance < 0.96)),
    median_center_patch_saturation = c(median(direct$saturation), median(mirror$saturation)),
    fraction_saturation_gt_0.02 = c(mean(direct$saturation > 0.02), mean(mirror$saturation > 0.02)),
    stringsAsFactors = FALSE)
}
orientation_metrics <- do.call(rbind, orientation_metrics)
utils::write.table(orientation_metrics,
  file.path(review_dir, "FIG1A_PIXEL_LEVEL_ORIENTATION_DIAGNOSTIC.tsv"),
  sep = "\t", quote = TRUE, row.names = FALSE)
orientation_wide <- do.call(rbind, lapply(sample_specs$sample_id, function(sid) {
  z <- orientation_metrics[orientation_metrics$sample_id == sid, , drop = FALSE]
  data.frame(sample_id = sid,
    direct_median_luminance = z$median_center_patch_luminance[z$orientation == "raw_y_direct"],
    mirror_median_luminance = z$median_center_patch_luminance[z$orientation == "y_mirrored"],
    direct_tissue_like_fraction = z$fraction_luminance_lt_0.96[z$orientation == "raw_y_direct"],
    mirror_tissue_like_fraction = z$fraction_luminance_lt_0.96[z$orientation == "y_mirrored"],
    stringsAsFactors = FALSE)
}))
writeLines(c(
  "# Figure 1A H&E to region-map orientation check", "",
  "Space Ranger hires images and pixel-row coordinates use a top-origin convention. The displayed H&E raster is kept in source row order and paired with scale_y_reverse, so the low-y edge remains at the top, matching the frozen spot map. Reversing raster rows caused the mismatch seen in the prior draft and has been removed. Each H&E and map pair uses the same sample-specific crop limits and aspect-locked coordinate system.", "",
  "The registration preview overlays frozen spot centers on the original H&E in both raw top-origin and vertically mirrored orientations. The 11x11-pixel luminance comparison is retained as a descriptive image metric only; it is not used as a registration pass/fail test or a histology classifier.", "",
  paste(orientation_wide$sample_id, sprintf("direct=%.4f; mirrored=%.4f; tissue-like fraction direct=%.4f vs mirrored=%.4f",
    orientation_wide$direct_median_luminance, orientation_wide$mirror_median_luminance,
    orientation_wide$direct_tissue_like_fraction, orientation_wide$mirror_tissue_like_fraction), sep = ": "),
  "", "See FIG1A_PIXEL_LEVEL_ORIENTATION_DIAGNOSTIC.tsv and FIG1A_HE_SPOT_REGISTRATION_QA.png."
), file.path(review_dir, "FIG1A_ORIENTATION_QA.md"), useBytes = TRUE)
region_row_header <- ggplot() +
  annotate("text", x = 0, y = 0.5, label = "Frozen spatial-region map",
           hjust = 0, vjust = 0.5, family = "Arial", fontface = "bold",
           size = pt_to_mm(5.3), colour = ink) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  theme_void(base_family = "Arial") + theme(plot.margin = margin(0, 0, 0.3, 0, unit = "mm"))
region_legend_data <- data.frame(
  region = factor(regions, levels = regions), x = c(0.22, 0.50, 0.78), y = 0.5,
  lab_x = c(0.25, 0.53, 0.81)
)
pA_legend <- ggplot(region_legend_data, aes(x = x, y = y, fill = region)) +
  geom_point(shape = 21, size = 1.8, stroke = 0.12, colour = "#FFFFFF") +
  geom_text(aes(x = lab_x, y = y, label = region), inherit.aes = FALSE, hjust = 0,
            family = "Arial", size = pt_to_mm(5.5), colour = ink) +
  scale_fill_manual(values = region_cols, limits = regions, drop = FALSE) +
  guides(fill = "none") +
  coord_cartesian(xlim = c(0.18, 0.94), ylim = c(0, 1), clip = "off") +
  theme_void(base_family = "Arial") + theme(plot.margin = margin(0, 0, 0, 0))
# Each section is a strict H&E/region-map pair with identical frozen x/y crop limits and physical panel size.
paired_A <- lapply(seq_len(nrow(sample_specs)), function(i) {
  (he_plots[[i]] / region_plots[[i]]) + plot_layout(heights = c(1, 1))
})
plot_axis_limits <- function(p, axis) {
  s <- p$scales$get_scales(axis)
  if (is.null(s) || length(s$limits) != 2L) stop("Panel A plot is missing explicit shared axis limits.")
  as.numeric(s$limits)
}
pA_pair_audit <- do.call(rbind, lapply(seq_len(nrow(sample_specs)), function(i) {
  o <- he_data[[i]]
  he_p <- he_plots[[i]]
  map_p <- region_plots[[i]]
  he_x <- plot_axis_limits(he_p, "x"); map_x <- plot_axis_limits(map_p, "x")
  he_y <- plot_axis_limits(he_p, "y"); map_y <- plot_axis_limits(map_p, "y")
  same_x <- isTRUE(all.equal(he_x, map_x, tolerance = 1e-12))
  same_y <- isTRUE(all.equal(he_y, map_y, tolerance = 1e-12))
  he_d <- o$data
  map_d <- map_p$data
  he_ord <- order(as.character(he_d$spot_barcode))
  map_ord <- order(as.character(map_d$spot_barcode))
  same_barcode_set <- identical(as.character(he_d$spot_barcode[he_ord]),
                                as.character(map_d$spot_barcode[map_ord]))
  same_coordinates <- same_barcode_set &&
    isTRUE(all.equal(as.numeric(he_d$image_pixel_x[he_ord]), as.numeric(map_d$image_pixel_x[map_ord]), tolerance = 0)) &&
    isTRUE(all.equal(as.numeric(he_d$image_pixel_y[he_ord]), as.numeric(map_d$image_pixel_y[map_ord]), tolerance = 0))
  he_sample <- unique(as.character(he_d$sample_id))
  map_sample <- unique(as.character(map_d$sample_id))
  same_sample <- length(he_sample) == 1L && length(map_sample) == 1L &&
    identical(he_sample, map_sample) && identical(he_sample, sample_specs$sample_id[i])
  raw_path <- file.path(source_copy_dir, paste0(sample_specs$sample_id[i], "_original_tissue_hires_image.png"))
  raw_full <- png::readPNG(raw_path)
  xi <- seq.int(max(1L, floor(o$crop_x[1]) + 1L), min(dim(raw_full)[2], ceiling(o$crop_x[2])))
  yi <- seq.int(max(1L, floor(o$crop_y[1]) + 1L), min(dim(raw_full)[1], ceiling(o$crop_y[2])))
  raw_roi <- raw_full[yi, xi, seq_len(min(3L, dim(raw_full)[3])), drop = FALSE]
  raw_crop_pixel_preserved <- identical(dim(o$image), dim(raw_roi)) &&
    isTRUE(all.equal(as.numeric(o$image), as.numeric(raw_roi), tolerance = 0))
  he_fixed <- length(he_p$coordinates$ratio) == 1L && is.finite(he_p$coordinates$ratio) && he_p$coordinates$ratio > 0
  map_fixed <- length(map_p$coordinates$ratio) == 1L && is.finite(map_p$coordinates$ratio) && map_p$coordinates$ratio > 0
  same_fixed_ratio <- he_fixed && map_fixed &&
    isTRUE(all.equal(he_p$coordinates$ratio, map_p$coordinates$ratio, tolerance = 0))
  he_xlim <- range(he_x); map_xlim <- range(map_x)
  he_ylim <- range(he_y); map_ylim <- range(map_y)
  data.frame(sample_id = sample_specs$sample_id[i], patient_id = sample_specs$patient_id[i],
    he_crop_x_min = he_xlim[1], he_crop_x_max = he_xlim[2],
    map_crop_x_min = map_xlim[1], map_crop_x_max = map_xlim[2],
    he_crop_y_min = he_ylim[1], he_crop_y_max = he_ylim[2],
    map_crop_y_min = map_ylim[1], map_crop_y_max = map_ylim[2],
    crop_width_px = diff(he_xlim), crop_height_px = diff(he_ylim),
    aspect_ratio_y_over_x = diff(he_ylim) / diff(he_xlim),
    n_he_spots = nrow(he_d), n_map_spots = nrow(map_d),
    same_sample_and_viewport = same_sample && same_x && same_y,
    same_aspect_locked_coordinate_system = same_fixed_ratio,
    he_coordinate_class = paste(class(he_p$coordinates), collapse = ";"),
    map_coordinate_class = paste(class(map_p$coordinates), collapse = ";"),
    he_is_coordfixed = he_fixed, map_is_coordfixed = map_fixed,
    he_coord_ratio = as.numeric(he_p$coordinates$ratio),
    map_coord_ratio = as.numeric(map_p$coordinates$ratio),
    he_map_shared_coordinate_bounds = same_x && same_y,
    same_spot_barcode_set = same_barcode_set, same_spot_coordinates = same_coordinates,
    raw_source_crop_pixel_preserved = raw_crop_pixel_preserved,
    renderer_y_transform = "scale_y_reverse applied to both; original raster rows kept in source order",
    image_origin = "top-left; raw Space Ranger pixel row order",
    stringsAsFactors = FALSE)
}))
utils::write.table(pA_pair_audit, file.path(audit_dir, "FIG1A_PAIRED_VIEWPORT_AUDIT.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
print(pA_pair_audit[, c("sample_id", "same_sample_and_viewport", "same_aspect_locked_coordinate_system", "he_coordinate_class", "map_coordinate_class", "he_is_coordfixed", "map_is_coordfixed", "he_coord_ratio", "map_coord_ratio", "he_map_shared_coordinate_bounds", "same_spot_barcode_set", "same_spot_coordinates", "raw_source_crop_pixel_preserved")])
if (any(!pA_pair_audit$same_sample_and_viewport |
        !pA_pair_audit$same_aspect_locked_coordinate_system |
        !pA_pair_audit$he_map_shared_coordinate_bounds |
        !pA_pair_audit$same_spot_barcode_set |
        !pA_pair_audit$same_spot_coordinates |
        !pA_pair_audit$raw_source_crop_pixel_preserved)) {
  stop("Panel A paired H&E/map source, coordinate, viewport, or raster-pixel audit failed.")
}
utils::write.table(pA_pair_audit, file.path(audit_dir, "FIG1A_PAIRED_VIEWPORT_AUDIT.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
pA_body <- wrap_plots(paired_A, ncol = 3) / pA_legend +
  plot_layout(heights = c(1, 0.075))
pA <- panel("A", "Spatial compartment annotation", pA_body, head_h = 0.085)

# Panel B: three same-method Cottrazm maps with a shared score scale; patient is the inferential unit.
B_plot <- B_all[B_all$sample_id %in% sample_specs$sample_id, , drop = FALSE]
B_expected_n <- c(GSM8427440 = 3604L, GSM8427430 = 2724L, GSM8427434 = 3230L)
B_expected_pid <- c(GSM8427440 = "13034", GSM8427430 = "21448", GSM8427434 = "611")
B_counts <- table(factor(B_plot$sample_id, levels = names(B_expected_n)))
if (!all(as.integer(B_counts) == as.integer(B_expected_n)) ||
    any(B_plot$patient_id != unname(B_expected_pid[B_plot$sample_id])) ||
    any(!is.finite(B_plot$cottrazm_CNV_score)) || any(!B_plot$CNV_score_valid)) {
  stop("Panel B sample/patient/score roster validation failed.")
}
B_plot$region <- factor(B_plot$region, levels = regions)
B_plot$region_x <- as.numeric(B_plot$region)
if (anyNA(B_plot$source_method) || any(!nzchar(as.character(B_plot$source_method)))) stop("Panel B source_method provenance is missing.")
if (anyDuplicated(B_plot[c("sample_id", "spot_barcode")])) stop("Panel B has duplicate sample/spot keys.")
b_alignment <- do.call(rbind, lapply(names(B_expected_n), function(sid) {
  b <- B_plot[as.character(B_plot$sample_id) == sid, , drop = FALSE]
  r <- R[as.character(R$sample_id) == sid & as.logical(R$region_eligible) &
         as.character(R$SpaCET_region) %in% regions, , drop = FALSE]
  ri <- match(as.character(b$spot_barcode), as.character(r$spot_barcode))
  matched <- !anyNA(ri) && nrow(b) == nrow(r)
  if (!matched) stop("Panel B spots do not match frozen eligible region roster for ", sid)
  dx <- as.numeric(b$image_pixel_x) - as.numeric(r$image_pixel_x[ri])
  dy <- as.numeric(b$image_pixel_y) - as.numeric(r$image_pixel_y[ri])
  region_ok <- identical(as.character(b$region), as.character(r$SpaCET_region[ri]))
  patient_ok <- all(as.character(b$patient_id) == as.character(r$patient_id[ri]))
  data.frame(sample_id = sid, patient_id = unique(as.character(b$patient_id)),
    cnv_spots = nrow(b), frozen_region_spots = nrow(r),
    barcode_match = matched, patient_match = patient_ok, region_match = region_ok,
    max_abs_x_error_px = max(abs(dx)), max_abs_y_error_px = max(abs(dy)),
    coordinate_match = max(abs(dx)) <= 1e-8 && max(abs(dy)) <= 1e-8,
    stringsAsFactors = FALSE)
}))
utils::write.table(b_alignment, file.path(audit_dir, "FIG1B_FROZEN_ROSTER_ALIGNMENT.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
if (any(!b_alignment$barcode_match) || any(!b_alignment$patient_match) ||
    any(!b_alignment$region_match) || any(!b_alignment$coordinate_match)) {
  stop("Panel B frozen region/coordinate alignment failed.")
}
b_roster_path <- file.path(audit_dir, "FIG1B_THREE_SECTION_CNV_ROSTER.tsv.gz")
b_roster_con <- gzfile(b_roster_path, "wt")
write.table(B_plot, b_roster_con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
close(b_roster_con)
B_common_max <- max(B_plot$cottrazm_CNV_score, na.rm = TRUE)
utils::write.table(data.frame(n_sections = length(unique(B_plot$sample_id)), n_spots = nrow(B_plot),
  score_min = min(B_plot$cottrazm_CNV_score), common_scale_min = 0,
  score_max = B_common_max, common_scale_max = B_common_max,
  palette = "viridis magma; shared across all three sections", stringsAsFactors = FALSE),
  file.path(audit_dir, "FIG1B_COMMON_SCORE_SCALE.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
if (!is.finite(B_common_max) || B_common_max <= 0) stop("Panel B common CNV color scale is invalid.")
B_map_plots <- lapply(seq_len(nrow(sample_specs)), function(i) {
  sid <- sample_specs$sample_id[i]; pid <- sample_specs$patient_id[i]
  z <- B_plot[as.character(B_plot$sample_id) == sid, , drop = FALSE]
  z$x <- as.numeric(z$image_pixel_x); z$y <- as.numeric(z$image_pixel_y)
  ext <- he_data[[i]]
  ggplot(z, aes(x = x, y = y, colour = cottrazm_CNV_score)) +
    geom_point(size = 0.54, stroke = 0, alpha = 0.96) +
    scale_colour_gradientn(colours = scales::viridis_pal(option = "magma")(256),
      limits = c(0, B_common_max), oob = scales::squish, name = "Cottrazm CNV score",
      guide = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0.5,
        barwidth = grid::unit(27, "mm"), barheight = grid::unit(1.0, "mm"),
        label.theme = element_text(size = 5.0))) +
    scale_x_continuous(limits = ext$crop_x, expand = c(0, 0)) +
    scale_y_reverse(limits = ext$crop_y, expand = c(0, 0)) +
    coord_fixed(clip = "on") + theme_map +
    theme(plot.title = element_text(size = 5.1, face = "plain", hjust = 0.5),
      legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0), plot.margin = margin(0.3, 0.6, 0.3, 0.6, unit = "mm")) +
    labs(title = paste0("P", pid), x = NULL, y = NULL)
})
pB_maps <- wrap_plots(B_map_plots, ncol = 1, guides = "collect") &
  theme(legend.position = "bottom")
patient_region <- do.call(rbind, lapply(split(B_plot, interaction(B_plot$patient_id, B_plot$region, drop = TRUE)), function(z) {
  data.frame(patient_id = as.character(z$patient_id[1]), sample_id = as.character(z$sample_id[1]),
    region = as.character(z$region[1]), patient_region_median = stats::median(z$cottrazm_CNV_score),
    n_spots = nrow(z), stringsAsFactors = FALSE)
}))
patient_region$region <- factor(patient_region$region, levels = regions)
utils::write.table(patient_region, file.path(audit_dir, "FIG1B_CNVSCORE_BY_PATIENT_REGION.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
exact_signflip_p <- function(d) {
  d <- as.numeric(d); d <- d[is.finite(d)]
  if (!length(d)) return(NA_real_)
  sign_grid <- expand.grid(rep(list(c(-1, 1)), length(d)))
  null_stat <- abs(as.matrix(sign_grid) %*% d / length(d))
  observed <- abs(mean(d))
  mean(as.numeric(null_stat >= observed - 1e-12))
}
contrasts <- list(c("Stroma", "Tumor"), c("Interface", "Tumor"))
pair_tests <- do.call(rbind, lapply(contrasts, function(pair) {
  a <- patient_region[patient_region$region == pair[1], c("patient_id", "patient_region_median")]
  b <- patient_region[patient_region$region == pair[2], c("patient_id", "patient_region_median")]
  m <- merge(a, b, by = "patient_id", suffixes = c("_ref", "_tum"), all = FALSE)
  delta <- m$patient_region_median_tum - m$patient_region_median_ref
  if (length(delta) != 3L) stop("Panel B paired tests require all three patients with both regions.")
  data.frame(comparison = paste(pair[2], "vs", pair[1]), reference_region = pair[1], target_region = pair[2],
    n_paired_patients = length(delta), mean_paired_delta = mean(delta),
    exact_two_sided_sign_flip_p = exact_signflip_p(delta),
    patient_directions_target_gt_reference = sum(delta > 0),
    patient_directions_target_lt_reference = sum(delta < 0),
    test_unit = "patient-level regional medians; exact paired sign-flip permutation",
    stringsAsFactors = FALSE)
}))
pair_tests$BH_q <- stats::p.adjust(pair_tests$exact_two_sided_sign_flip_p, method = "BH")
pair_tests$label <- ifelse(is.na(pair_tests$BH_q), "NA", ifelse(pair_tests$BH_q <= .001, "***", ifelse(pair_tests$BH_q <= .01, "**", ifelse(pair_tests$BH_q <= .05, "*", "ns"))))
utils::write.table(pair_tests, file.path(audit_dir, "FIG1B_PATIENT_LEVEL_PAIRED_TESTS.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
B_pool_region <- do.call(rbind, lapply(regions, function(rg) {
  z <- B_plot[as.character(B_plot$region) == rg, , drop = FALSE]
  data.frame(region = rg, spot_n = nrow(z), patient_n = length(unique(z$patient_id)),
    median = stats::median(z$cottrazm_CNV_score), q1 = unname(stats::quantile(z$cottrazm_CNV_score, .25, type = 7)),
    q3 = unname(stats::quantile(z$cottrazm_CNV_score, .75, type = 7)),
    pooled_spot_distribution_only = TRUE, stringsAsFactors = FALSE)
}))
utils::write.table(B_pool_region, file.path(audit_dir, "FIG1B_POOLED_SPOT_DISTRIBUTION.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
patient_region$region_x <- as.numeric(patient_region$region)
B_max_y <- max(B_plot$cottrazm_CNV_score, na.rm = TRUE)
B_span <- max(B_max_y, 1)
bracket_df <- data.frame(x1 = c(1, 2), x2 = c(3, 3), y = B_max_y + B_span * c(.12, .23),
  label = pair_tests$label[match(c("Tumor vs Stroma", "Tumor vs Interface"), pair_tests$comparison)],
  stringsAsFactors = FALSE)
pB_dist <- ggplot(B_plot, aes(x = region_x, y = cottrazm_CNV_score, fill = region)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.42, colour = NA, linewidth = 0) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.25, alpha = 0.8, colour = ink) +
  geom_line(data = patient_region, aes(x = region_x, y = patient_region_median, group = patient_id),
    inherit.aes = FALSE, colour = "#202A31", linewidth = 0.36, alpha = 0.72) +
  geom_point(data = patient_region, aes(x = region_x, y = patient_region_median),
    inherit.aes = FALSE, shape = 21, size = 1.25, stroke = 0.35, fill = "white", colour = "#202A31") +
  geom_segment(data = bracket_df, aes(x = x1, xend = x2, y = y, yend = y),
    inherit.aes = FALSE, linewidth = 0.25, colour = ink) +
  geom_segment(data = bracket_df, aes(x = x1, xend = x1, y = y - B_span * .025, yend = y),
    inherit.aes = FALSE, linewidth = 0.25, colour = ink) +
  geom_segment(data = bracket_df, aes(x = x2, xend = x2, y = y - B_span * .025, yend = y),
    inherit.aes = FALSE, linewidth = 0.25, colour = ink) +
  geom_text(data = bracket_df, aes(x = (x1 + x2) / 2, y = y + B_span * .012, label = label),
    inherit.aes = FALSE, size = pt_to_mm(5.0), family = "Arial", fontface = "bold", colour = ink) +
  scale_fill_manual(values = region_cols, limits = regions, drop = FALSE, guide = "none") +
  scale_x_continuous(breaks = 1:3, labels = regions, limits = c(0.5, 3.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, B_max_y + B_span * .32), breaks = scales::breaks_pretty(4), expand = c(0, 0)) +
  labs(x = NULL, y = "Cottrazm CNV score") +
  theme_pub + theme(axis.text.x = element_text(size = 5.2), axis.title.y = element_text(size = 5.2),
    panel.grid.major.y = element_line(colour = rule, linewidth = 0.2),
    plot.margin = margin(1, 1.0, 0.8, 0.5, unit = "mm"))
pB <- panel("B", "Spatial CNV profiles",
  (pB_maps | pB_dist) + plot_layout(widths = c(0.95, 1.05)), head_h = 0.085)
# Panel C: color fill and printed annotation are both the same raw regional median.
kegg_spec <- list(
  c("Pyruvate metabolism", "Pyruvate metabolism"),
  c("Glycolysis / Gluconeogenesis", "Glycolysis / gluconeogenesis"),
  c("Citrate cycle (TCA cycle)", "TCA cycle"),
  c("Oxidative phosphorylation", "Oxidative phosphorylation"),
  c("Pentose phosphate pathway", "Pentose phosphate"),
  c("Glutathione metabolism", "Glutathione"),
  c("Alanine, aspartate and glutamate metabolism", "Ala / Asp / Glu metabolism"),
  c("Glycine, serine and threonine metabolism", "Gly / Ser / Thr metabolism"),
  c("Arginine and proline metabolism", "Arginine / proline"),
  c("Fatty acid degradation", "Fatty acid degradation"),
  c("Fatty acid biosynthesis", "Fatty acid biosynthesis"),
  c("Glycerophospholipid metabolism", "Glycerophospholipid"),
  c("Purine metabolism", "Purine metabolism"),
  c("One carbon pool by folate", "One-carbon / folate")
)
task_spec <- list(
  c("ATP generation from glucose (hypoxic conditions) - glycolysis", "ATP from glucose; glycolysis"),
  c("Glucose to lactate conversion", "Glucose to lactate task"),
  c("Gluconeogenesis from pyruvate", "Pyruvate gluconeogenesis"),
  c("Krebs cycle - NADH generation", "TCA / NADH generation"),
  c("Glutaminolysis (glutamine to lactate)", "Glutaminolysis to lactate"),
  c("Malate to pyruvate conversion", "Malate to pyruvate task")
)
make_heat_data <- function(tbl, spec, digits, key_rows) {
  rows <- lapply(seq_along(spec), function(i) {
    raw <- spec[[i]][1]
    lab <- spec[[i]][2]
    z <- tbl[as.character(tbl$feature) == raw, , drop = FALSE]
    if (nrow(z) != 3L || anyDuplicated(as.character(z$region)) ||
        !setequal(as.character(z$region), regions)) stop("Incomplete regional summary for: ", raw)
    v <- setNames(as.numeric(z$median), as.character(z$region))
    data.frame(row = i, row_y = length(spec) - i + 1L, feature = lab,
      region = regions, region_x = c(3.0, 3.8, 4.6), fill_value = unname(v[regions]),
      printed_value = sprintf(paste0("%.", digits, "f"), unname(v[regions])),
      key = lab %in% key_rows, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (any(!is.finite(out$fill_value))) stop("Non-finite raw median in panel C.")
  out$printed_rounded_value <- as.numeric(out$printed_value)
  out$rounding_error <- abs(out$fill_value - out$printed_rounded_value)
  if (any(out$rounding_error > 10^(-digits) * 0.51)) stop("Panel C printed value is not a rounded form of its fill value.")
  score_range <- range(out$fill_value)
  if (!is.finite(diff(score_range)) || diff(score_range) <= 0) stop("Panel C color scale has no score range.")
  col_fn <- scales::gradient_n_pal(C_palette, values = C_color_stops, space = "Lab")
  color_at_score <- col_fn((out$fill_value - score_range[1]) / diff(score_range))
  rgb <- grDevices::col2rgb(color_at_score) / 255
  lum <- 0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ]
  # Use white only on genuinely dark tiles; dark text remains readable on the
  # pale-to-mid score fills at the final printed size.
  out$label_colour <- ifelse(lum < 0.30, "white", ink)
  out
}
kegg_key <- c("Pyruvate metabolism", "Glycolysis / gluconeogenesis", "TCA cycle")
task_key <- c("ATP from glucose; glycolysis", "Glucose to lactate task", "Pyruvate gluconeogenesis")
C_palette <- c("#233B5D", "#3D8292", "#91BFAE", "#F0D17A", "#E69F55", "#D16A50", "#8E3047")
C_color_stops <- c(0, 0.12, 0.27, 0.46, 0.62, 0.78, 1)
kegg_h <- make_heat_data(C, kegg_spec, 3, kegg_key)
task_h <- make_heat_data(T, task_spec, 2, task_key)
for (entry in list(list(d = kegg_h, name = "KEGG"), list(d = task_h, name = "SCELLFIE"))) {
  z <- entry$d[c("feature", "region", "fill_value", "printed_value",
                 "printed_rounded_value", "rounding_error", "key")]
  score_range <- range(entry$d$fill_value)
  if (!is.finite(diff(score_range)) || diff(score_range) <= 0) stop("Panel C color scale has no score range: ", entry$name)
  color_mapper <- scales::gradient_n_pal(C_palette, values = C_color_stops, space = "Lab")
  z$display_color <- color_mapper((z$fill_value - score_range[1]) / diff(score_range))
  z$color_scale_min <- score_range[1]
  z$color_scale_max <- score_range[2]
  z$colorbar_breaks <- paste(format(if (score_range[1] < 0 && score_range[2] > 0)
    c(score_range[1], 0, score_range[2]) else c(score_range[1], mean(score_range), score_range[2]),
    digits = 4, trim = TRUE), collapse = ";")
  z$color_mapping <- "monotone shared raw-score scale; warm color transitions begin earlier to make higher medians easier to distinguish"
  utils::write.table(z, file.path(audit_dir, paste0("FIG1C_", entry$name, "_COLOR_VALUE_AUDIT.tsv")),
                     sep = "\t", quote = TRUE, row.names = FALSE)
}
plot_raw_heat <- function(d, title) {
  score_range <- range(d$fill_value)
  score_breaks <- if (score_range[1] < 0 && score_range[2] > 0) {
    c(score_range[1], 0, score_range[2])
  } else {
    c(score_range[1], mean(score_range), score_range[2])
  }
  score_accuracy <- 0.01
  score_labels <- scales::label_number(accuracy = score_accuracy)(score_breaks)
  score_labels[score_breaks == 0] <- "0"
  nonkey <- d[!d$key & d$region != "Tumor", , drop = FALSE]
  bold_values <- d[d$key | d$region == "Tumor", , drop = FALSE]
  row_labels <- d[!duplicated(d$feature), c("feature", "row_y", "key"), drop = FALSE]
  row_labels_plain <- row_labels[!row_labels$key, , drop = FALSE]
  row_labels_bold <- row_labels[row_labels$key, , drop = FALSE]
  n <- max(d$row)
  ggplot() +
    geom_tile(data = d, aes(x = region_x, y = row_y, fill = fill_value),
              width = 0.74, height = 0.92, colour = "white", linewidth = 0.28) +

    geom_text(data = nonkey, aes(x = region_x, y = row_y, label = printed_value, colour = label_colour),
              family = "Arial", size = pt_to_mm(5.0)) +
    geom_text(data = bold_values, aes(x = region_x, y = row_y, label = printed_value, colour = label_colour),
              family = "Arial", size = pt_to_mm(5.05), fontface = "bold") +
    geom_text(data = row_labels_plain, aes(x = 2.50, y = row_y, label = feature),
              family = "Arial", size = pt_to_mm(5.0), hjust = 1, colour = ink) +
    geom_text(data = row_labels_bold, aes(x = 2.50, y = row_y, label = feature),
              family = "Arial", size = pt_to_mm(5.0), hjust = 1, colour = ink, fontface = "bold") +
    scale_colour_identity() +
    scale_fill_gradientn(colours = C_palette, values = C_color_stops,
      limits = score_range, breaks = score_breaks,
      labels = score_labels,
      oob = scales::squish, name = "Regional median score", guide = guide_colourbar(direction = "horizontal",
      title.position = "top", title.hjust = 0, barwidth = grid::unit(34, "mm"),
      barheight = grid::unit(1.15, "mm"), label.theme = element_text(size = 5.0))) +
    scale_x_continuous(limits = c(0.25, 5.10), breaks = c(3.0, 3.8, 4.6),
      labels = c("Stroma", "Interface", "Tumor"), position = "top", expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, n + 0.65), breaks = NULL, expand = c(0, 0)) +
    labs(title = title, x = NULL, y = NULL) +
    theme_pub + theme(plot.title = element_text(size = 5.6, face = "bold", hjust = 0,
      margin = margin(b = 0.4, unit = "mm")),
      axis.text.x.top = element_text(size = 5.0, face = "bold", margin = margin(b = 0.5, unit = "mm")),
      axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(),
      legend.position = "bottom", legend.justification = "left", legend.box = "horizontal",
      legend.title = element_text(size = 5.0), legend.text = element_text(size = 5.0),
      legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0.6, 1, 0.5, 0.6, unit = "mm"))
}
pC_kegg <- plot_raw_heat(kegg_h, "KEGG pathway scores")
pC_task <- plot_raw_heat(task_h, "scCellFie task scores")
pC <- panel("C", "Regional metabolic landscape",
            (pC_kegg / pC_task) + plot_layout(heights = c(1.78, 0.80)))

# Panel D: same spot set and map geometry for all three frozen scores.
D_plot <- D[as.character(D$sample_id) == "GSM8427440", , drop = FALSE]
if (nrow(D_plot) != 3604L || anyDuplicated(D_plot$spot_barcode)) stop("Panel D is not 3,604 unique spots.")
if (!setequal(D_plot$spot_barcode, A$spot_barcode)) stop("Panel D spot IDs differ from the frozen map.")
D_cols <- c("score_pyruvate_metabolism", "score_glycolysis_gluconeogenesis", "score_citrate_cycle_tca")
if (any(!is.finite(as.matrix(data.frame(lapply(D_plot[D_cols], as.numeric)))))) {
  stop("Panel D contains a missing or non-finite pathway score; no spot may be silently dropped.")
}
D_lim <- lapply(D_cols, function(nm) range(as.numeric(D_plot[[nm]]), na.rm = TRUE))
if (any(!vapply(D_lim, function(z) length(z) == 2L && all(is.finite(z)) && diff(z) > 0, logical(1)))) {
  stop("Panel D requires finite, non-constant pathway scores across all retained spots.")
}
D_specs <- data.frame(
  col = D_cols,
  title = c("Pyruvate metabolism", "Glycolysis", "TCA cycle"),
  palette = c("magma", "viridis", "cividis"),
  low = vapply(D_lim, function(z) z[[1]], numeric(1)),
  high = vapply(D_lim, function(z) z[[2]], numeric(1)),
  scale_policy = "full observed pathway-score range; all spots retained without score clipping",
  stringsAsFactors = FALSE
)
utils::write.table(D_specs, file.path(audit_dir, "FIG1D_DISPLAY_LIMITS.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
d_extent <- he_data[[1]]
plot_pathway <- function(i) {
  spec <- D_specs[i, ]
  palette <- scales::viridis_pal(option = spec$palette)(256)
  ggplot(D_plot, aes(x = as.numeric(image_pixel_x), y = as.numeric(image_pixel_y),
                     colour = as.numeric(.data[[spec$col]]))) +
    geom_point(size = 0.66, stroke = 0) +
    scale_colour_gradientn(colours = palette, limits = c(spec$low, spec$high), oob = scales::squish,
      breaks = scales::breaks_pretty(2), name = NULL,
      guide = guide_colourbar(direction = "horizontal", title = NULL,
        barwidth = grid::unit(20, "mm"), barheight = grid::unit(1.0, "mm"),
        label.theme = element_text(size = 5.0))) +
    scale_x_continuous(limits = d_extent$crop_x, expand = c(0, 0)) +
    scale_y_reverse(limits = d_extent$crop_y, expand = c(0, 0)) +
    coord_fixed(clip = "on") + theme_map +
    theme(plot.title = element_text(size = 5.35, face = "plain", hjust = 0.5),
      legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 5.0),
      plot.margin = margin(1, 1, 0.7, 1, unit = "mm")) +
    labs(title = spec$title)
}
pD_body <- wrap_plots(lapply(seq_len(3), plot_pathway), ncol = 3, widths = c(1, 1, 1))
pD <- panel("D", "Spatial localization of pyruvate-related metabolism", pD_body)

# Panel E: patient medians centered to each patient's frozen Stroma value.
e <- E[as.character(E$pathway) == "Pyruvate metabolism", , drop = FALSE]
patient_ids <- sort(unique(as.character(e$patient_id)))
if (length(patient_ids) != 13L || anyDuplicated(e[c("patient_id", "region")])) stop("Panel E patient-region table is not 13 unique patients.")
wide <- matrix(NA_real_, nrow = length(patient_ids), ncol = length(regions),
               dimnames = list(patient_ids, regions))
for (pid in patient_ids) for (reg in regions) {
  z <- as.numeric(e$patient_region_median[as.character(e$patient_id) == pid & as.character(e$region) == reg])
  if (length(z) != 1L || !is.finite(z)) stop("Panel E patient-region median missing/duplicated.")
  wide[pid, reg] <- z
}
centered <- sweep(wide, 1, wide[, "Stroma"], "-")
pos_tumor_stroma <- sum(centered[, "Tumor"] > 0)
pos_tumor_interface <- sum((wide[, "Tumor"] - wide[, "Interface"]) > 0)
if (pos_tumor_stroma != 10L || pos_tumor_interface != 13L) stop("Panel E direction counts differ from the frozen source.")
patient_long <- data.frame(
  patient_id = rep(patient_ids, each = 3),
  region = factor(rep(regions, times = length(patient_ids)), levels = regions),
  centered_score = as.vector(t(centered)), stringsAsFactors = FALSE
)
patient_median <- data.frame(region = factor(regions, levels = regions),
  centered_score = apply(centered, 2, stats::median))
e_stats <- data.frame(
  comparison = c("Tumor > Stroma", "Tumor > Interface"),
  positive_patients = c(pos_tumor_stroma, pos_tumor_interface),
  n_patients = length(patient_ids),
  statistic = "direction count; no patient-level p-value"
)
utils::write.table(e_stats, file.path(audit_dir, "FIG1E_PATIENT_DIRECTION_COUNTS.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
pE_chart <- ggplot(patient_long, aes(x = region, y = centered_score, group = patient_id)) +
  geom_hline(yintercept = 0, linewidth = 0.28, linetype = "dashed", colour = "#839098") +
  geom_line(colour = "#AAB4B9", alpha = 0.68, linewidth = 0.32) +
  geom_point(data = patient_long[patient_long$region != "Stroma", ],
             colour = "#73838B", size = 0.68, stroke = 0) +
  geom_line(data = patient_median, aes(x = region, y = centered_score, group = 1),
            inherit.aes = FALSE, colour = "#B94D50", linewidth = 0.88) +
  geom_point(data = patient_median, aes(x = region, y = centered_score),
             inherit.aes = FALSE, colour = "#B94D50", size = 1.35) +
  scale_x_discrete(limits = regions, drop = FALSE) +
  scale_y_continuous(limits = c(-0.075, 0.096),
    breaks = c(-0.06, -0.03, 0, 0.03, 0.06, 0.09), expand = c(0, 0)) +
  labs(x = NULL, y = "Centered ssGSEA score") +
  theme_pub + theme(axis.text = element_text(size = 6.0), axis.text.x = element_text(size = 6.0),
    axis.title.y = element_text(size = 6.2),
    panel.grid.major.y = element_line(colour = rule, linewidth = 0.22),
    plot.margin = margin(1.2, 1.5, 1.1, 1.2, unit = "mm"))
pE <- panel("E", "Patient-level regional differences", pE_chart, head_h = 0.09)

# Panel F: reuse the frozen patient traces and median/IQR; no interpolation or re-scoring.
f <- F[as.character(F$pathway) == "Pyruvate metabolism", , drop = FALSE]
f$bin_mid_um <- as.numeric(f$bin_mid_um)
numeric_f <- c("patient_median_centered_score", "median_patient_centered_score",
               "q1_patient_centered_score", "q3_patient_centered_score")
for (nm in numeric_f) f[[nm]] <- as.numeric(f[[nm]])
if (!nrow(f) || any(!is.finite(as.matrix(f[c("bin_mid_um", numeric_f)])))) stop("Panel F frozen summary is incomplete.")
f_summary <- unique(f[c("bin_mid_um", "median_patient_centered_score",
                        "q1_patient_centered_score", "q3_patient_centered_score")])
if (anyDuplicated(f_summary$bin_mid_um)) stop("Panel F aggregate values are inconsistent across patient rows.")
f_con <- F_contrast[as.character(F_contrast$pathway) == "Pyruvate metabolism" &
                    as.numeric(F_contrast$window_um) == 500, , drop = FALSE]
if (length(unique(as.character(f_con$patient_id))) != 13L) stop("Panel F 500-um contrast does not include 13 patients.")
inside_n <- sum(as.character(f_con$direction) == "positive")
if (inside_n != 10L) stop("Panel F direction count differs from frozen result.")
utils::write.table(f_con, file.path(audit_dir, "FIG1F_500UM_FROZEN_PATIENT_CONTRASTS.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
pF_chart <- ggplot() +
  geom_line(data = f[f$bin_mid_um < 0, ],
    aes(x = bin_mid_um, y = patient_median_centered_score, group = patient_id),
    colour = "#AAB4B9", alpha = 0.53, linewidth = 0.28) +
  geom_line(data = f[f$bin_mid_um > 0, ],
    aes(x = bin_mid_um, y = patient_median_centered_score, group = patient_id),
    colour = "#AAB4B9", alpha = 0.53, linewidth = 0.28) +
  geom_ribbon(data = f_summary[f_summary$bin_mid_um < 0, ],
    aes(x = bin_mid_um, ymin = q1_patient_centered_score, ymax = q3_patient_centered_score),
    fill = "#7CA8B8", alpha = 0.20, colour = NA) +
  geom_ribbon(data = f_summary[f_summary$bin_mid_um > 0, ],
    aes(x = bin_mid_um, ymin = q1_patient_centered_score, ymax = q3_patient_centered_score),
    fill = "#7CA8B8", alpha = 0.20, colour = NA) +
  geom_line(data = f_summary[f_summary$bin_mid_um < 0, ],
    aes(x = bin_mid_um, y = median_patient_centered_score), colour = "#286E87", linewidth = 0.82) +
  geom_point(data = f_summary[f_summary$bin_mid_um < 0, ],
    aes(x = bin_mid_um, y = median_patient_centered_score), colour = "#286E87", size = 0.83) +
  geom_line(data = f_summary[f_summary$bin_mid_um > 0, ],
    aes(x = bin_mid_um, y = median_patient_centered_score), colour = "#286E87", linewidth = 0.82) +
  geom_point(data = f_summary[f_summary$bin_mid_um > 0, ],
    aes(x = bin_mid_um, y = median_patient_centered_score), colour = "#286E87", size = 0.83) +
  geom_vline(xintercept = 0, colour = "#3D474D", linewidth = 0.32, linetype = "dashed") +
  geom_hline(yintercept = 0, colour = "#89959A", linewidth = 0.24, linetype = "dotted") +
  scale_x_continuous(limits = c(-630, 630), breaks = c(-600, -400, -200, 0, 200, 400, 600), expand = c(0, 0)) +
  labs(x = "Signed distance from tumor boundary (micrometres)", y = "Centered ssGSEA score") +
  theme_pub + theme(axis.title = element_text(size = 6.2), axis.text = element_text(size = 6.0),
    panel.grid.major.y = element_line(colour = rule, linewidth = 0.22),
    plot.margin = margin(1.2, 1.5, 1.1, 1.2, unit = "mm"))
pF <- panel("F", "Tumor-boundary distance profile", pF_chart, head_h = 0.09)

# Figure contract and asymmetric mixed-modality layout: image-first, then quantitative support.
row_ab <- wrap_plots(pA, pB, ncol = 2, widths = c(0.90, 1.10))
row_cd <- wrap_plots(pC, pD, ncol = 2, widths = c(0.75, 1.25))
row_ef <- wrap_plots(pE, pF, ncol = 2, widths = c(1, 1))
fig1 <- wrap_plots(row_ab, row_cd, row_ef, ncol = 1,
                   # Give the dense regional-score matrix enough physical height
                   # to remain readable at the final 183-mm print width.
                   heights = c(1.00, 1.60, 0.60)) +
  plot_annotation(theme = theme(plot.margin = margin(1.5, 2, 1.5, 2, unit = "mm")))

# Verify every quantitative input against the supplied source-package checksum manifest.
source_manifest_path <- file.path(source_root, "SHA256SUMS.txt")
manifest_lines <- readLines(source_manifest_path, warn = FALSE, encoding = "UTF-8")
manifest_parts <- strcapture("^([0-9a-fA-F]{64})\\s+(.+)$", manifest_lines,
  proto = list(hash = character(), rel = character()))
expected <- setNames(tolower(manifest_parts$hash), manifest_parts$rel)
used_rel <- c(
  "data/FIG1A_SPOT_REGION_ROSTER.tsv.gz", "data/FIG1B_SPOT_CNV_ROSTER.tsv.gz",
  "data/FIG1C_KEGG_REGION_SUMMARY.tsv", "data/FIG1C_SCELLFIE_TASK_REGION_SUMMARY.tsv",
  "data/FIG1D_SPOT_PATHWAY_SCORES.tsv.gz", "data/FIG1E_ALL_SPOT_REGIONS.tsv.gz",
  "data/FIG1E_PATIENT_REGION_SUMMARY.tsv", "data/FIG1F_PATIENT_DISTANCE_BIN_SUMMARY.tsv",
  "data/FIG1F_PATIENT_BOUNDARY_CONTRASTS.tsv"
)
used_source_manifest <- do.call(rbind, lapply(used_rel, function(rel) {
  path <- file.path(source_root, rel)
  actual <- sha_file(path)
  exp <- unname(expected[rel])
  data.frame(relative_path = rel, sha256 = actual, expected_sha256 = exp,
    matches_source_package = !is.na(exp) && identical(actual, exp),
    bytes = file.info(path)$size, stringsAsFactors = FALSE)
}))
if (any(!used_source_manifest$matches_source_package)) stop("A frozen source file hash does not match the package manifest.")
utils::write.table(used_source_manifest, file.path(audit_dir, "FROZEN_INPUT_SOURCE_MANIFEST.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)
frozen_copy_dir <- file.path(audit_dir, "FROZEN_INPUTS")
dir.create(frozen_copy_dir, recursive = TRUE, showWarnings = FALSE)
for (rel in used_rel) {
  dest <- file.path(frozen_copy_dir, basename(rel))
  if (!file.copy(file.path(source_root, rel), dest, overwrite = TRUE)) stop("Could not stage frozen source file: ", rel)
}

output_base <- file.path(out_dir, "KPY_Figure1_Nature_R4_Final_183x170mm")
width_in <- 183 / 25.4
height_in <- 170 / 25.4
svglite::svglite(paste0(output_base, ".svg"), width = width_in, height = height_in,
                 system_fonts = list(sans = "Arial"))
print(fig1); grDevices::dev.off()
grDevices::cairo_pdf(paste0(output_base, ".pdf"), width = width_in, height = height_in,
                     family = "Arial", onefile = TRUE)
print(fig1); grDevices::dev.off()
grDevices::png(paste0(output_base, ".png"), width = width_in, height = height_in,
               units = "in", res = 300, type = "cairo", bg = "white")
print(fig1); grDevices::dev.off()
grDevices::tiff(paste0(output_base, ".tiff"), width = width_in, height = height_in,
                units = "in", res = 600, type = "cairo", compression = "lzw", bg = "white")
print(fig1); grDevices::dev.off()

panel_source_manifest <- data.frame(
  panel = LETTERS[1:6],
  question = c(
    "Do original histology and frozen spatial region labels align within the same sections?",
    "Does the saved Cottrazm score reproduce and vary descriptively across frozen regions?",
    "How do frozen regional metabolic pathway/task medians compare?",
    "Where are three frozen RNA-derived pathway scores localized in the representative section?",
    "How do patient-level pathway medians vary across frozen regions?",
    "How does the frozen pathway score vary with signed distance from the tumor boundary?"
  ),
  frozen_source = c(
    "GEO original tissue_hires_image.png.gz + raw Space Ranger positions/scalefactors + FIG1E_ALL_SPOT_REGIONS.tsv.gz",
    "Original Cottrazm roster for P13034 plus same-method Cottrazm reruns on P21448 and P611; 9,558 spot records.",
    "FIG1C_KEGG_REGION_SUMMARY.tsv + FIG1C_SCELLFIE_TASK_REGION_SUMMARY.tsv",
    "FIG1D_SPOT_PATHWAY_SCORES.tsv.gz",
    "FIG1E_PATIENT_REGION_SUMMARY.tsv",
    "FIG1F_PATIENT_DISTANCE_BIN_SUMMARY.tsv + FIG1F_PATIENT_BOUNDARY_CONTRASTS.tsv"
  ),
  display_rule = c(
    "Each raw GEO H&E is paired above its own frozen Tumor/Interface/Stroma map; identical sample crop/coordinate limits.",
    "Three same-method spot maps with one shared color scale; violin distributions are descriptive; exact paired tests use patient-region medians (n=3), BH-adjusted.",
    "Raw median is used for both fill and printed number; predefined pyruvate-relevant rows remain bold.",
    "Same spots, crop, limits, point size, title size and colorbar geometry; independent pathway-specific display palette/range.",
    "Per-patient medians centered to that patient's Stroma median; 13 patient trajectories and median line.",
    "Frozen patient trajectories and aggregate median/IQR; no data interpolation across boundary zero."
  ),
  inference = c(
    "Descriptive spatial annotation; not a new pathology diagnosis.",
    "RNA-derived inferCNV scores across three independent sections; paired regional tests use n=3 and have limited attainable p-value resolution.",
    "Frozen summary; bold is pathway relevance, not statistical significance.",
    "RNA-derived ssGSEA scores; not metabolite concentration, flux or Kpy modification.",
    "13 patients; direction counts only, no patient-level test in the panel.",
    "13 patients; 500-um direction count only, no patient-level test in the panel."
  ),
  stringsAsFactors = FALSE
)
utils::write.table(panel_source_manifest, file.path(audit_dir, "FIG1_PANEL_SOURCE_MANIFEST.tsv"),
                   sep = "\t", quote = TRUE, row.names = FALSE)

writeLines(c(
  "Figure 1 R4 submission-style rendering",
  "",
  "Core conclusion: frozen spatial annotations and RNA-derived pathway estimates show descriptive regional and boundary-associated patterns across the reviewed LUAD sections.",
  "Archetype: image plate + quantitative support / asymmetric mixed-modality figure.",
  "Backend: R only, using the fixed R launcher.",
  "Final canvas: 183 x 170 mm (Nature double-column width and maximum figure height); Arial; upper-left uppercase panel labels A-F; editable SVG/PDF text; 300-dpi PNG and 600-dpi TIFF.",
  "",
  "Top figure row: A and B remain side-by-side. Each A sample column pairs its raw GEO H&E directly above the same sample frozen region map; both use identical crop bounds and aspect-locked coordinates, audited in FIG1A_PAIRED_VIEWPORT_AUDIT.tsv. Frozen SpaCET categories are Tumor, Interface and Stroma; Stroma is not relabeled as normal lung.",
  "Panel B: three same-method Cottrazm inferCNV score maps use one shared color scale. Each sample/spot score was matched to the frozen patient, region label and image coordinates; per-sample alignment checks are in FIG1B_FROZEN_ROSTER_ALIGNMENT.tsv. Violin/box distributions show spot-level score distributions; overlaid connected open points show each of three patients’ regional medians. Cottrazm selects its reference cluster independently within each section, so a common color scale aids display but does not establish external cross-patient calibration; paired inference is based on within-patient regional differences. The two prespecified comparisons (Tumor vs Stroma; Tumor vs Interface) use an exact paired sign-flip test on patient medians with BH adjustment. With n=3, both exact p and BH q are 0.25; the plot correctly shows ns rather than significance stars. Exact p and q values are in FIG1B_PATIENT_LEVEL_PAIRED_TESTS.tsv.",
  "Panel C: each tile's fill and printed label map to the same raw regional median; no row-centering is applied. A monotone warm continuous scale with compressed color stops gives clearer visual separation toward the high-score end, while colorbar ticks retain raw score units. Additional vertical space is allocated to C for legibility at final print size. Dark text is used on light and mid-tone fills; white text is reserved for dark fills. No outline is added. Prespecified pyruvate-relevant pathway labels and Tumor values remain bold. KEGG and scCellFie use separate scales.",
  "Panel D: the panel receives 62.5% of the C/D row width (C/D relative widths 0.75:1.25). All three maps retain the same 3,604 spots, crop limits, point size and colorbar geometry; pathway-specific display limits are recorded and spot scores are unchanged.",
  "Panel E: patient-level medians are centered to each patient's Stroma value. The 13 patients are the biological units; 10/13 have Tumor > Stroma and 13/13 have Tumor > Interface. These are direction counts, not a significance test.",
  "Panel F: frozen patient traces and precomputed median/IQR are retained. Negative signed distances are on the tumor side and positive distances on the non-tumor side; zero is the boundary. The axis unit is written as 'micrometres' for reliable glyph rendering. The frozen 500-um contrast indicates a positive tumor-side direction in 10/13 patients. No significance test is added.",
  "",
  "Raw image integrity: the original compressed GEO tissue_hires_image.png.gz files were decompressed to review copies without brightness, contrast, gamma, channel, stitching, or pseudocolor changes. Crops are rectangular coordinate windows based only on the frozen in-tissue spot extent plus a uniform margin.",
  "GEO metadata for the three H&E images was checked against the NCBI sample records: GSM8427440 / P13034 / SNV10N16-323-D; GSM8427430 / P21448 / SNV10N16-323-C; GSM8427434 / P611 / SNV10N16-321-A. Local raw image filenames, SHA-256 values and GEO record URLs are in FIG1A_GEO_SOURCE_METADATA_AUDIT.tsv.",
  "Raw-to-frozen spot count reconciliation: GSM8427440 3,604; GSM8427430 2,724; GSM8427434 3,230. Each equals the corresponding raw Space Ranger in_tissue count and frozen region-map roster count; see FIG1A_SAMPLE_COUNT_RECONCILIATION.tsv.",
  "Coordinate integrity: each raw tissue_positions_list.csv.gz barcode and tissue_hires_scalef was used to verify the corresponding frozen coordinate. The maximum x/y difference is recorded in FIG1A_RAW_COORDINATE_VALIDATION.tsv.",
  "Orientation QA: H&E uses raw top-origin raster rows with no vertical reversal; a direct-versus-mirrored spot overlay is retained. Pixel-patch luminance metrics are descriptive only. See FIG1A_HE_SPOT_REGISTRATION_QA.png and FIG1A_ORIENTATION_QA.md.",
  "Interpretation limits: Cottrazm values are RNA-derived inferred CNV scores, not direct DNA-level measurements. Panels C-F show transcriptomic pathway/task estimates, not metabolite concentrations, metabolic fluxes, or direct Kpy protein modification.",
  "Frozen region labels, AUCell and pathway scores were not recomputed. Cottrazm was run only for the two sections without prior same-method CNV results, using the original method and parameters; no new CNV algorithm or patient-level covariate was introduced. Patient-level paired statistics were computed only for the three CNV-scored patients.",
  "",
  "Figure-size reference: Nature Research Figure Guide, double-column width 183 mm, maximum figure height 170 mm, and 5–7 pt text: https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/",
  "Output formats: SVG, PDF, 300-dpi PNG and 600-dpi TIFF. See the source manifest and audit tables for checksums, exact data sources, mappings and display transforms."
), file.path(review_dir, "QA_REPORT.md"), useBytes = TRUE)

writeLines(c(
  "Figure 1 legend - R4",
  "A, Original NCBI GEO H&E images and corresponding frozen spatial-region maps for GSM8427440 (P13034; 3,604 spots), GSM8427430 (P21448; 2,724 spots) and GSM8427434 (P611; 3,230 spots). In each column, the H&E section is directly above its same-accession map. Region categories are frozen SpaCET labels (Tumor, Interface and Stroma); Stroma is not normal lung.",
  "B, Cottrazm-derived RNA-based inferCNV scores across GSM8427440 (P13034), GSM8427430 (P21448) and GSM8427434 (P611), displayed with one common color scale. The right panel shows spot distributions and patient-region medians. Cottrazm reference clusters were selected independently for each section; the common scale is for display and does not establish cross-patient calibration. Paired Tumor–Stroma and Tumor–Interface tests use exact sign-flip permutations of three within-patient regional medians with BH adjustment; neither comparison reaches significance at n=3 (ns). These are inferred RNA-based scores, not direct DNA-level CNV measurements.",
  "C, Frozen KEGG ssGSEA and scCellFie task medians across Stroma, Interface and Tumor. Tile fill and printed values represent the same raw regional median. A warm sequential scale highlights higher values, including Tumor values where observed, without changing scores or adding an outline. Bold pathway labels indicate predefined pyruvate relevance, not statistical significance.",
  "D, Frozen spot-level Pyruvate metabolism, Glycolysis and TCA-cycle ssGSEA scores in GSM8427440. The three maps share spot set and geometry; display palettes and color ranges are pathway-specific.",
  "E, Patient-level regional Pyruvate metabolism ssGSEA medians centered to each patient's Stroma median. Thin lines represent 13 patients; the heavy line and points show regional medians. Direction counts are descriptive, with no patient-level p-value shown.",
  "F, Patient-level centered Pyruvate metabolism ssGSEA scores by signed distance from the tumor boundary. Negative distances denote the tumor side and positive distances the non-tumor side; zero marks the boundary. Thin lines show patient profiles; the heavy line and shaded band show the frozen median and interquartile range. The 500-um inside/outside direction count is 10/13.",
  "All metabolic pathway/task scores are RNA-derived estimates and do not directly measure metabolite concentration, metabolic flux, or lysine pyruvylation."
), file.path(review_dir, "FIG1_LEGEND_R4.md"), useBytes = TRUE)

preview <- png::readPNG(paste0(output_base, ".png"))
svg_text <- paste(readLines(paste0(output_base, ".svg"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
svg_image_count <- length(gregexpr("<image", svg_text, fixed = TRUE)[[1]])
svg_text_count <- length(gregexpr("<text", svg_text, fixed = TRUE)[[1]])
if (!file.exists(paste0(output_base, ".pdf")) || !file.exists(paste0(output_base, ".tiff")) ||
    any(file.info(paste0(output_base, c(".svg", ".pdf", ".png", ".tiff")))$size <= 0)) {
  stop("One or more final figure exports are missing or empty.")
}
if (dim(preview)[2] < 2100 || dim(preview)[1] < 1950) stop("PNG final-size export dimensions are below the expected 300-dpi canvas.")
if (any(coord_manifest$max_abs_x_error_px > 1e-6) || any(coord_manifest$max_abs_y_error_px > 1e-6)) {
  stop("Raw image coordinate QA failed.")
}
writeLines(c(
  "Figure 1 R4 execution log",
  paste0("R version: ", getRversion()),
  paste0("Generated UTC: ", format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%d %H:%M:%S UTC")),
  paste0("Frozen input spot count A/B/D: ", nrow(A), "/", nrow(B_pkg), "/", nrow(D_plot)),
  paste0("Panel B native-vs-package spot-level checks passed: ", all(b_audit$result[2:8] == "TRUE")),
  paste0("Panel B frozen sample/patient/region/coordinate alignment passed: ", all(b_alignment$barcode_match & b_alignment$patient_match & b_alignment$region_match & b_alignment$coordinate_match)),
  paste0("Panel A raw GEO coordinate checks passed: ", all(coord_manifest$max_abs_x_error_px <= 1e-6 & coord_manifest$max_abs_y_error_px <= 1e-6)),
  paste0("Panel A sample spot counts: ", paste(paste(he_manifest$sample_id, he_manifest$n_region_spots, sep = "="), collapse = "; ")),
  "Panel A H&E display uses source row order (no raster reversal) with top-origin Space Ranger coordinates; both orientation overlays are saved for visual review.",
  "Panel A patient IDs are printed on both H&E and paired region-map rows.",
  paste0("Panel E patient direction counts: Tumor>Stroma ", pos_tumor_stroma, "/13; Tumor>Interface ", pos_tumor_interface, "/13"),
  paste0("Panel F 500-um tumor-side positive count: ", inside_n, "/13"),
  "Panel C uses one continuous raw-score scale per heatmap with a warm high-end mapping; displayed cell values and colorbar ticks map to the unchanged raw regional medians. Tumor values and pyruvate-relevant rows are emphasized with bold text, with no outline.",
  "Panels C/D relative widths: 0.75:1.25; C is narrower and D is wider. Panel C reserves additional vertical space for row and value readability at final print size. Dark text is used on light and mid-tone fills, and white text only on dark fills. The scCellFie display label 'Pyruvate gluconeogenesis' abbreviates the frozen feature 'Gluconeogenesis from pyruvate'.",
  paste0("Final canvas pixels: ", dim(preview)[2], " x ", dim(preview)[1], " at 300 dpi"),
  "Top row layout: A (paired original H&E and frozen region maps) sits beside B (inferred CNV map and region distribution).",
  paste0("SVG text nodes: ", svg_text_count, "; embedded image nodes: ", svg_image_count),
  paste0("Panel B patient paired tests: ", paste(pair_tests$comparison, pair_tests$label, paste0("q=", signif(pair_tests$BH_q, 3)), collapse = "; "), ". ns is retained where adjusted p >= 0.05."),
  "Rendering and all visual exports used R only."
), file.path(review_dir, "RUN_LOG.txt"), useBytes = TRUE)
utils::write.table(data.frame(
  output = paste0(basename(output_base), c(".svg", ".pdf", ".png", ".tiff")),
  bytes = file.info(paste0(output_base, c(".svg", ".pdf", ".png", ".tiff")))$size,
  sha256 = vapply(paste0(output_base, c(".svg", ".pdf", ".png", ".tiff")), sha_file, character(1))
), file.path(audit_dir, "FIG1_FINAL_EXPORT_CHECKS.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
cat("PANEL_B_AUDIT_OK=", all(b_audit$result[2:8] == "TRUE"), "\n", sep = "")
cat("HE_COORDINATES_OK=", all(coord_manifest$max_abs_x_error_px <= 1e-6 & coord_manifest$max_abs_y_error_px <= 1e-6), "\n", sep = "")
cat("FIGURE1_R4_RENDERED=", output_base, "\n", sep = "")
