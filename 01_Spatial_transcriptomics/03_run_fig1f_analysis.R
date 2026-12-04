options(stringsAsFactors = FALSE, width = 180, warn = 1)

OUT <- "external_data/KPY_FIG1F_SEMLA_BOUNDARY_PYRUVATE_20261022T165304Z"
FIG1E <- "external_data/KPY_FIG1E_MULTIPATIENT_METABOLIC_REGIONS_20261022T082756Z"
RAW <- "external_data/生信原始数据/01_转录组/03_空间转录组/M2_ST1A/01_GSE273378"
LOG <- file.path(OUT, "04_logs", "03_RUN_FIG1F_ANALYSIS.log")
dir.create(file.path(OUT, "00_admin"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "01_tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "02_figures", "FIG1F_DISTANCE_SPATIAL_QC"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "02_figures", "FIG1F_SECTION_CURVES"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "03_scripts"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "04_logs"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "07_cache", "semla_distance_objects"), recursive = TRUE, showWarnings = FALSE)
sink(LOG, split = TRUE)
options(error = function() { traceback(8); cat("TRACEBACK_END\n"); sink(); quit(status = 1) })
cat("FIG1F_START_UTC\t", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")

local_lib <- file.path(OUT, "05_software", "R-library")
.libPaths(c(local_lib, .libPaths()))
needed <- c("data.table", "dplyr", "tibble", "ggplot2", "mgcv", "semla", "Seurat", "jsonlite", "magick", "ragg", "patchwork", "dbscan")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Required packages unavailable: ", paste(missing_pkgs, collapse = ", "))
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(mgcv)
  library(semla)
  library(Seurat)
  library(jsonlite)
  library(magick)
  library(ragg)
  library(patchwork)
})
cat("R_VERSION\t", R.version.string, "\n", sep = "")
cat("PACKAGE_SEMLA\t", as.character(packageVersion("semla")), "\n", sep = "")
cat("PACKAGE_SEURAT\t", as.character(packageVersion("Seurat")), "\n", sep = "")
cat("PACKAGE_MGCV\t", as.character(packageVersion("mgcv")), "\n", sep = "")
cat("PACKAGE_DBSCAN\t", as.character(packageVersion("dbscan")), "\n", sep = "")

stopifnot(dir.exists(OUT), dir.exists(FIG1E), dir.exists(RAW))
regions_path <- file.path(FIG1E, "02_tables", "FIG1E_ALL_SPOT_REGIONS.tsv.gz")
scores_path <- file.path(FIG1E, "02_tables", "FIG1E_ALL_SPOT_PRIMARY_SCORES.tsv.gz")
qc_path <- file.path(FIG1E, "02_tables", "FIG1E_REGION_QC_SUMMARY.tsv")
map_path <- file.path(FIG1E, "01_inventory", "FIG1E_PATIENT_SECTION_MAPPING.tsv")
for (f in c(regions_path, scores_path, qc_path, map_path)) if (!file.exists(f)) stop("Missing frozen input: ", f)

regions <- fread(regions_path, showProgress = FALSE)
scores <- fread(scores_path, showProgress = FALSE)
qc <- fread(qc_path, showProgress = FALSE)
roster <- fread(map_path, showProgress = FALSE)
cat("INPUTS_LOADED\t", nrow(regions), "\t", nrow(scores), "\n", sep = "")
regions[, sample_id := as.character(sample_id)]
scores[, sample_id := as.character(sample_id)]
roster[, `:=`(gsm = as.character(gsm), sample_id = as.character(sample_id), patient_id = as.character(patient_id))]
qc[, `:=`(gsm = as.character(gsm), patient_id = as.character(patient_id))]
regions[, patient_id := as.character(patient_id)]
scores[, patient_id := as.character(patient_id)]

expected_pathways <- c("Pyruvate metabolism", "Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)")
pathway_cols <- c(
  "Pyruvate metabolism" = "Pyruvate_metabolism_score",
  "Glycolysis / Gluconeogenesis" = "Glycolysis_score",
  "Citrate cycle (TCA cycle)" = "TCA_score"
)
unknown_pathways <- setdiff(unique(scores$pathway), names(pathway_cols))
if (length(unknown_pathways)) stop("Unexpected pathway(s) in frozen score file: ", paste(unknown_pathways, collapse = ", "))
scores[, pathway_key := unname(pathway_cols[pathway])]

if (anyDuplicated(regions, by = c("sample_id", "spot_barcode"))) stop("Duplicate region keys in frozen FIG1E table")
if (anyDuplicated(scores, by = c("sample_id", "barcode", "pathway"))) stop("Duplicate score keys in frozen FIG1E table")
if (!setequal(unique(scores$pathway), expected_pathways)) stop("The frozen score table does not contain the exact expected three pathways")
cat("INPUT_KEY_VALIDATION_PASS\n")

roster[, official_QC_flag := as.logical(passed_qc)]
qc[, region_QC_flag_bool := as.logical(region_QC_auto_pass) & toupper(as.character(visual_review_status)) == "PASS"]
roster <- merge(roster, qc[, .(gsm, region_qc_pass = region_QC_flag_bool, n_region_spots = n_spots,
                               n_tumor, n_interface, n_stroma, region_qc_flag = region_QC_flag,
                               visual_review_status)], by = "gsm", all.x = TRUE, sort = FALSE)
roster[, primary_include := official_QC_flag & region_qc_pass]
roster[, primary_status := fifelse(!official_QC_flag, "EXCLUDED_OFFICIAL_SAMPLE_QC_FAIL",
                                   fifelse(!region_qc_pass, "EXCLUDED_FIG1E_REGION_QC_FAIL", "PRIMARY_ELIGIBLE"))]
eligible <- roster[primary_include == TRUE]
cat("COHORT_GATE\t", nrow(roster), "\t", nrow(eligible), "\t", uniqueN(eligible$patient_id), "\n", sep = "")
if (nrow(roster) != 16L || nrow(eligible) != 15L || uniqueN(eligible$patient_id) != 13L) {
  stop("Frozen roster gate mismatch: expected 16 roster sections, 15 eligible sections, and 13 patients; observed ",
       nrow(roster), "/", nrow(eligible), "/", uniqueN(eligible$patient_id))
}
if (nrow(roster[gsm == "GSM8427435" & primary_status == "EXCLUDED_OFFICIAL_SAMPLE_QC_FAIL"]) == 0L) {
  stop("GSM8427435 is not explicitly excluded by its frozen official-QC status")
}
fwrite(roster[order(gsm)], file.path(OUT, "01_tables", "FIG1F_SAMPLE_PATIENT_ROSTER.tsv"), sep = "\t", na = "NA")

# Full concordance audit for all 16 roster sections, including the retained official-QC failure.
conc_rows <- list()
cat("CONCORDANCE_BEGIN\n")
push_conc <- function(sample, check, observed, expected, status, detail = "") {
  conc_rows[[length(conc_rows) + 1L]] <<- data.table(sample_id = as.character(sample), check = check,
    observed = as.character(observed), expected = as.character(expected), status = status, detail = detail)
}
for (gsm in roster$gsm) {
  current_gsm <- gsm
  cat("CONCORDANCE_SAMPLE_BEGIN\t", gsm, "\n", sep = "")
  rr <- regions[sample_id == gsm]
  ss <- scores[sample_id == gsm]
  mp <- roster[roster$gsm == current_gsm]
  qrow <- qc[qc$gsm == current_gsm]
  reg_keys <- unique(rr$spot_barcode)
  score_keys <- unique(ss$barcode)
  dup_r <- sum(duplicated(rr, by = c("sample_id", "spot_barcode")))
  dup_s <- sum(duplicated(ss, by = c("sample_id", "barcode", "pathway")))
  cat("CONCORDANCE_DUP_KEYS_DONE\n")
  cnt <- ss[, .(n_pathway = uniqueN(pathway), n_score_value = sum(is.finite(score))), by = barcode]
  cnt_join <- merge(data.table(barcode = reg_keys), cnt, by = "barcode", all.x = TRUE)
  incomplete <- sum(is.na(cnt_join$n_pathway) | cnt_join$n_pathway != length(expected_pathways) |
                    is.na(cnt_join$n_score_value) | cnt_join$n_score_value != length(expected_pathways))
  cat("CONCORDANCE_SCORE_COMPLETENESS_DONE\n")
  meta_scores <- unique(ss[, .(barcode, score_region = SpaCET_region, score_patient = patient_id,
                                score_row = array_row, score_col = array_col,
                                score_total_UMI = total_UMI, score_nFeature = nFeature)])
  cc <- merge(rr[, .(spot_barcode, region = SpaCET_region, patient_id, array_row, array_col,
                      region_total_UMI = raw_umi, region_nFeature = nFeature)],
              meta_scores, by.x = "spot_barcode", by.y = "barcode", all = FALSE)
  cat("CONCORDANCE_METADATA_JOIN_DONE\n")
  region_mismatch <- sum(cc$region != cc$score_region, na.rm = TRUE)
  patient_mismatch <- sum(as.character(cc$patient_id) != as.character(cc$score_patient), na.rm = TRUE)
  row_mismatch <- sum(cc$array_row != cc$score_row, na.rm = TRUE)
  col_mismatch <- sum(cc$array_col != cc$score_col, na.rm = TRUE)
  umi_mismatch <- sum(cc$region_total_UMI != cc$score_total_UMI, na.rm = TRUE)
  feature_mismatch <- sum(cc$region_nFeature != cc$score_nFeature, na.rm = TRUE)
  push_conc(gsm, "region_duplicate_key_count", dup_r, 0, ifelse(dup_r == 0, "PASS", "FAIL"))
  push_conc(gsm, "score_duplicate_key_count", dup_s, 0, ifelse(dup_s == 0, "PASS", "FAIL"))
  push_conc(gsm, "region_spots_without_score_rows", length(setdiff(reg_keys, score_keys)), 0,
            ifelse(length(setdiff(reg_keys, score_keys)) == 0, "PASS", "REVIEW"))
  push_conc(gsm, "score_spots_without_region_rows", length(setdiff(score_keys, reg_keys)), 0,
            ifelse(length(setdiff(score_keys, reg_keys)) == 0, "PASS", "REVIEW"))
  push_conc(gsm, "spots_with_incomplete_three_pathway_scores", incomplete, 0,
            ifelse(incomplete == 0, "PASS", "REVIEW"), "Missing scores are retained as NA; no imputation")
  push_conc(gsm, "region_label_disagreement", region_mismatch, 0, ifelse(region_mismatch == 0, "PASS", "FAIL"))
  push_conc(gsm, "patient_id_disagreement", patient_mismatch, 0, ifelse(patient_mismatch == 0, "PASS", "FAIL"))
  push_conc(gsm, "array_row_disagreement", row_mismatch, 0, ifelse(row_mismatch == 0, "PASS", "FAIL"))
  push_conc(gsm, "array_col_disagreement", col_mismatch, 0, ifelse(col_mismatch == 0, "PASS", "FAIL"))
  push_conc(gsm, "raw_umi_vs_score_total_UMI_disagreement", umi_mismatch, 0, ifelse(umi_mismatch == 0, "PASS", "REVIEW"))
  push_conc(gsm, "nFeature_vs_score_nFeature_disagreement", feature_mismatch, 0, ifelse(feature_mismatch == 0, "PASS", "REVIEW"))
  push_conc(gsm, "frozen_region_spots_vs_roster", nrow(rr), mp$in_tissue_spots, ifelse(nrow(rr) == mp$in_tissue_spots, "PASS", "REVIEW"))
  push_conc(gsm, "official_sample_qc", mp$official_QC_flag, "TRUE", ifelse(mp$official_QC_flag, "PASS", "EXCLUDED"),
            ifelse(mp$official_QC_flag, "Included if region QC also passes", "Retained in roster; excluded from primary distance analysis"))
  push_conc(gsm, "region_visual_qc", mp$region_qc_pass, "TRUE", ifelse(isTRUE(mp$region_qc_pass), "PASS", "FAIL"), as.character(qrow$region_qc_flag))
}
concordance <- rbindlist(conc_rows, fill = TRUE)
cat("CONCORDANCE_END\t", nrow(concordance), "\n", sep = "")
fwrite(concordance, file.path(OUT, "01_tables", "FIG1F_INPUT_CONCORDANCE.tsv"), sep = "\t", na = "NA")

score_wide <- dcast(scores[, .(sample_id, barcode, pathway_key, score)], sample_id + barcode ~ pathway_key,
                    value.var = "score", fill = NA_real_)
cat("SCORE_WIDEN_PASS\n")
for (nm in unname(pathway_cols)) if (!nm %in% names(score_wide)) score_wide[, (nm) := NA_real_]
setcolorder(score_wide, c("sample_id", "barcode", unname(pathway_cols)))
score_audit <- merge(regions[, .(sample_id, patient_id, barcode = spot_barcode, SpaCET_region, array_row, array_col,
                                total_UMI = raw_umi)],
                     score_wide, by = c("sample_id", "barcode"), all.x = TRUE, sort = FALSE)
score_audit[, missing_pathways := apply(.SD, 1L, function(v) {
  paste(unname(pathway_cols)[!is.finite(as.numeric(v))], collapse = ";")
}), .SDcols = unname(pathway_cols)]
score_audit <- score_audit[nzchar(missing_pathways)]
fwrite(score_audit, file.path(OUT, "01_tables", "FIG1F_INCOMPLETE_SCORE_SPOTS.tsv"), sep = "\t", na = "NA")
regions_join <- copy(regions)
regions_join[, row_order__ := .I]
spot_base <- merge(regions_join, score_wide, by.x = c("sample_id", "spot_barcode"), by.y = c("sample_id", "barcode"),
                   all.x = TRUE, sort = FALSE)
setorder(spot_base, row_order__)
spot_base[, row_order__ := NULL]
spot_base[, isTumor := fcase(SpaCET_region == "Tumor", "Tumor",
                             SpaCET_region %chin% c("Interface", "Stroma"), "non-Tumor",
                             default = NA_character_)]
spot_base[, barcode := spot_barcode]
spot_base[, total_UMI := as.numeric(raw_umi)]
setkey(spot_base, sample_id, barcode)

find_one <- function(path, pattern, label) {
  ff <- list.files(path, pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (length(ff) != 1L) stop(label, " expected exactly one file in ", path, "; found ", length(ff))
  ff[[1L]]
}
copy_gzip_uncompressed <- function(src, dst) {
  con_in <- gzfile(src, open = "rb")
  on.exit(close(con_in))
  con_out <- file(dst, open = "wb")
  on.exit(close(con_out), add = TRUE)
  repeat {
    b <- readBin(con_in, what = "raw", n = 1024L * 1024L)
    if (!length(b)) break
    writeBin(b, con_out)
  }
}
component_summary <- function(nodes, edges) {
  nodes <- unique(as.character(nodes))
  if (!length(nodes)) return(list(n_components = 0L, largest_component = 0L, singleton_components = 0L))
  idx <- setNames(seq_along(nodes), nodes)
  parent <- seq_along(nodes)
  find_root <- function(i) {
    while (parent[i] != i) {
      parent[i] <<- parent[parent[i]]
      i <- parent[i]
    }
    i
  }
  if (nrow(edges)) {
    ei <- match(edges$from, nodes)
    ej <- match(edges$to, nodes)
    good <- is.finite(ei) & is.finite(ej)
    for (k in which(good)) {
      ri <- find_root(ei[k]); rj <- find_root(ej[k])
      if (ri != rj) parent[rj] <- ri
    }
  }
  roots <- vapply(seq_along(nodes), find_root, integer(1))
  sizes <- sort(as.integer(table(roots)), decreasing = TRUE)
  list(n_components = length(sizes), largest_component = if (length(sizes)) sizes[1] else 0L,
       singleton_components = sum(sizes == 1L))
}

eligible_ids <- eligible$gsm
section_results <- list()
distance_rows <- list()
section_models <- list()
for (ii in seq_along(eligible_ids)) {
  gsm <- eligible_ids[[ii]]
  current_gsm <- gsm
  cat("SECTION_BEGIN\t", ii, "/", length(eligible_ids), "\t", gsm, "\n", sep = "")
  section <- spot_base[sample_id == gsm]
  info <- roster[roster$gsm == current_gsm]
  if (nrow(info) != 1L) stop("Expected exactly one roster row for ", gsm, "; found ", nrow(info))
  expr_dir <- file.path(RAW, "expression", gsm)
  spatial_dir <- file.path(RAW, "spatial", gsm)
  matrix_gz <- find_one(expr_dir, "_matrix\\.mtx\\.gz$", "matrix")
  barcodes_gz <- find_one(expr_dir, "_barcodes\\.tsv\\.gz$", "barcodes")
  features_gz <- find_one(expr_dir, "_features\\.tsv\\.gz$", "features")
  positions_gz <- find_one(spatial_dir, "_tissue_positions(_list)?\\.csv\\.gz$", "tissue positions")
  scales_gz <- find_one(spatial_dir, "_scalefactors_json\\.json\\.gz$", "scalefactors")
  img_original <- file.path(FIG1E, "09_cache", "images", paste0(gsm, "_tissue_hires.png"))
  if (!file.exists(img_original)) stop("Missing cached frozen H&E thumbnail for ", gsm)

  stage_dir <- NULL
  sec_result <- tryCatch({
    stage_dir <- tempfile(pattern = paste0(gsm, "_"), tmpdir = file.path(OUT, "07_cache", "semla_input"))
    dir.create(stage_dir, recursive = TRUE)
    for (pair in list(c(matrix_gz, "matrix.mtx.gz"), c(barcodes_gz, "barcodes.tsv.gz"), c(features_gz, "features.tsv.gz"))) {
      if (!file.copy(pair[1], file.path(stage_dir, pair[2]), overwrite = TRUE)) stop("Failed staging matrix source for ", gsm)
    }
    sdir <- file.path(stage_dir, "spatial"); dir.create(sdir)
    posfile <- file.path(sdir, "tissue_positions_list.csv")
    jsonfile <- file.path(sdir, "scalefactors_json.json")
    copy_gzip_uncompressed(positions_gz, posfile)
    copy_gzip_uncompressed(scales_gz, jsonfile)
    imgfile <- file.path(stage_dir, "tissue_hires_image.png")
    if (!file.copy(img_original, imgfile, overwrite = TRUE)) stop("Failed staging image for ", gsm)
    scale_json <- jsonlite::fromJSON(jsonfile)
    hires_sf <- as.numeric(scale_json$tissue_hires_scalef)
    if (!is.finite(hires_sf) || hires_sf <= 0) stop("Invalid tissue_hires_scalef for ", gsm)

    se <- semla::ReadVisiumData(
      infoTable = tibble::tibble(samples = stage_dir, imgs = imgfile, spotfiles = posfile, json = jsonfile),
      verbose = FALSE
    )
    bc <- colnames(se)
    if (anyDuplicated(bc)) stop("Duplicate semla barcodes in ", gsm)
    if (!setequal(bc, section$barcode)) {
      stop("Barcode mismatch for ", gsm, ": matrix-only=", length(setdiff(bc, section$barcode)),
           "; frozen-only=", length(setdiff(section$barcode, bc)))
    }
    idx <- match(bc, section$barcode)
    se$SpaCET_region <- section$SpaCET_region[idx]
    se$isTumor <- section$isTumor[idx]
    if (sum(se$isTumor == "Tumor", na.rm = TRUE) == 0L) stop("No frozen Tumor spots in ", gsm)

    staff <- semla::GetStaffli(se)@meta_data
    staff <- staff[match(bc, staff$barcode), , drop = FALSE]
    xy <- as.matrix(staff[, c("pxl_col_in_fullres", "pxl_row_in_fullres")])
    nearest <- dbscan::kNN(xy, k = 1)$dist[, 1]
    min_spacing_px <- min(nearest[is.finite(nearest) & nearest > 0], na.rm = TRUE)
    median_spacing_px <- median(nearest[is.finite(nearest) & nearest > 0], na.rm = TRUE)
    px_per_100um <- min_spacing_px
    um_per_px <- 100 / px_per_100um
    hires_xy <- xy * hires_sf
    frozen_xy <- as.matrix(section[match(bc, section$barcode), .(image_pixel_x, image_pixel_y)])
    xy_err <- sqrt(rowSums((hires_xy - frozen_xy)^2))
    array_row_err <- abs(as.numeric(staff$y) - as.numeric(section[match(bc, section$barcode)]$array_row))
    array_col_err <- abs(as.numeric(staff$x) - as.numeric(section[match(bc, section$barcode)]$array_col))
    image_info <- semla::GetStaffli(se)@image_info
    recognized_hires <- nrow(image_info) == 1L && identical(as.character(image_info$type[1]), "tissue_hires")

    # The same default spatial network that RadialDistance uses is retained for topology audit.
    network_list <- semla::GetSpatialNetwork(se, coords = "pixels")
    network <- as.data.table(network_list[[1]])
    tumor_barcodes <- bc[which(se$isTumor == "Tumor")]
    non_tumor_barcodes <- bc[which(se$isTumor == "non-Tumor")]
    tumor_edges <- network[from %chin% tumor_barcodes & to %chin% tumor_barcodes]
    non_tumor_edges <- network[from %chin% non_tumor_barcodes & to %chin% non_tumor_barcodes]
    tumor_degree <- tumor_edges[, .(degree = .N), by = from]
    tumor_degree_all <- data.table(from = tumor_barcodes)
    tumor_degree_all <- merge(tumor_degree_all, tumor_degree, by = "from", all.x = TRUE)
    tumor_degree_all[is.na(degree), degree := 0L]
    semla_removed_singletons <- tumor_degree_all[degree <= 1L, from]
    tumor_comp <- component_summary(tumor_barcodes, tumor_edges[, .(from, to)])
    nontumor_comp <- component_summary(non_tumor_barcodes, non_tumor_edges[, .(from, to)])

    se <- semla::RadialDistance(se, column_name = "isTumor", selected_groups = "Tumor",
                                convert_to_microns = TRUE, remove_singletons = TRUE, verbose = FALSE)
    md <- se[[]]
    if (!"r_dist_Tumor" %in% names(md)) stop("semla did not return r_dist_Tumor for ", gsm)
    d <- as.numeric(md[match(bc, rownames(md)), "r_dist_Tumor"])
    names(d) <- bc
    if (length(d) != length(bc)) stop("Distance vector length mismatch for ", gsm)

    labels <- section[match(bc, section$barcode), isTumor]
    tumor_nonnegative <- labels == "Tumor" & is.finite(d) & d >= 0
    nontumor_negative <- labels == "non-Tumor" & is.finite(d) & d < 0
    nonnegative_unexplained <- sum(tumor_nonnegative & !bc %chin% semla_removed_singletons, na.rm = TRUE)
    unexpected_sign <- nonnegative_unexplained + sum(nontumor_negative, na.rm = TRUE)
    singleton_flag <- !is.na(labels) & labels == "Tumor" & is.finite(d) & d >= 0 & bc %chin% semla_removed_singletons
    coord_match <- max(xy_err, na.rm = TRUE) <= 1e-6 && max(array_row_err, na.rm = TRUE) == 0 && max(array_col_err, na.rm = TRUE) == 0
    micron_pass <- recognized_hires && is.finite(min_spacing_px) && min_spacing_px > 0 &&
      is.finite(median_spacing_px) && abs(min_spacing_px / median_spacing_px - 1) <= 0.05 &&
      is.finite(um_per_px) && um_per_px > 0 && abs(min_spacing_px * um_per_px - 100) < 1e-6
    spatial_pass <- length(d) == nrow(section) && all(is.finite(d)) && coord_match && micron_pass && unexpected_sign == 0L
    distance_flag <- rep("PASS", length(bc))
    distance_flag[is.na(labels)] <- "REGION_UNCLASSIFIED"
    distance_flag[singleton_flag] <- "TUMOR_SINGLETON_EXCLUDED_BY_SEMLA"
    unexpected_i <- ((!is.na(labels) & labels == "Tumor" & d >= 0 & !bc %chin% semla_removed_singletons) |
                       (!is.na(labels) & labels == "non-Tumor" & d < 0)) & is.finite(d)
    distance_flag[unexpected_i] <- "UNEXPECTED_SIGN_CONFLICT"
    distance_usable <- spatial_pass & is.finite(d) & !distance_flag %chin% c("TUMOR_SINGLETON_EXCLUDED_BY_SEMLA", "UNEXPECTED_SIGN_CONFLICT")

    out <- copy(section[match(bc, section$barcode)])
    out[, `:=`(
      isTumor = labels,
      signed_distance_um = d,
      distance_QC_flag = distance_flag,
      distance_metric_usable = distance_usable,
      semla_singleton_removed = bc %chin% semla_removed_singletons,
      tissue_hires_scalef = hires_sf,
      nearest_spacing_min_px = min_spacing_px,
      semla_conversion_um_per_px = um_per_px,
      hires_coord_error_px = xy_err,
      array_row_error = array_row_err,
      array_col_error = array_col_err
    )]
    out[, official_QC_flag := TRUE]
    out[, region_QC_flag := TRUE]

    px_tum <- tumor_comp
    px_non <- nontumor_comp
    reason <- character()
    if (length(semla_removed_singletons)) reason <- c(reason, paste0(length(semla_removed_singletons), " Tumor ROI spots have <=1 within-Tumor spatial neighbors; semla remove_singletons behavior retained and flagged"))
    if (tumor_comp$n_components > 1L) reason <- c(reason, paste0("Tumor ROI has ", tumor_comp$n_components, " network components; all components retained"))
    if (nontumor_comp$n_components > 1L) reason <- c(reason, paste0("non-Tumor ROI has ", nontumor_comp$n_components, " network components"))
    if (sum(is.na(labels)) > 0L) reason <- c(reason, paste0(sum(is.na(labels)), " spots have unclassified frozen region; not assigned to non-Tumor"))
    if (unexpected_sign > 0L) reason <- c(reason, paste0(unexpected_sign, " unexplained sign conflicts"))
    if (!coord_match) reason <- c(reason, "coordinate mapping mismatch")
    if (!micron_pass) reason <- c(reason, "micron conversion validation failed")
    if (!all(is.finite(d))) reason <- c(reason, paste0(sum(!is.finite(d)), " non-finite distance(s)"))
    if (!length(reason)) reason <- "No geometry or sign exception detected"
    metrics <- data.table(
      sample_id = gsm, patient_id = info$patient_id, total_spots = nrow(section), distance_valid_spots = sum(is.finite(d)),
      distance_NA_spots = sum(!is.finite(d)), negative_distance_spots = sum(d < 0, na.rm = TRUE),
      zero_distance_spots = sum(d == 0, na.rm = TRUE), positive_distance_spots = sum(d > 0, na.rm = TRUE),
      tumor_spots = sum(labels == "Tumor", na.rm = TRUE), tumor_negative_spots = sum(labels == "Tumor" & d < 0, na.rm = TRUE),
      tumor_zero_spots = sum(labels == "Tumor" & d == 0, na.rm = TRUE), tumor_positive_spots = sum(labels == "Tumor" & d > 0, na.rm = TRUE),
      non_tumor_spots = sum(labels == "non-Tumor", na.rm = TRUE), non_tumor_negative_spots = sum(labels == "non-Tumor" & d < 0, na.rm = TRUE),
      non_tumor_zero_spots = sum(labels == "non-Tumor" & d == 0, na.rm = TRUE), non_tumor_positive_spots = sum(labels == "non-Tumor" & d > 0, na.rm = TRUE),
      unclassified_region_spots = sum(is.na(labels)), disconnected_tumor_components = tumor_comp$n_components,
      largest_tumor_component_spots = tumor_comp$largest_component, disconnected_non_tumor_components = nontumor_comp$n_components,
      singleton_count = length(semla_removed_singletons), tumor_nonnegative_singleton_flags = sum(singleton_flag),
      unexplained_sign_conflicts = unexpected_sign, micron_conversion_pass = micron_pass, spatial_QC_pass = spatial_pass,
      image_info_type = as.character(image_info$type[1]), image_width_px = as.numeric(image_info$width[1]),
      image_height_px = as.numeric(image_info$height[1]), fullres_width_px = as.numeric(image_info$full_width[1]),
      fullres_height_px = as.numeric(image_info$full_height[1]), tissue_hires_scalef = hires_sf,
      nearest_spacing_min_px = min_spacing_px, nearest_spacing_median_px = median_spacing_px,
      semla_um_per_px = um_per_px, max_hires_coordinate_error_px = max(xy_err, na.rm = TRUE),
      max_array_row_error = max(array_row_err, na.rm = TRUE), max_array_col_error = max(array_col_err, na.rm = TRUE),
      signed_distance_min_um = min(d, na.rm = TRUE), signed_distance_max_um = max(d, na.rm = TRUE),
      QC_reason = paste(reason, collapse = "; ")
    )
    compact <- list(sample_id = gsm, patient_id = info$patient_id, semla_version = as.character(packageVersion("semla")),
                    coords = data.table(barcode = bc, x = staff$x, y = staff$y,
                      pxl_col_in_fullres = staff$pxl_col_in_fullres, pxl_row_in_fullres = staff$pxl_row_in_fullres,
                      image_pixel_x = out$image_pixel_x, image_pixel_y = out$image_pixel_y,
                      SpaCET_region = out$SpaCET_region, isTumor = out$isTumor,
                      signed_distance_um = out$signed_distance_um, distance_QC_flag = out$distance_QC_flag,
                      distance_metric_usable = out$distance_metric_usable),
                    network = network, tumor_component = tumor_comp, non_tumor_component = nontumor_comp,
                    semla_removed_singletons = semla_removed_singletons,
                    conversion = list(tissue_hires_scalef = hires_sf, min_nearest_pixel_spacing = min_spacing_px,
                                     um_per_px = um_per_px, image_info = image_info))
    saveRDS(compact, file.path(OUT, "07_cache", "semla_distance_objects", paste0(gsm, "_semla_distance_spatial_object.rds")), compress = "xz")
    unlink(stage_dir, recursive = TRUE, force = TRUE)
    list(status = "SUCCESS", spot = out, metrics = metrics, compact = compact)
  }, error = function(e) {
    if (!is.null(stage_dir) && dir.exists(stage_dir)) unlink(stage_dir, recursive = TRUE, force = TRUE)
    cat("SECTION_ERROR\t", gsm, "\t", conditionMessage(e), "\n", sep = "")
    failed <- copy(section)
    failed[, `:=`(signed_distance_um = NA_real_, distance_QC_flag = "DISTANCE_FAILED", distance_metric_usable = FALSE,
                  official_QC_flag = TRUE, region_QC_flag = TRUE)]
    met <- data.table(sample_id = gsm, patient_id = info$patient_id, total_spots = nrow(section), distance_valid_spots = 0L,
                      distance_NA_spots = nrow(section), negative_distance_spots = 0L, zero_distance_spots = 0L,
                      positive_distance_spots = 0L, tumor_spots = sum(section$isTumor == "Tumor", na.rm = TRUE),
                      tumor_negative_spots = 0L, tumor_zero_spots = 0L, tumor_positive_spots = 0L,
                      non_tumor_spots = sum(section$isTumor == "non-Tumor", na.rm = TRUE), non_tumor_negative_spots = 0L,
                      non_tumor_zero_spots = 0L, non_tumor_positive_spots = 0L, unclassified_region_spots = sum(is.na(section$isTumor)),
                      disconnected_tumor_components = NA_integer_, largest_tumor_component_spots = NA_integer_,
                      disconnected_non_tumor_components = NA_integer_, singleton_count = NA_integer_,
                      tumor_nonnegative_singleton_flags = NA_integer_, unexplained_sign_conflicts = NA_integer_,
                      micron_conversion_pass = FALSE, spatial_QC_pass = FALSE, image_info_type = NA_character_,
                      image_width_px = NA_real_, image_height_px = NA_real_, fullres_width_px = NA_real_, fullres_height_px = NA_real_,
                      tissue_hires_scalef = NA_real_, nearest_spacing_min_px = NA_real_, nearest_spacing_median_px = NA_real_,
                      semla_um_per_px = NA_real_, max_hires_coordinate_error_px = NA_real_, max_array_row_error = NA_real_,
                      max_array_col_error = NA_real_, signed_distance_min_um = NA_real_, signed_distance_max_um = NA_real_,
                      QC_reason = paste0("Distance computation failed: ", conditionMessage(e)))
    list(status = "FAILED", spot = failed, metrics = met, error = conditionMessage(e))
  })
  section_results[[gsm]] <- sec_result
  distance_rows[[gsm]] <- sec_result$spot
  section_models[[gsm]] <- sec_result$metrics
  cat("SECTION_END\t", gsm, "\t", sec_result$status, "\n", sep = "")
  rm(sec_result)
  invisible(gc(verbose = FALSE))
}

spots <- rbindlist(distance_rows, fill = TRUE, use.names = TRUE)
dist_qc <- rbindlist(section_models, fill = TRUE, use.names = TRUE)
if (nrow(spots) != sum(eligible$n_region_spots)) stop("Spot output count differs from frozen eligible roster")
fwrite(dist_qc, file.path(OUT, "01_tables", "FIG1F_DISTANCE_QC_SUMMARY.tsv"), sep = "\t", na = "NA")

# Save all observed spot values, including singletons, unclassified-region spots, and non-finite/missing scores.
spot_output_cols <- c("sample_id", "patient_id", "barcode", "array_row", "array_col", "image_pixel_x", "image_pixel_y",
  "SpaCET_region", "isTumor", "malignant_fraction", "signed_distance_um", "Pyruvate_metabolism_score", "Glycolysis_score",
  "TCA_score", "total_UMI", "nFeature", "official_QC_flag", "distance_QC_flag", "distance_metric_usable",
  "semla_singleton_removed", "region_QC_flag", "region_eligible", "region_exclusion_reason", "pathology_label",
  "tissue_hires_scalef", "nearest_spacing_min_px", "semla_conversion_um_per_px", "hires_coord_error_px")
for (nm in spot_output_cols) if (!nm %in% names(spots)) spots[, (nm) := NA]
spots_export <- spots[, ..spot_output_cols]
gzfile_out <- file.path(OUT, "01_tables", "FIG1F_SPOT_SIGNED_DISTANCE_METABOLISM.tsv.gz")
gzcon <- gzfile(gzfile_out, open = "wt", encoding = "UTF-8")
write.table(spots_export, file = gzcon, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
close(gzcon)

# Spatial QA maps in a single coordinate system (FIG1E cached hires-image pixel coordinates).
region_cols <- c(Tumor = "#B2182B", Interface = "#E6AB02", Stroma = "#2166AC", Unclassified = "#777777")
for (gsm in eligible_ids) {
  dt <- spots[sample_id == gsm]
  if (nrow(dt) == 0L || all(!is.finite(dt$signed_distance_um))) next
  dt[, Region_for_plot := fifelse(is.na(SpaCET_region), "Unclassified", SpaCET_region)]
  dt[, Binary_for_plot := fifelse(is.na(isTumor), "Unclassified", isTumor)]
  max_abs <- max(abs(dt$signed_distance_um), na.rm = TRUE)
  p_region <- ggplot(dt, aes(image_pixel_x, image_pixel_y, color = Region_for_plot)) +
    geom_point(size = 1.25, alpha = 0.9) + scale_color_manual(values = region_cols, drop = FALSE) +
    coord_fixed() + scale_y_reverse() + theme_void(base_size = 10) +
    labs(title = "1 | SpaCET regions", color = "SpaCET region") +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5), legend.position = "bottom",
          legend.text = element_text(size = 7), legend.title = element_text(size = 7), plot.margin = margin(3, 3, 3, 3))
  p_binary <- ggplot(dt, aes(image_pixel_x, image_pixel_y, color = Binary_for_plot)) +
    geom_point(size = 1.25, alpha = 0.9) + scale_color_manual(values = c(Tumor = "#B2182B", `non-Tumor` = "#2166AC", Unclassified = "#777777"), drop = FALSE) +
    coord_fixed() + scale_y_reverse() + theme_void(base_size = 10) +
    labs(title = "2 | Binary distance ROI", color = "Distance ROI") +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5), legend.position = "bottom",
          legend.text = element_text(size = 7), legend.title = element_text(size = 7), plot.margin = margin(3, 3, 3, 3))
  p_distance <- ggplot(dt, aes(image_pixel_x, image_pixel_y, color = signed_distance_um)) +
    geom_point(size = 1.25, alpha = 0.92) +
    scale_color_gradient2(low = "#B2182B", mid = "#F7F7F7", high = "#2166AC", midpoint = 0,
                          limits = c(-max_abs, max_abs), name = "Signed distance\n(µm)") +
    geom_point(data = dt[distance_QC_flag == "TUMOR_SINGLETON_EXCLUDED_BY_SEMLA"],
               shape = 4, color = "black", size = 2.0, stroke = 0.7) +
    coord_fixed() + scale_y_reverse() + theme_void(base_size = 10) +
    labs(title = "3 | semla signed distance", color = "Signed distance\n(µm)") +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5), legend.position = "bottom",
          legend.text = element_text(size = 7), legend.title = element_text(size = 7), plot.margin = margin(3, 3, 3, 3))
  pmap <- p_region + p_binary + p_distance + plot_layout(ncol = 3, guides = "collect") +
    plot_annotation(title = paste("Spatial distance QC —", gsm, "Patient", unique(dt$patient_id)),
                    subtitle = "Crosses mark Tumor ROI singleton spots excluded from semla distance estimation; they remain visible and flagged.")
  stem <- file.path(OUT, "02_figures", "FIG1F_DISTANCE_SPATIAL_QC", paste0(gsm, "_spatial_distance_qc"))
  ggsave(paste0(stem, ".pdf"), pmap, width = 13.2, height = 5.0, device = cairo_pdf)
  ggsave(paste0(stem, ".png"), pmap, width = 13.2, height = 5.0, dpi = 300, device = ragg::agg_png, bg = "white")
}

# Boundary contrasts: section is the within-slide unit; patient is the inferential unit.
pathway_names <- names(pathway_cols)
path_score_col <- unname(pathway_cols)
make_section_contrasts <- function(width_um) {
  rows <- list()
  for (gsm in eligible_ids) for (j in seq_along(pathway_names)) {
    dt <- spots[sample_id == gsm]
    score_col <- path_score_col[j]
    valid <- dt[distance_metric_usable == TRUE & is.finite(signed_distance_um) & is.finite(get(score_col))]
    inner <- valid[signed_distance_um >= -width_um & signed_distance_um < 0]
    outer <- valid[signed_distance_um > 0 & signed_distance_um <= width_um]
    ni_pos <- uniqueN(inner[, .(image_pixel_x, image_pixel_y)])
    no_pos <- uniqueN(outer[, .(image_pixel_x, image_pixel_y)])
    reasons <- character()
    if (nrow(inner) < 20L) reasons <- c(reasons, "INNER_LT20_VALID_SCORE_SPOTS")
    if (nrow(outer) < 20L) reasons <- c(reasons, "OUTER_LT20_VALID_SCORE_SPOTS")
    if (ni_pos < 2L) reasons <- c(reasons, "INNER_LT2_DISTINCT_SPATIAL_POSITIONS")
    if (no_pos < 2L) reasons <- c(reasons, "OUTER_LT2_DISTINCT_SPATIAL_POSITIONS")
    eligible_pair <- length(reasons) == 0L
    inner_median <- if (nrow(inner)) median(inner[[score_col]], na.rm = TRUE) else NA_real_
    outer_median <- if (nrow(outer)) median(outer[[score_col]], na.rm = TRUE) else NA_real_
    umi_in <- inner[is.finite(total_UMI), log1p(total_UMI)]
    umi_out <- outer[is.finite(total_UMI), log1p(total_UMI)]
    rows[[length(rows) + 1L]] <- data.table(
      sample_id = gsm, patient_id = unique(dt$patient_id), pathway = pathway_names[j], pathway_score_column = score_col,
      window_um = width_um, n_inner = nrow(inner), n_outer = nrow(outer), n_inner_positions = ni_pos,
      n_outer_positions = no_pos, inner_median = inner_median, outer_median = outer_median,
      delta_inner_minus_outer = if (eligible_pair) inner_median - outer_median else NA_real_,
      n_inner_umi = sum(is.finite(inner$total_UMI)), n_outer_umi = sum(is.finite(outer$total_UMI)),
      median_log1p_UMI_inner = if (length(umi_in)) median(umi_in) else NA_real_,
      median_log1p_UMI_outer = if (length(umi_out)) median(umi_out) else NA_real_,
      delta_median_log1p_UMI_inner_minus_outer = if (length(umi_in) && length(umi_out)) median(umi_in) - median(umi_out) else NA_real_,
      section_pair_eligible = eligible_pair,
      ineligible_reason = if (eligible_pair) "" else paste(reasons, collapse = ";")
    )
  }
  rbindlist(rows, fill = TRUE)
}
contrasts_300 <- make_section_contrasts(300)
contrasts_500 <- make_section_contrasts(500)
section_contrasts <- rbind(contrasts_300, contrasts_500, use.names = TRUE)
fwrite(section_contrasts, file.path(OUT, "01_tables", "FIG1F_SECTION_BOUNDARY_CONTRASTS.tsv"), sep = "\t", na = "NA")

patient_contrasts <- section_contrasts[section_pair_eligible == TRUE,
  .(patient_delta = median(delta_inner_minus_outer), n_eligible_sections = .N,
    section_ids = paste(sample_id, collapse = ";"), section_deltas = paste(sprintf("%s=%.8g", sample_id, delta_inner_minus_outer), collapse = ";"),
    section_direction_discordant = any(delta_inner_minus_outer > 0) && any(delta_inner_minus_outer < 0),
    section_positive_n = sum(delta_inner_minus_outer > 0), section_negative_n = sum(delta_inner_minus_outer < 0),
    section_zero_n = sum(delta_inner_minus_outer == 0)), by = .(patient_id, pathway, window_um)]
patient_contrasts[, direction := fcase(patient_delta > 0, "positive", patient_delta < 0, "negative", default = "zero")]
setorder(patient_contrasts, window_um, pathway, patient_id)
fwrite(patient_contrasts, file.path(OUT, "01_tables", "FIG1F_PATIENT_BOUNDARY_CONTRASTS.tsv"), sep = "\t", na = "NA")

patient_summary <- list()
for (w in c(300, 500)) for (pathway in pathway_names) {
  pathway_i <- pathway
  pp <- patient_contrasts[patient_contrasts$window_um == w & patient_contrasts$pathway == pathway_i]
  delta <- pp$patient_delta[is.finite(pp$patient_delta)]
  n <- length(delta)
  med <- if (n) median(delta) else NA_real_
  set.seed(20261023)
  boot <- if (n) replicate(10000L, median(sample(delta, size = n, replace = TRUE))) else numeric()
  ci <- if (length(boot)) as.numeric(quantile(boot, c(0.025, 0.975), names = FALSE, type = 6)) else c(NA_real_, NA_real_)
  p <- if (n >= 6L) tryCatch(stats::wilcox.test(delta, mu = 0, alternative = "two.sided", exact = FALSE)$p.value,
                             error = function(e) NA_real_) else NA_real_
  patient_summary[[length(patient_summary) + 1L]] <- data.table(
    pathway = pathway, window_um = w, n_eligible_patients = n, positive_n = sum(delta > 0), negative_n = sum(delta < 0),
    zero_n = sum(delta == 0), positive_fraction = if (n) sum(delta > 0) / n else NA_real_,
    median_patient_delta = med, bootstrap_95ci_lower = ci[1], bootstrap_95ci_upper = ci[2],
    wilcoxon_signed_rank_p = p, p_value_interpretation = if (n >= 6L) "patient-level two-sided signed-rank" else "not tested: fewer than 6 patients",
    bootstrap_replicates = 10000L, bootstrap_seed = 20261023L
  )
}
patient_summary <- rbindlist(patient_summary, fill = TRUE)
control_p <- patient_summary[pathway != "Pyruvate metabolism" & window_um == 300, wilcoxon_signed_rank_p]
control_adj <- if (length(control_p) == 2L && all(is.finite(control_p))) p.adjust(control_p, method = "holm") else rep(NA_real_, 2L)
patient_summary[pathway != "Pyruvate metabolism" & window_um == 300, wilcoxon_holm_p := control_adj]
patient_summary[pathway == "Pyruvate metabolism" | window_um != 300, wilcoxon_holm_p := NA_real_]
primary_analysis <- patient_summary[pathway == "Pyruvate metabolism" & window_um == 300]
secondary <- patient_summary[pathway != "Pyruvate metabolism" & window_um == 300]
fwrite(primary_analysis, file.path(OUT, "01_tables", "FIG1F_PRIMARY_PATIENT_ANALYSIS.tsv"), sep = "\t", na = "NA")
fwrite(secondary, file.path(OUT, "01_tables", "FIG1F_SECONDARY_COMPARISONS.tsv"), sep = "\t", na = "NA")

sens <- merge(patient_contrasts[window_um == 300, .(patient_id, pathway, delta_300 = patient_delta, sections_300 = n_eligible_sections)],
              patient_contrasts[window_um == 500, .(patient_id, pathway, delta_500 = patient_delta, sections_500 = n_eligible_sections)],
              by = c("patient_id", "pathway"), all = TRUE)
sens[, `:=`(
  direction_300 = fcase(delta_300 > 0, "positive", delta_300 < 0, "negative", is.finite(delta_300), "zero", default = "not_eligible"),
  direction_500 = fcase(delta_500 > 0, "positive", delta_500 < 0, "negative", is.finite(delta_500), "zero", default = "not_eligible"),
  direction_stable = is.finite(delta_300) & is.finite(delta_500) & sign(delta_300) == sign(delta_500)
)]
sens[, record_type := "PATIENT"]
sens_summary <- sens[, .(record_type = "SUMMARY", patient_id = "ALL", delta_300 = NA_real_, delta_500 = NA_real_,
  sections_300 = NA_integer_, sections_500 = NA_integer_, direction_300 = NA_character_, direction_500 = NA_character_,
  direction_stable = NA, n_eligible_300 = sum(is.finite(delta_300)), n_eligible_500 = sum(is.finite(delta_500)),
  direction_concordant_n = sum(direction_stable, na.rm = TRUE), direction_concordant_fraction = if (sum(is.finite(delta_300) & is.finite(delta_500)))
    sum(direction_stable, na.rm = TRUE) / sum(is.finite(delta_300) & is.finite(delta_500)) else NA_real_), by = pathway]
sens[, `:=`(n_eligible_300 = NA_integer_, n_eligible_500 = NA_integer_, direction_concordant_n = NA_integer_, direction_concordant_fraction = NA_real_)]
sens_out <- rbind(sens, sens_summary, fill = TRUE)
fwrite(sens_out, file.path(OUT, "01_tables", "FIG1F_WINDOW_SENSITIVITY.tsv"), sep = "\t", na = "NA")

# Distance bins: left-closed/right-open 100-µm bins on [-600,600), with exact zeros reported separately.
breaks <- seq(-600, 600, by = 100)
bin_labels <- paste0("[", breaks[-length(breaks)], ",", breaks[-1], ")")
bin_mids <- (breaks[-length(breaks)] + breaks[-1]) / 2
section_bins <- list()
for (gsm in eligible_ids) {
  dt0 <- spots[sample_id == gsm]
  for (j in seq_along(pathway_names)) {
    score_col <- path_score_col[j]
    d <- dt0[distance_metric_usable == TRUE & is.finite(signed_distance_um) & signed_distance_um >= -600 & signed_distance_um < 600 &
             signed_distance_um != 0 & is.finite(get(score_col))]
    d[, bin_index := findInterval(signed_distance_um, breaks, rightmost.closed = FALSE, all.inside = FALSE)]
    d[, bin_index := fifelse(bin_index == 13L, NA_integer_, bin_index)]
    d <- d[!is.na(bin_index) & bin_index >= 1L & bin_index <= 12L]
    if (nrow(d)) {
      bs <- d[, .(n_spots = .N, median_score = median(get(score_col)), q1_score = quantile(get(score_col), .25, names = FALSE),
                  q3_score = quantile(get(score_col), .75, names = FALSE),
                  median_UMI = if (any(is.finite(total_UMI))) median(total_UMI[is.finite(total_UMI)]) else NA_real_),
              by = .(sample_id, patient_id, bin_index)]
      bs[, `:=`(pathway = pathway_names[j], bin_label = bin_labels[bin_index], bin_mid_um = bin_mids[bin_index],
                bin_reliability = fifelse(n_spots >= 10L, "RELIABLE_N_GE10", "LOW_BIN_COVERAGE"))]
      center <- dt0[distance_metric_usable == TRUE & is.finite(signed_distance_um) & signed_distance_um >= -600 & signed_distance_um < 600 &
                    is.finite(get(score_col)), median(get(score_col))]
      bs[, `:=`(slide_center_score = center, median_centered_score = median_score - center,
                q1_centered_score = q1_score - center, q3_centered_score = q3_score - center)]
      section_bins[[length(section_bins) + 1L]] <- bs
    }
  }
}
section_bins <- rbindlist(section_bins, fill = TRUE)
zero_bins <- spots[distance_metric_usable == TRUE & signed_distance_um == 0,
  .(patient_id = first(patient_id), n_spots = .N), by = "sample_id"]
if (nrow(zero_bins)) {
  zero_bins[, `:=`(pathway = "ALL_PATHWAYS_BOUNDARY_ZERO", bin_label = "DISTANCE_EXACTLY_ZERO", bin_index = NA_integer_,
                   bin_mid_um = 0, median_score = NA_real_, q1_score = NA_real_, q3_score = NA_real_, median_UMI = NA_real_,
                   bin_reliability = "SEPARATELY_REPORTED", slide_center_score = NA_real_, median_centered_score = NA_real_,
                   q1_centered_score = NA_real_, q3_centered_score = NA_real_)]
  section_bins <- rbind(section_bins, zero_bins, fill = TRUE)
}
fwrite(section_bins, file.path(OUT, "01_tables", "FIG1F_SECTION_DISTANCE_BIN_SUMMARY.tsv"), sep = "\t", na = "NA")

patient_bins <- section_bins[pathway %chin% pathway_names & bin_reliability == "RELIABLE_N_GE10",
  .(patient_median_raw_score = median(median_score), patient_median_centered_score = median(median_centered_score),
    patient_q1_raw_across_sections = median(q1_score), patient_q3_raw_across_sections = median(q3_score),
    n_sections = uniqueN(sample_id), section_ids = paste(unique(sample_id), collapse = ";"), n_spots_sum = sum(n_spots)),
  by = .(patient_id, pathway, bin_index, bin_label, bin_mid_um)]
setorder(patient_bins, pathway, patient_id, bin_index)
patient_bins[, `:=`(segment_id = cumsum(c(TRUE, diff(bin_index) != 1L))), by = .(patient_id, pathway)]
patient_bins[, segment_n := .N, by = .(patient_id, pathway, segment_id)]
overall_bins <- patient_bins[, .(n_patients = uniqueN(patient_id), median_patient_centered_score = median(patient_median_centered_score),
  q1_patient_centered_score = quantile(patient_median_centered_score, .25, names = FALSE),
  q3_patient_centered_score = quantile(patient_median_centered_score, .75, names = FALSE),
  median_patient_raw_score = median(patient_median_raw_score)), by = .(pathway, bin_index, bin_label, bin_mid_um)]
setorder(overall_bins, pathway, bin_index)
overall_bins[, segment_id := cumsum(c(TRUE, diff(bin_index) != 1L)), by = pathway]
overall_bins[, segment_n := .N, by = .(pathway, segment_id)]
patient_bin_export <- merge(patient_bins, overall_bins, by = c("pathway", "bin_index", "bin_label", "bin_mid_um"), all.x = TRUE,
                            suffixes = c("_patient", "_overall"))
fwrite(patient_bin_export, file.path(OUT, "01_tables", "FIG1F_PATIENT_DISTANCE_BIN_SUMMARY.tsv"), sep = "\t", na = "NA")

# UMI depth QA: section-level Spearman correlations are descriptive only; patient summaries collapse repeated sections.
umi_rows <- list()
for (gsm in eligible_ids) for (j in seq_along(pathway_names)) {
  dt <- spots[sample_id == gsm & distance_metric_usable == TRUE & is.finite(total_UMI) & total_UMI >= 0 & is.finite(get(path_score_col[j]))]
  corv <- if (nrow(dt) >= 3L && uniqueN(dt$total_UMI) > 1L && uniqueN(dt[[path_score_col[j]]]) > 1L)
    suppressWarnings(cor(dt[[path_score_col[j]]], log1p(dt$total_UMI), method = "spearman")) else NA_real_
  umi_rows[[length(umi_rows) + 1L]] <- data.table(record_type = "SECTION_SCORE_UMI_SPEARMAN", sample_id = gsm,
    patient_id = unique(spots[sample_id == gsm, patient_id]), pathway = pathway_names[j], n_spots = nrow(dt),
    spearman_rho = corv, delta_median_log1p_UMI_inner_minus_outer = NA_real_,
    n_inner_umi = NA_integer_, n_outer_umi = NA_integer_, UMI_depth_direction = NA_character_)
}
umi_window <- contrasts_300[, .(record_type = "SECTION_WINDOW_UMI", sample_id, patient_id, pathway, n_spots = n_inner + n_outer,
  spearman_rho = NA_real_, delta_median_log1p_UMI_inner_minus_outer,
  n_inner_umi, n_outer_umi, UMI_depth_direction = NA_character_)]
for (i in seq_len(nrow(umi_window))) {
  z <- contrasts_300[sample_id == umi_window$sample_id[i] & pathway == umi_window$pathway[i]]
  umi_window$UMI_depth_direction[i] <- fcase(z$delta_median_log1p_UMI_inner_minus_outer > 0, "higher_inner",
    z$delta_median_log1p_UMI_inner_minus_outer < 0, "higher_outer", is.finite(z$delta_median_log1p_UMI_inner_minus_outer), "equal", default = "not_available")
}
umi_summary <- rbindlist(umi_rows, fill = TRUE)
umi_summary <- rbind(umi_summary, umi_window, fill = TRUE)
patient_rho <- umi_summary[record_type == "SECTION_SCORE_UMI_SPEARMAN",
  .(record_type = "PATIENT_MEDIAN_SECTION_SPEARMAN", sample_id = "PATIENT_COLLAPSED",
    n_spots = sum(n_spots), spearman_rho = median(spearman_rho, na.rm = TRUE),
    delta_median_log1p_UMI_inner_minus_outer = NA_real_, n_inner_umi = NA_integer_, n_outer_umi = NA_integer_, UMI_depth_direction = NA_character_),
  by = .(patient_id, pathway)]
patient_rho[!is.finite(spearman_rho), spearman_rho := NA_real_]
umi_summary <- rbind(umi_summary, patient_rho, fill = TRUE)
fwrite(umi_summary, file.path(OUT, "01_tables", "FIG1F_UMI_DEPTH_QA.tsv"), sep = "\t", na = "NA")

# GAM curves are fit within each slide and only over observed +/-600-µm support.
curve_predictions <- list()
curve_observations <- list()
gam_records <- list()
for (gsm in eligible_ids) for (j in seq_along(pathway_names)) {
  score_col <- path_score_col[j]
  dt_all <- spots[sample_id == gsm & is.finite(signed_distance_um) & is.finite(get(score_col))]
  curve_observations[[length(curve_observations) + 1L]] <- dt_all[, .(sample_id = gsm, patient_id, pathway = pathway_names[j],
    signed_distance_um, score = get(score_col), distance_QC_flag, distance_metric_usable)]
  fitdt <- dt_all[distance_metric_usable == TRUE & signed_distance_um >= -600 & signed_distance_um <= 600]
  n_unique <- uniqueN(fitdt$signed_distance_um)
  model_status <- "FIT"
  if (nrow(fitdt) < 20L || n_unique < 5L) {
    model_status <- "NOT_FIT_INSUFFICIENT_SPOTS_OR_DISTANCE_SUPPORT"
    gam_records[[length(gam_records) + 1L]] <- data.table(sample_id = gsm, patient_id = unique(dt_all$patient_id), pathway = pathway_names[j],
      n_spots_fit = nrow(fitdt), n_unique_distance = n_unique, k = NA_integer_, fit_status = model_status,
      observed_min_um = if (nrow(fitdt)) min(fitdt$signed_distance_um) else NA_real_,
      observed_max_um = if (nrow(fitdt)) max(fitdt$signed_distance_um) else NA_real_, deviance_explained = NA_real_)
    next
  }
  k <- min(5L, n_unique - 1L)
  fitdt[, score := get(score_col)]
  fit <- tryCatch(mgcv::gam(score ~ s(signed_distance_um, bs = "cs", k = k), data = fitdt, method = "REML"),
                  error = function(e) e)
  if (inherits(fit, "error")) {
    model_status <- paste0("GAM_FAILED: ", conditionMessage(fit))
    gam_records[[length(gam_records) + 1L]] <- data.table(sample_id = gsm, patient_id = unique(dt_all$patient_id), pathway = pathway_names[j],
      n_spots_fit = nrow(fitdt), n_unique_distance = n_unique, k = k, fit_status = model_status,
      observed_min_um = min(fitdt$signed_distance_um), observed_max_um = max(fitdt$signed_distance_um), deviance_explained = NA_real_)
    next
  }
  xs <- seq(min(fitdt$signed_distance_um), max(fitdt$signed_distance_um), length.out = 140L)
  pred <- predict(fit, newdata = data.frame(signed_distance_um = xs), se.fit = TRUE)
  curve_predictions[[length(curve_predictions) + 1L]] <- data.table(sample_id = gsm, patient_id = unique(dt_all$patient_id),
    pathway = pathway_names[j], signed_distance_um = xs, fitted = as.numeric(pred$fit),
    lower_95 = as.numeric(pred$fit - 1.96 * pred$se.fit), upper_95 = as.numeric(pred$fit + 1.96 * pred$se.fit))
  gam_records[[length(gam_records) + 1L]] <- data.table(sample_id = gsm, patient_id = unique(dt_all$patient_id), pathway = pathway_names[j],
    n_spots_fit = nrow(fitdt), n_unique_distance = n_unique, k = k, fit_status = model_status,
    observed_min_um = min(fitdt$signed_distance_um), observed_max_um = max(fitdt$signed_distance_um),
    deviance_explained = summary(fit)$dev.expl)
}
curve_predictions <- rbindlist(curve_predictions, fill = TRUE)
curve_observations <- rbindlist(curve_observations, fill = TRUE)
gam_records <- rbindlist(gam_records, fill = TRUE)
fwrite(gam_records, file.path(OUT, "01_tables", "FIG1F_SECTION_GAM_MODEL_QA.tsv"), sep = "\t", na = "NA")

pathway_display <- c("Pyruvate metabolism" = "Pyruvate metabolism", "Glycolysis / Gluconeogenesis" = "Glycolysis / gluconeogenesis",
                     "Citrate cycle (TCA cycle)" = "TCA cycle")
for (gsm in eligible_ids) {
  pred <- curve_predictions[sample_id == gsm]
  obs <- curve_observations[sample_id == gsm]
  if (!nrow(pred)) next
  pred[, pathway_label := pathway_display[pathway]]
  obs[, pathway_label := pathway_display[pathway]]
  p <- ggplot() +
    geom_point(data = obs[distance_metric_usable == TRUE], aes(signed_distance_um, score), color = "grey60", alpha = 0.23, size = 0.55) +
    geom_point(data = obs[distance_QC_flag == "TUMOR_SINGLETON_EXCLUDED_BY_SEMLA"],
               aes(signed_distance_um, score), shape = 4, color = "#D55E00", size = 1.4, stroke = 0.5) +
    geom_ribbon(data = pred, aes(signed_distance_um, ymin = lower_95, ymax = upper_95), fill = "#77AADD", alpha = 0.22) +
    geom_line(data = pred, aes(signed_distance_um, fitted), color = "#245A83", linewidth = 0.75) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45, color = "black") +
    facet_wrap(~pathway_label, ncol = 1, scales = "free_y") +
    coord_cartesian(xlim = c(-600, 600)) +
    scale_x_continuous(breaks = seq(-600, 600, 200)) +
    labs(title = paste("Boundary distance curves —", gsm, "Patient", unique(obs$patient_id)),
      subtitle = "Blue: GAM; gray: spots; orange ×: Tumor singletons excluded from semla distance.",
      x = "Signed distance to Tumor boundary (µm; Tumor < 0; non-Tumor > 0)", y = "Frozen FIG1E pathway score") +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
                                    plot.title = element_text(face = "bold", size = 11))
  stem <- file.path(OUT, "02_figures", "FIG1F_SECTION_CURVES", paste0(gsm, "_three_pathway_distance_curves"))
  ggsave(paste0(stem, ".pdf"), p, width = 8, height = 8.2, device = cairo_pdf)
  ggsave(paste0(stem, ".png"), p, width = 8, height = 8.2, dpi = 300, device = ragg::agg_png, bg = "white")
}

# F1/F3 patient-equal binned curves; no pooled-spot fit and no line bridge over uncovered bins.
make_patient_curve <- function(pathways, title, main_pathway = NULL) {
  pp <- patient_bins[pathway %chin% pathways]
  oo <- overall_bins[pathway %chin% pathways]
  if (!nrow(pp) || !nrow(oo)) return(ggplot() + theme_void() + labs(title = paste(title, "— no reliable bins")))
  pp[, pathway_label := pathway_display[pathway]]
  oo[, pathway_label := pathway_display[pathway]]
  curve_oo <- copy(oo[n_patients >= 3L])
  if (nrow(curve_oo)) {
    setorder(curve_oo, pathway, bin_index)
    curve_oo[, segment_id_curve := cumsum(c(TRUE, diff(bin_index) != 1L)), by = pathway]
    curve_oo[, segment_n_curve := .N, by = .(pathway, segment_id_curve)]
    curve_oo <- curve_oo[segment_n_curve >= 2L]
  }
  patient_lines <- pp[segment_n >= 2L]
  ptop <- ggplot() +
    geom_ribbon(data = curve_oo, aes(bin_mid_um, ymin = q1_patient_centered_score, ymax = q3_patient_centered_score,
                               group = interaction(pathway, segment_id_curve)), fill = "#8DB7D5", alpha = 0.25) +
    geom_line(data = patient_lines, aes(bin_mid_um, patient_median_centered_score,
                             group = interaction(patient_id, pathway, segment_id)), color = "#7A8793", alpha = 0.55, linewidth = 0.42) +
    geom_line(data = curve_oo, aes(bin_mid_um, median_patient_centered_score, group = interaction(pathway, segment_id_curve)),
              color = "#213C5A", linewidth = 1.0) +
    geom_point(data = oo, aes(bin_mid_um, median_patient_centered_score), color = "#213C5A", size = 1.15) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.45) +
    geom_text(data = oo, aes(bin_mid_um, median_patient_centered_score, label = paste0("n=", n_patients)),
              vjust = -0.9, size = 2.4, color = "#213C5A", check_overlap = TRUE) +
    facet_wrap(~pathway_label, ncol = 1, scales = "free_y") +
    scale_x_continuous(breaks = breaks, limits = c(-600, 600), expand = expansion(mult = c(0, 0))) +
    labs(title = title, subtitle = "Thin gray: individual patients; points show n. Navy line/IQR only across adjacent bins with ≥3 patients each.",
         x = "Signed distance to Tumor boundary (µm)", y = "Slide-centered FIG1E score") +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
                                    plot.title = element_text(face = "bold"), legend.position = "none")
  cov <- ggplot(oo, aes(bin_mid_um, n_patients)) + geom_col(fill = "#7996AE", width = 82) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.4) +
    facet_wrap(~pathway_label, ncol = 1) + scale_x_continuous(breaks = breaks, limits = c(-600, 600), expand = expansion(mult = c(0, 0))) +
    labs(x = "Distance bin midpoint (µm)", y = "Patients") +
    theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), strip.text = element_blank(),
                                    axis.title.x = element_text(size = 8), axis.title.y = element_text(size = 8))
  ptop / cov + plot_layout(heights = c(4, 1))
}

p_f1 <- make_patient_curve("Pyruvate metabolism", "F1. Pyruvate metabolism across the Tumor boundary")
ggsave(file.path(OUT, "02_figures", "Fig1F_Pyruvate_Boundary_Distance.pdf"), p_f1, width = 8.6, height = 7.3, device = cairo_pdf)
ggsave(file.path(OUT, "02_figures", "Fig1F_Pyruvate_Boundary_Distance.png"), p_f1, width = 8.6, height = 7.3, dpi = 300, device = ragg::agg_png, bg = "white")
p_f3 <- make_patient_curve(c("Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)"), "F3. Glycolysis and TCA boundary patterns")
ggsave(file.path(OUT, "02_figures", "Fig1F_Glycolysis_TCA_Boundary.pdf"), p_f3, width = 8.6, height = 10, device = cairo_pdf)
ggsave(file.path(OUT, "02_figures", "Fig1F_Glycolysis_TCA_Boundary.png"), p_f3, width = 8.6, height = 10, dpi = 300, device = ragg::agg_png, bg = "white")

pa <- primary_analysis[1]
primary_patients <- patient_contrasts[window_um == 300 & pathway == "Pyruvate metabolism"]
primary_patients[, patient_label := as.character(patient_id)]
patient_levels <- primary_patients[order(patient_delta), patient_label]
primary_patients[, patient_label := factor(patient_label, levels = c(patient_levels, "Patient median"))]
overall_plot <- data.table(patient_label = factor("Patient median", levels = c(patient_levels, "Patient median")),
  median = pa$median_patient_delta, lower = pa$bootstrap_95ci_lower, upper = pa$bootstrap_95ci_upper)
subtitle_f2 <- sprintf("N=%d patients; positive=%d/%d; median delta=%.4g (bootstrap 95%% CI %.4g to %.4g); signed-rank P=%s",
  pa$n_eligible_patients, pa$positive_n, pa$n_eligible_patients, pa$median_patient_delta,
  pa$bootstrap_95ci_lower, pa$bootstrap_95ci_upper,
  ifelse(is.finite(pa$wilcoxon_signed_rank_p), format.pval(pa$wilcoxon_signed_rank_p, digits = 3), "not tested (<6 patients)"))
p_f2 <- ggplot(primary_patients, aes(x = patient_delta, y = patient_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.45) +
  geom_point(size = 2.3, color = "#245A83") +
  geom_segment(data = overall_plot, aes(x = lower, xend = upper, y = patient_label, yend = patient_label),
               inherit.aes = FALSE, linewidth = 1.4, color = "#B2182B") +
  geom_point(data = overall_plot, aes(x = median, y = patient_label), inherit.aes = FALSE, size = 2.7, color = "#B2182B") +
  labs(title = "F2. Patient-level boundary contrast — Pyruvate metabolism", subtitle = subtitle_f2,
       x = "Inner (−300 to <0 µm) minus outer (>0 to +300 µm) median score", y = "Patient") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))
ggsave(file.path(OUT, "02_figures", "Fig1F_Patient_Boundary_Contrast.pdf"), p_f2, width = 8.5, height = 5.6, device = cairo_pdf)
ggsave(file.path(OUT, "02_figures", "Fig1F_Patient_Boundary_Contrast.png"), p_f2, width = 8.5, height = 5.6, dpi = 300, device = ragg::agg_png, bg = "white")

# Existing FIG1E comparison is read-only and deliberately reported as a different estimand.
fig1e_primary_path <- file.path(FIG1E, "02_tables", "FIG1E_PYRUVATE_PRIMARY_ANALYSIS.tsv")
fig1e_patient_path <- file.path(FIG1E, "02_tables", "FIG1E_PATIENT_PAIRED_CONTRASTS.tsv")
fig1e_primary <- fread(fig1e_primary_path)
fig1e_pat <- fread(fig1e_patient_path)
fig1e_row <- fig1e_primary[comparison == "Pyruvate_Tumor_vs_Stroma"]
f1f_primary_pat <- patient_contrasts[window_um == 300 & pathway == "Pyruvate metabolism"]
direction_compare <- merge(fig1e_pat[comparison == "Pyruvate_Tumor_vs_Stroma", .(patient_id = as.character(patient_id), fig1e_delta = patient_delta)],
                           f1f_primary_pat[, .(patient_id = as.character(patient_id), fig1f_delta = patient_delta)],
                           by = "patient_id", all = FALSE)
n_same_direction <- sum(sign(direction_compare$fig1e_delta) == sign(direction_compare$fig1f_delta), na.rm = TRUE)
compare_text <- sprintf("FIG1E Tumor−Stroma had %d/%d positive patients (median %.5g; 95%% bootstrap CI %.5g to %.5g; P=%.5g). FIG1F inner-boundary−outer-boundary has %d/%d positive patients (median %.5g; 95%% patient bootstrap CI %.5g to %.5g; P=%s). Patient-level sign agreement among %d matched patients: %d/%d. The estimands differ: a full-region Tumor-vs-Stroma contrast is not the same as a local signed-distance ±300-µm contrast.",
  fig1e_row$positive_n, fig1e_row$n_patients, fig1e_row$median_patient_delta,
  fig1e_row$bootstrap_95ci_lower, fig1e_row$bootstrap_95ci_upper, fig1e_row$wilcoxon_signed_rank_p,
  pa$positive_n, pa$n_eligible_patients, pa$median_patient_delta, pa$bootstrap_95ci_lower, pa$bootstrap_95ci_upper,
  ifelse(is.finite(pa$wilcoxon_signed_rank_p), format.pval(pa$wilcoxon_signed_rank_p, digits = 3), "not tested"),
  nrow(direction_compare), n_same_direction, nrow(direction_compare))

# Metric validity / support and status.
n_valid_sections <- sum(dist_qc$spatial_QC_pass %in% TRUE)
n_computed_sections <- sum(dist_qc$distance_valid_spots > 0)
n_primary_patients <- pa$n_eligible_patients
fundamental_fail <- any(concordance$status == "FAIL") || any(!dist_qc$micron_conversion_pass %in% TRUE) ||
  any(dist_qc$unexplained_sign_conflicts > 0, na.rm = TRUE)
status <- if (fundamental_fail) "BLOCKED" else if (n_valid_sections < 15L || n_primary_patients < 6L || any(dist_qc$singleton_count > 0, na.rm = TRUE) ||
  any(grepl("LOW_BIN_COVERAGE", section_bins$bin_reliability, fixed = TRUE))) "CONDITIONAL_PASS" else "PASS"

summary_line <- sprintf("Primary: %d patient(s), %d positive; median inner−outer=%.6g; 95%% patient-bootstrap CI %.6g to %.6g; two-sided patient-level signed-rank P=%s.",
  pa$n_eligible_patients, pa$positive_n, pa$median_patient_delta, pa$bootstrap_95ci_lower, pa$bootstrap_95ci_upper,
  ifelse(is.finite(pa$wilcoxon_signed_rank_p), format.pval(pa$wilcoxon_signed_rank_p, digits = 4), "not tested (<6 patients)"))
ctrl_text <- paste(vapply(seq_len(nrow(secondary)), function(i) sprintf("%s: N=%d, positive=%d, median delta=%.6g, 95%% CI %.6g to %.6g, raw P=%s, Holm P=%s",
  secondary$pathway[i], secondary$n_eligible_patients[i], secondary$positive_n[i], secondary$median_patient_delta[i],
  secondary$bootstrap_95ci_lower[i], secondary$bootstrap_95ci_upper[i],
  ifelse(is.finite(secondary$wilcoxon_signed_rank_p[i]), format.pval(secondary$wilcoxon_signed_rank_p[i], digits = 4), "not tested"),
  ifelse(is.finite(secondary$wilcoxon_holm_p[i]), format.pval(secondary$wilcoxon_holm_p[i], digits = 4), "NA")), character(1)), collapse = "\n")
rho_overview <- umi_summary[record_type == "PATIENT_MEDIAN_SECTION_SPEARMAN",
  .(median_patient_rho = median(spearman_rho, na.rm = TRUE), n_patients = uniqueN(patient_id)), by = pathway]
rho_text <- paste(vapply(seq_len(nrow(rho_overview)), function(i) sprintf("%s: median of patient-collapsed section Spearman rho=%.4f across %d patients",
  rho_overview$pathway[i], rho_overview$median_patient_rho[i], rho_overview$n_patients[i]), character(1)), collapse = "\n")
n300 <- section_contrasts[window_um == 300 & pathway == "Pyruvate metabolism" & section_pair_eligible == TRUE, .N]
n500 <- section_contrasts[window_um == 500 & pathway == "Pyruvate metabolism" & section_pair_eligible == TRUE, .N]
positive_500 <- patient_summary[pathway == "Pyruvate metabolism" & window_um == 500]
curve_support <- overall_bins[pathway == "Pyruvate metabolism",
  .(bins = .N, min_patient_coverage = min(n_patients), max_patient_coverage = max(n_patients),
    bins_with_n_ge3 = sum(n_patients >= 3L))]
missing_curve_bins <- setdiff(bin_labels, overall_bins[pathway == "Pyruvate metabolism", bin_label])
missing_curve_bins_text <- if (length(missing_curve_bins)) paste(missing_curve_bins, collapse = ";") else "NONE"
incomplete_score_text <- if (nrow(score_audit)) paste0("- Incomplete pathway-score rows: ", nrow(score_audit),
  "; retained with NA and not imputed. See `FIG1F_INCOMPLETE_SCORE_SPOTS.tsv` (including barcode, sample, region label, and UMI count).") else
  "- All frozen in-tissue spots had finite scores for all three pathways."

findings <- c(
  "# FIG1F scientific findings",
  "",
  paste0("**Status: `", status, "`**"),
  "",
  sprintf("- Frozen cohort roster: %d sections / %d patients; official sample-QC plus region-QC primary set: %d sections / %d patients / %d in-tissue spots.",
          nrow(roster), uniqueN(roster$patient_id), nrow(eligible), uniqueN(eligible$patient_id), nrow(spots)),
  sprintf("- semla signed distances successfully computed for %d/%d eligible sections; %d/%d passed distance, sign, coordinate, and micron-conversion QC.", n_computed_sections, 15L, n_valid_sections, 15L),
  paste0("- Main ±300-µm analysis eligibility: ", n300, " section-level pairs and ", pa$n_eligible_patients, " patient-level contrasts."),
  paste0("- ", summary_line),
  "- Zero-distance spots were retained and reported but excluded from the paired inner-versus-outer comparison by design.",
  paste0("- ±500-µm sensitivity: ", n500, " eligible Pyruvate section-pairs; ", positive_500$positive_n, "/", positive_500$n_eligible_patients,
         " patients positive; patient median delta=", signif(positive_500$median_patient_delta, 5), "."),
  paste0("- Patient-equal 100-µm distance bins: ", curve_support$bins, "/", length(bin_labels), " pre-specified bins had data; patient coverage ranged from ",
         curve_support$min_patient_coverage, " to ", curve_support$max_patient_coverage, " per observed bin, with ", curve_support$bins_with_n_ge3,
         " bins meeting n≥3. Unobserved bin(s): ", missing_curve_bins_text, "; no line or ribbon is bridged across a missing interval."),
  incomplete_score_text,
  paste0("- UMI association: ", rho_text),
  paste0("- FIG1E directional context: ", compare_text),
  "- Interpretation is limited to spatial organization of frozen transcriptomic pathway scores in this Visium cohort. It does not directly measure Kpy modification, pyruvate concentration, or metabolic flux.",
  ""
)
writeLines(findings, file.path(OUT, "00_admin", "FIG1F_SCIENTIFIC_FINDINGS.md"), useBytes = TRUE)

method_transfer <- c(
  "# FIG1F method transfer from the H3K18la LUAD template",
  "",
  "## Template source checked",
  "The method template is Shen et al., *Integrated multi-omics analyses identified the H3K18la-based spatiotemporal characteristics and risk-stratified treatment strategy in lung adenocarcinoma*, Cancer Letters (2026), DOI [10.1016/j.canlet.2025.218158](https://doi.org/10.1016/j.canlet.2025.218158). The corresponding author code was inspected at [LUAD_KlaSig_Code / Code / Spatial data analyses / 04-semla](https://github.com/A-Oncol/LUAD_KlaSig_Code/tree/main/Code/Spatial%20data%20analyses/04-semla), particularly `01_semla分析以Bdy为中心的距离.R`.",
  "",
  "## Directly transferred framework",
  "The template constructs a semla Visium object from the count matrix, hires image, tissue-position file and scalefactors JSON with `ReadVisiumData()`. It adds precomputed spatial-region labels, creates a binary distance ROI (`Tumor` versus `non-Tumor`), and calls `RadialDistance(column_name=\"isTumor\", selected_groups=\"Tumor\")`. It then requests micron conversion and maps the tumor-relative distance. For glycolysis and upKla, the script draws distance curves with `geom_smooth(method=\"gam\", formula=y ~ s(x, bs=\"cs\"))` and a vertical zero-distance reference.",
  "",
  "The semla signed-distance convention is preserved: negative values are inside the selected Tumor ROI, positive values are outside, and zero denotes the boundary layer. See the [official semla RadialDistance reference](https://spatial-research.github.io/semla/reference/radial-distance.html).",
  "",
  "## FIG1F adaptation",
  "- Frozen FIG1E SpaCET labels and scores were reused unchanged. Tumor maps to the selected distance ROI; Interface and Stroma map to non-Tumor, while the original three-class label remains in every output row.",
  "- Pyruvate metabolism is primary; Glycolysis/Gluconeogenesis and TCA are prespecified context controls. No genes were selected and no scores were recomputed.",
  "- Each section is processed independently. Barcode joins use `sample_id + barcode`. semla performs micron conversion once; no second image-scale conversion is applied.",
  "- Per-section GAMs transfer the template's descriptive curve approach and are restricted to observed non-singleton support within ±600 µm. Curves are not extrapolated.",
  "- The added primary estimand is the patient-level median score in the inner window (−300≤distance<0 µm) minus the outer window (0<distance≤300 µm). Exact-zero spots are retained but excluded from this contrast. Repeated sections collapse to one patient median; secondary pathways use Holm correction.",
  "- Patient-level inference and added coordinate, sign, component, UMI-depth, input-concordance and patient-level QA are project-specific safeguards, not claims about the original authors' workflow.",
  "",
  "## Version-specific behavior and limitation",
  "This run used semla 1.4.2. In this version, `RadialDistance()` calls `RegionNeighbors(..., outer_border=FALSE)` through `...`, but `outer_border` is not a formal argument of the current `RegionNeighbors()` method; its current `mode` argument defaults to `outer`. The semla-returned values were preserved without manually shifting distances. Immediate outer-neighbor boundary spots therefore appear at zero and are separately counted. With `remove_singletons=TRUE`, Tumor ROI spots excluded from distance assignment remain in the full spot table, are flagged on maps, and are not used in distance-based score comparisons or GAM fitting.",
  "",
  "This is an exploratory Visium transcriptomic pathway-score analysis. It does not directly quantify Kpy protein modification, pyruvate concentration or metabolic flux; generalization is limited by the independent patient count."
)
writeLines(method_transfer, file.path(OUT, "00_admin", "FIG1F_METHOD_TRANSFER_FROM_TEMPLATE.md"), useBytes = TRUE)

methods <- c(
  "# FIG1F statistical methods",
  "",
  "## Frozen sources and joining",
  "Only FIG1E frozen spot-region labels, frozen per-spot pathway scores, official roster and region-QC results were analyzed. Spot joins use `sample_id + barcode`; no barcode-only cross-slide join is used. The 15 official sample-QC-passing, region-QC-passing sections were included; GSM8427435 remained in the roster with its official-QC exclusion reason. Missing score values were not imputed.",
  "",
  "## Signed distance",
  "Each section was loaded independently using semla `ReadVisiumData`; the frozen three-class SpaCET label was retained and mapped to the binary distance ROI as Tumor→Tumor and Interface/Stroma→non-Tumor. Unclassified labels remained missing rather than being relabeled. `semla::RadialDistance(column_name='isTumor', selected_groups='Tumor', convert_to_microns=TRUE, remove_singletons=TRUE)` was run once per section. Distances were matched to frozen spots by barcode.",
  "",
  "semla 1.4.2 converts pixel distance using the minimum nearest-neighbor pixel spacing as the 100-µm Visium center-to-center reference. No second scale factor was applied. Per-section full-resolution coordinates were checked against FIG1E hires-image coordinates multiplied by `tissue_hires_scalef`; image dimensions and nearest-neighbor spacing were recorded. Exact zero values were preserved.",
  "",
  "## semla implementation details and QC flags",
  "The installed semla 1.4.2 `RadialDistance` method calls `RegionNeighbors(..., outer_border=FALSE)` through `...`, while the current `RegionNeighbors` method exposes `mode` and defaults to `mode='outer'`; the legacy argument is not a formal argument in this version. Consequently semla's zero-distance layer is reported exactly as returned (including immediate outer-neighbor boundary spots); it was never manually shifted. The current semla implementation's `remove_singletons=TRUE` excludes ROI spots with no more than one within-ROI neighbor before distance assignment. Such original Tumor spots were retained in the output with a dedicated flag and shown on maps, but were excluded from fitted distance trends and paired windows to avoid treating a removed Tumor singleton as a non-Tumor observation. All original returned distances remain in the full spot table.",
  "",
  "Tumor ROI and non-Tumor ROI connected components were audited on semla's default spatial network without altering or dropping regions. A section with unexplained sign conflict, failed image-coordinate concordance, or failed conversion was not considered spatial-QC passing. Multiple connected components were reported and retained.",
  "",
  "## Descriptive GAMs",
  "Separate per-section, per-pathway GAMs used `mgcv::gam(score ~ s(signed_distance_um, bs='cs', k<=5), method='REML')`. Fits were restricted to valid, non-singleton distances within the prespecified display interval [-600,+600] µm and predictions stopped at observed support. Curves are descriptive; spot-level uncertainty is not patient-level inference.",
  "",
  "## Primary patient-level contrasts",
  "Inner window: -300≤distance<0 µm; outer window: 0<distance≤300 µm. Exact-zero spots were excluded from this contrast, not deleted from the data. A section/pathway pair required ≥20 finite-score spots and ≥2 distinct coordinates on each side. Per-section medians were contrasted as inner−outer. Repeat sections were collapsed to one patient value using the median of eligible section deltas.",
  "",
  "For Pyruvate metabolism, the patient-level median delta, positive-patient count/fraction and two-sided one-sample Wilcoxon signed-rank test are reported; P is not tested if fewer than six patients are eligible. A 10,000-resample patient bootstrap (seed 20261023) provides the median 95% percentile interval. Glycolysis and TCA use the same procedure; their two ±300-µm P values are Holm-adjusted. No spot-level hypothesis test was used.",
  "",
  "## Distance bins, sensitivity and UMI",
  "100-µm bins on [-600,+600) were left-closed/right-open; exact-zero spots were tallied separately. Section bins with <10 finite score spots were retained and flagged. Patient bins are based on section-bin medians followed by the median across a patient's sections. Cross-patient curves use section-centered scores (subtracting each section's median score within [-600,+600]); this transformation is visualization-only. Patient curves are not connected over missing bins.",
  "",
  "The ±500-µm analysis repeats the same criteria and patient aggregation as sensitivity analysis. UMI QA reports section-level Spearman correlation between each score and log1p(UMI), collapsed to patient medians for descriptive cohort summaries, and the within-section inner−outer median log1p(UMI) difference. No complex correction was applied.",
  "",
  "## FIG1E comparison",
  "The existing FIG1E Pyruvate Tumor−Stroma patient comparison was read unchanged. The FIG1F local signed-distance inner−outer contrast is a different estimand; direction and patient-level sign concordance are descriptive only.",
  ""
)
writeLines(methods, file.path(OUT, "00_admin", "FIG1F_STATISTICAL_METHODS.md"), useBytes = TRUE)

status_reason <- if (status == "PASS") "All predefined computational and patient-level criteria were met without notable section-specific flags." else if (status == "CONDITIONAL_PASS") "Distance and patient-level analyses are usable, but singleton filtering, per-section low-coverage bins, disconnected regions, or local coverage limitations require explicit interpretation." else "A fundamental barcode, sign, image-coordinate, or micron-calibration failure prevents scientific interpretation."
qa <- c(
  "# FIG1F QA report",
  "",
  paste0("Overall status: `", status, "` — ", status_reason),
  "",
  "## Frozen input checks",
  sprintf("- Roster sections: %d; official + region-QC eligible: %d; patients in eligible cohort: %d.", nrow(roster), nrow(eligible), uniqueN(eligible$patient_id)),
  sprintf("- Region rows in eligible sections: %d; output spot rows: %d.", sum(eligible$n_region_spots), nrow(spots)),
  paste0("- Duplicate frozen region keys: ", sum(concordance$check == "region_duplicate_key_count" & concordance$observed != "0"), "; duplicate frozen score keys: ",
         sum(concordance$check == "score_duplicate_key_count" & concordance$observed != "0"), "."),
  "- Barcode joins are sample-specific; score misses remain missing; failed official-QC section is not analyzed.",
  "",
  "## Distance and coordinate checks",
  sprintf("- Computed distance for %d/%d eligible sections; spatial-QC pass for %d/%d.", n_computed_sections, 15L, n_valid_sections, 15L),
  sprintf("- Total Tumor singleton exclusions recorded by semla across sections: %d.", sum(dist_qc$singleton_count, na.rm = TRUE)),
  sprintf("- Unexplained sign conflicts across sections: %d.", sum(dist_qc$unexplained_sign_conflicts, na.rm = TRUE)),
  sprintf("- Sections with more than one Tumor network component: %d; all components retained.", sum(dist_qc$disconnected_tumor_components > 1, na.rm = TRUE)),
  "- H&E image, hires scalefactor and full-resolution tissue positions are cross-checked; the staged image is renamed only inside temporary task cache so semla recognizes the Visium image type.",
  "",
  "## Statistical integrity",
  "- Patient is the inferential unit. Repeated sections are collapsed by patient median.",
  "- No spot-level P values, no threshold tuning, no score imputation, and no outcome access.",
  "- Zero-distance spots and all semla singleton exceptions remain in the full spot output.",
  "- Small/empty distance bins remain in tables and are explicitly flagged.",
  paste0("- Patient-equal Pyruvate bins: ", curve_support$bins, "/12 observed; coverage ", curve_support$min_patient_coverage, "–", curve_support$max_patient_coverage,
         " patients/bin; missing bin(s) ", missing_curve_bins_text, " are not bridged."),
  paste0("- Incomplete three-pathway score rows: ", nrow(score_audit), "; retained as NA without imputation. See `FIG1F_INCOMPLETE_SCORE_SPOTS.tsv`."),
  "",
  "## Result files",
  "See `FIG1F_DISTANCE_QC_SUMMARY.tsv`, section/patient contrast tables, `FIG1F_SECTION_GAM_MODEL_QA.tsv`, and the rendered per-section maps/curves."
)
writeLines(qa, file.path(OUT, "00_admin", "FIG1F_QA_REPORT.md"), useBytes = TRUE)

readme <- c(
  "# KPY-LUAD FIG1F semla boundary-distance analysis",
  "",
  paste0("Run date (UTC): ", format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC")),
  "",
  "This package analyzes the frozen FIG1E Pyruvate metabolism, Glycolysis/Gluconeogenesis and TCA spot scores by signed semla distance to the frozen Tumor ROI. It does not measure Kpy protein modification, pyruvate concentration or flux.",
  "",
  "## Key files",
  "- `01_tables/FIG1F_SPOT_SIGNED_DISTANCE_METABOLISM.tsv.gz`: all eligible-section spots and frozen values, distances and QC flags.",
  "- `01_tables/FIG1F_DISTANCE_QC_SUMMARY.tsv`: per-section distance, geometry, sign, conversion and component audit.",
  "- `01_tables/FIG1F_SECTION_BOUNDARY_CONTRASTS.tsv` and `FIG1F_PATIENT_BOUNDARY_CONTRASTS.tsv`: paired windows and patient collapse.",
  "- `01_tables/FIG1F_INCOMPLETE_SCORE_SPOTS.tsv`: row-level frozen score omissions; no score imputation.",
  "- `02_figures/`: patient-level main figures, spatial QC maps and section-level descriptive GAMs.",
  "- `00_admin/FIG1F_METHOD_TRANSFER_FROM_TEMPLATE.md`: source method and explicit adaptations.",
  "- `03_scripts/03_run_fig1f_analysis.R`: primary reproducible pipeline. The project-local R library is excluded from the review ZIP.",
  "- `chatgpt_audit_packet.md`: concise review guide.",
  "",
  "Original expression matrices and H&E images are read from H: or frozen FIG1E cache and are not included in the ZIP."
)
writeLines(readme, file.path(OUT, "00_admin", "README.md"), useBytes = TRUE)

audit_packet <- c(
  "# FIG1F audit packet",
  "",
  paste0("Decision: `", status, "`"),
  "",
  "## Review first",
  "1. `00_admin/FIG1F_SCIENTIFIC_FINDINGS.md` for direct answers and cohort-level result.",
  "2. `01_tables/FIG1F_DISTANCE_QC_SUMMARY.tsv` for distance sign, singleton, component and micron-calibration QC.",
  "3. `02_figures/Fig1F_Pyruvate_Boundary_Distance.png` and `Fig1F_Patient_Boundary_Contrast.png`.",
  "4. `02_figures/Fig1F_Glycolysis_TCA_Boundary.png` for the prespecified background pathways.",
  "5. Spatial QC maps and per-section curves for sample heterogeneity and local coverage.",
  "",
  "Primary inference is patient-level; repeated sections do not count as independent patients. FIG1F is about transcriptomic pathway-score spatial organization, not direct Kpy modification measurement.",
  "",
  "All spot distances, including semla singleton and zero-distance cases, are retained in the full spot table. The audit ZIP intentionally excludes raw matrices, full expression objects, and H&E images."
)
writeLines(audit_packet, file.path(OUT, "00_admin", "chatgpt_audit_packet.md"), useBytes = TRUE)

software <- c(
  paste0("R\t", R.version.string),
  paste0("semla\t", as.character(packageVersion("semla")), "\tcommit=9d3a98f72b74e7703b8519b905494dc71d1f0081"),
  paste0("Seurat\t", as.character(packageVersion("Seurat"))),
  paste0("SeuratObject\t", as.character(packageVersion("SeuratObject"))),
  paste0("mgcv\t", as.character(packageVersion("mgcv"))),
  paste0("dbscan\t", as.character(packageVersion("dbscan"))),
  paste0("ggplot2\t", as.character(packageVersion("ggplot2"))),
  "author_repository\tA-Oncol/LUAD_KlaSig_Code\tcommit=f6fe4c98c1b8e40298c22588dd4508a4e1a05ba9",
  "author_script\tCode/Spatial data analyses/04-semla/01_semla分析以Bdy为中心的距离.R",
  paste0("analysis_run_utc\t", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  "runtime_launcher\tRscript launcher (local configuration)"
)
writeLines(software, file.path(OUT, "04_logs", "SOFTWARE_AND_SOURCE_VERSIONS.tsv"), useBytes = TRUE)

cat("SECTION_DISTANCE_COMPUTED\t", n_computed_sections, "/15\n", sep = "")
cat("SECTION_SPATIAL_QC_PASS\t", n_valid_sections, "/15\n", sep = "")
cat("PRIMARY_PATIENT_N\t", pa$n_eligible_patients, "\n", sep = "")
cat("PRIMARY_POSITIVE_PATIENTS\t", pa$positive_n, "\n", sep = "")
cat("PRIMARY_MEDIAN_DELTA\t", pa$median_patient_delta, "\n", sep = "")
cat("PRIMARY_BOOTSTRAP_CI\t", pa$bootstrap_95ci_lower, "\t", pa$bootstrap_95ci_upper, "\n", sep = "")
cat("PRIMARY_P\t", pa$wilcoxon_signed_rank_p, "\n", sep = "")
cat("FIG1E_FIG1F_SIGN_AGREEMENT\t", n_same_direction, "/", nrow(direction_compare), "\n", sep = "")
cat("OVERALL_STATUS\t", status, "\n", sep = "")
cat("FIG1F_ANALYSIS_COMPLETE_UTC\t", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
sink()
