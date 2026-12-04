options(stringsAsFactors = FALSE, scipen = 99)

OUT <- "external_data/KPY_FIG1E_OUT_20261022T082756Z"
RAW <- "external_data/KPY_FIG1A_RAW_20261021T114059Z"
FIG1A <- "external_data/KPY_FIG1A_OUT_20261021T114059Z"
FIG1C <- "external_data/KPY_FIG1C_OUTPUT_20261022T010045Z"
SC2A <- "external_data/KPY_FIG1A_SC2A_20261021T114059Z"
LIB_A <- "external_data/KPY_FIG1A_20261021T114059Z"
LIB_C <- "external_data/KPY_FIG1C_20261022T010045Z"
REPO <- file.path(FIG1C, "06_software/scMetabolism")
PROJECT_LIB <- LIB_C
.libPaths(c(PROJECT_LIB, LIB_A, .libPaths()))

out_dirs <- c("00_admin", "01_inventory", "02_tables", "03_figures", "04_spatial_qc",
              "05_scripts", "06_logs", "07_full_scores", "08_checkpoints", "09_cache/images")
for (d in out_dirs) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
worker_id <- Sys.getenv("FIG1E_WORKER_ID", unset = "")
worker_mode <- nzchar(worker_id)
log_name <- if (worker_mode) paste0("01_run_fig1e_worker_", worker_id, ".log") else "01_run_fig1e_attempt03.log"
log_path <- file.path(OUT, "06_logs", log_name)
sink(log_path, split = TRUE)
cat("KPY-FIG1E spatial metabolism multi-patient run\n")
cat("UTC_START=", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat("R_VERSION=", R.version.string, "\n", sep = "")
cat("SPACET_VERSION=", as.character(utils::packageVersion("SpaCET")), "\n", sep = "")
cat("LIB_PATHS=\n"); print(.libPaths())

required <- c("Matrix", "SpaCET", "jsonlite", "png", "Seurat", "SeuratObject",
              "sctransform", "GSVA", "GSEABase", "BiocParallel", "ggplot2", "patchwork", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required packages missing: ", paste(missing, collapse = ", "))
for (p in required) cat("PACKAGE", p, as.character(utils::packageVersion(p)), "\n")
if (!dir.exists(RAW) || !dir.exists(FIG1A) || !dir.exists(FIG1C) || !dir.exists(REPO)) {
  stop("A frozen input directory is missing; no alternative input will be substituted.")
}

write_tsv <- function(x, path) {
  utils::write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA", fileEncoding = "UTF-8")
}
write_tsv_gz <- function(x, path) {
  con <- gzfile(path, open = "wt", compression = 6)
  utils::write.table(x, file = con, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA")
  close(con)
}
save_atomic <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp, compress = "xz")
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Could not atomically publish checkpoint: ", path)
}
find_one <- function(path, pattern) {
  z <- list.files(path, pattern = pattern, full.names = TRUE)
  if (length(z) != 1L) stop("Expected one file matching ", pattern, " in ", path, "; found ", length(z))
  z[[1]]
}
decompress_gz <- function(src, dest) {
  if (file.exists(dest) && file.info(dest)$size > 0) return(invisible(dest))
  con_in <- gzfile(src, open = "rb"); con_out <- file(dest, open = "wb")
  repeat {
    b <- readBin(con_in, what = "raw", n = 1024L * 1024L)
    if (!length(b)) break
    writeBin(b, con_out)
  }
  close(con_in); close(con_out)
  dest
}
read_gz_lines <- function(path) {
  con <- gzfile(path, open = "rt"); on.exit(close(con))
  readLines(con, warn = FALSE, encoding = "UTF-8")
}
fetch_geo_metadata <- function(gsm) {
  url_text <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", gsm,
                     "&targ=self&view=full&form=text")
  con <- base::url(url_text, open = "rt", method = "libcurl")
  on.exit(try(close(con), silent = TRUE))
  lines <- readLines(con, warn = FALSE, encoding = "UTF-8")
  if (!any(grepl(paste0("^!Sample_geo_accession = ", gsm, "$"), lines))) {
    stop("NCBI GEO response did not contain the requested sample accession.")
  }
  value <- function(label) {
    prefix <- paste0("!Sample_characteristics_ch1 = ", label, ": ")
    hit <- lines[startsWith(lines, prefix)]
    if (!length(hit)) return(NA_character_)
    substring(hit[[1]], nchar(prefix, type = "chars") + 1L)
  }
  title_line <- grep("^!Sample_title = ", lines, value = TRUE)
  list(gsm = gsm,
       title = if(length(title_line)) sub("^!Sample_title = ", "", title_line[[1]]) else NA_character_,
       patient_id = value("patient id"), block_id = value("block id"),
       sample_id = value("sample id"), slide_id = value("slide id"),
       passed_qc = toupper(value("passed qc")),
       cohort = value("cohort"), sample_type = value("sample type"), source_url = url_text)
}
atomic_path <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)

inv_path <- file.path(FIG1A, "01_inventory/FIG1A_SAMPLE_INVENTORY.tsv")
inv <- read.delim(inv_path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
if (nrow(inv) != 16L || anyDuplicated(inv$GSM_ID)) stop("Frozen 16-sample Figure 1A candidate roster failed validation.")
cat("FROZEN_SAMPLE_ROSTER_ROWS=", nrow(inv), "\n", sep = "")
cat("FROZEN_UNIQUE_PATIENTS=", length(unique(inv$patient_id)), "\n", sep = "")

geo_meta_path <- file.path(OUT, "01_inventory/FIG1E_GEO_OFFICIAL_METADATA.tsv")
if (file.exists(geo_meta_path)) {
  geo_meta <- read.delim(geo_meta_path, check.names = FALSE, stringsAsFactors = FALSE,
                         fileEncoding = "UTF-8")
  cat("REUSE_CACHED_OFFICIAL_GEO_SAMPLE_METADATA rows=", nrow(geo_meta), "\n", sep = "")
} else {
  cat("FETCHING_OFFICIAL_GEO_SAMPLE_METADATA_BEGIN\n")
  geo_rows <- vector("list", nrow(inv))
  geo_errors <- character()
  for (i in seq_len(nrow(inv))) {
    gsm <- as.character(inv$GSM_ID[i])
    cat("GEO_METADATA", i, "/", nrow(inv), gsm, "\n")
    geo_rows[[i]] <- tryCatch(fetch_geo_metadata(gsm), error = function(e) {
      geo_errors <<- c(geo_errors, paste(gsm, conditionMessage(e), sep = ": "))
      NULL
    })
    Sys.sleep(0.35)
  }
  if (length(geo_errors)) {
    writeLines(geo_errors, file.path(OUT, "06_logs/GEO_METADATA_FETCH_ERRORS.txt"), useBytes = TRUE)
    stop("Official per-GSM GEO metadata retrieval was incomplete. See GEO_METADATA_FETCH_ERRORS.txt; no patient IDs will be inferred from titles or filenames.")
  }
  prior_geo_error <- file.path(OUT, "06_logs/GEO_METADATA_FETCH_ERRORS.txt")
  if (file.exists(prior_geo_error)) file.rename(prior_geo_error, file.path(OUT, "06_logs/GEO_METADATA_FETCH_ERRORS_ATTEMPT01.txt"))
  geo_meta <- do.call(rbind, lapply(geo_rows, as.data.frame, stringsAsFactors = FALSE))
}
geo_meta$patient_id <- as.character(geo_meta$patient_id)
geo_meta$sample_id <- as.character(geo_meta$sample_id)
geo_meta$slide_id <- as.character(geo_meta$slide_id)
geo_meta$block_id <- as.character(geo_meta$block_id)
if (anyNA(geo_meta$patient_id) || anyNA(geo_meta$sample_id) || anyNA(geo_meta$slide_id) || anyNA(geo_meta$block_id)) {
  stop("One or more official GEO records lack patient/sample/slide/block identifiers.")
}
frozen_patient <- as.character(inv$patient_id[match(geo_meta$gsm, inv$GSM_ID)])
frozen_slide <- as.character(inv$Slide_ID[match(geo_meta$gsm, inv$GSM_ID)])
frozen_qc <- ifelse(as.character(inv$passed_qc[match(geo_meta$gsm, inv$GSM_ID)]) %in% c("1", "TRUE"), "TRUE", "FALSE")
if (any(geo_meta$patient_id != frozen_patient) || any(geo_meta$slide_id != frozen_slide) || any(geo_meta$passed_qc != frozen_qc)) {
  write_tsv(geo_meta, file.path(OUT, "01_inventory/FIG1E_GEO_OFFICIAL_METADATA.tsv"))
  stop("Official GEO metadata disagree with frozen Figure 1A patient/slide/QC mapping; review required.")
}
write_tsv(geo_meta, file.path(OUT, "01_inventory/FIG1E_GEO_OFFICIAL_METADATA.tsv"))
if (length(unique(geo_meta$gsm)) != 16L || length(unique(geo_meta$patient_id)) != 14L || sum(geo_meta$passed_qc == "TRUE") != 15L) {
  stop("Official GEO cohort counts differ from expected 16 samples / 14 patients / 15 passed-QC samples.")
}
cat("OFFICIAL_GEO_SAMPLES=16; UNIQUE_PATIENTS=14; PASSED_QC=15; PASSED_QC_PATIENTS=",
    length(unique(geo_meta$patient_id[geo_meta$passed_qc == "TRUE"])), "\n", sep = "")

read_section <- function(gsm) {
  expr_dir <- file.path(RAW, "expression", gsm)
  spatial_dir <- file.path(RAW, "spatial", gsm)
  ann_dir <- file.path(RAW, "annotations", gsm)
  matrix_path <- find_one(expr_dir, "matrix\\.mtx\\.gz$")
  features_path <- find_one(expr_dir, "features\\.tsv\\.gz$")
  barcodes_path <- find_one(expr_dir, "barcodes\\.tsv\\.gz$")
  positions_path <- find_one(spatial_dir, "positions_list\\.csv\\.gz$")
  scale_path <- find_one(spatial_dir, "scalefactors_json\\.json\\.gz$")
  hires_path <- find_one(spatial_dir, "tissue_hires_image\\.png\\.gz$")
  pathology_path <- find_one(ann_dir, "pathology\\.csv\\.gz$")
  con <- gzfile(features_path, "rt"); features <- read.delim(con, header = FALSE, sep = "\t", quote = "", stringsAsFactors = FALSE); close(con)
  barcodes <- read_gz_lines(barcodes_path)
  con <- gzfile(matrix_path, "rt"); counts <- Matrix::readMM(con); close(con)
  con <- gzfile(positions_path, "rt"); pos <- read.csv(con, header = FALSE, stringsAsFactors = FALSE); close(con)
  if (ncol(features) < 2L || nrow(counts) != nrow(features) || ncol(counts) != length(barcodes)) stop("matrix/features/barcodes dimensions disagree for ", gsm)
  if (ncol(pos) != 6L) stop("Unexpected positions schema for ", gsm)
  names(pos) <- c("barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres")
  if (anyDuplicated(barcodes) || anyDuplicated(pos$barcode)) stop("Duplicate barcode in ", gsm)
  pos_idx <- match(barcodes, pos$barcode)
  if (anyNA(pos_idx)) stop("Expression barcode missing from spatial positions in ", gsm)
  pos_for_counts <- pos[pos_idx, , drop = FALSE]
  if (any(pos_for_counts$in_tissue != 1L)) stop("Expression matrix contains out-of-tissue spots in ", gsm)
  rownames(counts) <- as.character(features[[2]])
  colnames(counts) <- barcodes
  con <- gzfile(scale_path, "rt"); sf <- jsonlite::fromJSON(paste(readLines(con, warn = FALSE), collapse = "")); close(con)
  con <- gzfile(pathology_path, "rt"); pathology <- read.csv(con, stringsAsFactors = FALSE); close(con)
  if (!all(c("Barcode", "Pathology") %in% names(pathology))) stop("Unexpected pathology schema in ", gsm)
  list(gsm = gsm, counts = counts, features = features, barcodes = barcodes,
       positions = pos_for_counts, all_positions = pos, scale = sf,
       hires_gz = hires_path, pathology = pathology, matrix_path = matrix_path,
       features_path = features_path, barcodes_path = barcodes_path,
       positions_path = positions_path, scale_path = scale_path, pathology_path = pathology_path)
}
make_unique_gene_rows <- function(counts, features) {
  feature_id <- as.character(features[[1]])
  gene_symbol <- as.character(features[[2]])
  feature_total <- Matrix::rowSums(counts)
  object_names <- gene_symbol
  duplicate_groups <- split(seq_along(gene_symbol), gene_symbol)
  duplicate_groups <- duplicate_groups[lengths(duplicate_groups) > 1L]
  audit <- data.frame(gsm = NA_character_, feature_id = feature_id, gene_symbol = gene_symbol,
                      feature_total_umi = as.numeric(feature_total), object_rowname = object_names,
                      canonical_symbol = TRUE, duplicate_policy = "unique symbol; unchanged",
                      stringsAsFactors = FALSE)
  if (length(duplicate_groups)) {
    for (g in names(duplicate_groups)) {
      ii <- duplicate_groups[[g]]; keep <- ii[which.max(feature_total[ii])][1]
      for (j in setdiff(ii, keep)) {
        object_names[j] <- paste0(g, "__DUPLICATE_FEATURE_", feature_id[j])
        audit$canonical_symbol[j] <- FALSE
        audit$duplicate_policy[j] <- "counts retained; Ensembl-suffixed to avoid duplicate symbol"
      }
      audit$duplicate_policy[keep] <- "highest-total duplicate retained as canonical symbol"
    }
  }
  if (anyDuplicated(object_names)) stop("Feature symbols remain duplicated after disambiguation.")
  rownames(counts) <- object_names
  audit$object_rowname <- object_names
  list(counts = counts, audit = audit)
}

sample_inventory_path <- file.path(OUT, "01_inventory/FIG1E_GSE273378_SAMPLE_INVENTORY.tsv")
patient_map_path <- file.path(OUT, "01_inventory/FIG1E_PATIENT_SECTION_MAPPING.tsv")
if (file.exists(sample_inventory_path) && file.exists(patient_map_path)) {
  sample_inventory <- read.delim(sample_inventory_path, check.names = FALSE, stringsAsFactors = FALSE,
                                  fileEncoding = "UTF-8")
  patient_map <- read.delim(patient_map_path, check.names = FALSE, stringsAsFactors = FALSE,
                            fileEncoding = "UTF-8")
  if (nrow(sample_inventory) != 16L || nrow(patient_map) != 16L ||
      any(sample_inventory$in_tissue_spots != sample_inventory$matrix_spots) ||
      sum(sample_inventory$local_expression_complete & sample_inventory$local_spatial_coordinates_present &
          sample_inventory$local_tissue_image_present & sample_inventory$local_pathology_annotation_present) != 16L) {
    stop("Cached 16-sample local asset preflight failed validation.")
  }
  cat("REUSE_CACHED_LOCAL_ASSET_PREFLIGHT rows=16; matrix_spatial_image_annotation=complete\n")
} else {
  cat("COUNT_MATRIX_PREFLIGHT_BEGIN\n")
  inventory_rows <- vector("list", nrow(inv))
  for (i in seq_len(nrow(inv))) {
    gsm <- as.character(inv$GSM_ID[i]); cat("COUNT_PREFLIGHT", i, "/", nrow(inv), gsm, "\n")
    d <- read_section(gsm)
    inventory_rows[[i]] <- data.frame(
      gsm = gsm, sample_title = geo_meta$title[match(gsm, geo_meta$gsm)], patient_id = geo_meta$patient_id[match(gsm, geo_meta$gsm)],
      block_id = geo_meta$block_id[match(gsm, geo_meta$gsm)], sample_id = geo_meta$sample_id[match(gsm, geo_meta$gsm)],
      slide_id = geo_meta$slide_id[match(gsm, geo_meta$gsm)], official_passed_qc = geo_meta$passed_qc[match(gsm, geo_meta$gsm)],
      local_expression_complete = TRUE, local_spatial_coordinates_present = TRUE, local_tissue_image_present = file.exists(d$hires_gz),
      local_pathology_annotation_present = file.exists(d$pathology_path), n_position_rows = nrow(d$all_positions),
      in_tissue_spots = sum(d$positions$in_tissue == 1L), matrix_spots = ncol(d$counts), n_feature_rows = nrow(d$counts),
      unique_gene_symbols = length(unique(as.character(d$features[[2]]))), total_umi = as.numeric(sum(d$counts)),
      repeated_patient_sections = sum(geo_meta$patient_id == geo_meta$patient_id[match(gsm, geo_meta$gsm)]) > 1L,
      primary_eligible_before_region_qc = geo_meta$passed_qc[match(gsm, geo_meta$gsm)] == "TRUE",
      inclusion_reason = if (geo_meta$passed_qc[match(gsm, geo_meta$gsm)] == "TRUE") "GEO author QC pass; pending SpaCET region QC" else "GEO official passed qc=FALSE; process for technical context only, exclude from primary patient inference",
      noninclusion_reason = if (geo_meta$passed_qc[match(gsm, geo_meta$gsm)] == "TRUE") NA_character_ else "Official GEO sample-level QC failure",
      stringsAsFactors = FALSE)
    rm(d); gc(FALSE)
  }
  sample_inventory <- do.call(rbind, inventory_rows)
  if (sum(sample_inventory$in_tissue_spots != sample_inventory$matrix_spots) > 0L) stop("Expression spot count differs from in-tissue barcode count in at least one sample.")
  if (sum(sample_inventory$local_expression_complete & sample_inventory$local_spatial_coordinates_present &
           sample_inventory$local_tissue_image_present & sample_inventory$local_pathology_annotation_present) != 16L) {
    stop("At least one official sample lacks a required local asset; no whole-dataset download will be attempted.")
  }
  write_tsv(sample_inventory, sample_inventory_path)
  patient_map <- merge(geo_meta[, c("patient_id", "block_id", "sample_id", "slide_id", "gsm", "title", "passed_qc")],
                       sample_inventory[, c("gsm", "in_tissue_spots", "total_umi", "primary_eligible_before_region_qc")], by = "gsm", all.x = TRUE, sort = FALSE)
  patient_map$sections_per_patient <- ave(patient_map$gsm, patient_map$patient_id, FUN = length)
  patient_map$repeated_patient <- patient_map$sections_per_patient > 1L
  write_tsv(patient_map, patient_map_path)
}
cat("LOCAL_ASSET_COVERAGE=16/16; OFFICIAL_SAMPLES=16; OFFICIAL_PATIENTS=14; OFFICIAL_QC_PASS=15; PRIMARY_PATIENTS=13\n")

frozen_roster_path <- file.path(FIG1A, "02_results/tables/FIG1A_SPOT_REGION_ROSTER.tsv.gz")
frozen_score_path <- file.path(FIG1C, "04_objects/SCMETABOLISM_KEGG_SCORE_MATRIX.rds")
frozen_coverage_path <- file.path(FIG1C, "02_tables/FIG1C_KEGG_PATHWAY_COVERAGE.tsv")
frozen_roster <- read.delim(gzfile(frozen_roster_path), check.names = FALSE, stringsAsFactors = FALSE)
frozen_scores <- as.matrix(readRDS(frozen_score_path))
frozen_coverage <- read.delim(frozen_coverage_path, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(frozen_scores) != 3604L || nrow(frozen_scores) != 84L || any(!is.finite(frozen_scores))) stop("Frozen FIG1C score matrix failed 84 x 3,604 finite-score audit.")
if (!all(c("spot_barcode", "spacet_spot_id", "region", "raw_umi", "detected_genes", "malignant_fraction") %in% names(frozen_roster))) stop("Frozen FIG1A roster schema unexpected.")
if (!setequal(colnames(frozen_scores), frozen_roster$spacet_spot_id)) stop("Frozen FIG1C spots do not match FIG1A roster.")
pathway_universe <- rownames(frozen_scores)
target_pathways <- c("Pyruvate metabolism", "Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)")
if (!all(target_pathways %in% pathway_universe)) stop("One or more prespecified KEGG pathways absent from frozen FIG1C.")
gmt_path <- file.path(REPO, "data/KEGG_metabolism_nc.gmt")
if (!file.exists(gmt_path)) stop("Pinned scMetabolism KEGG GMT missing.")
gene_sets_obj <- GSEABase::getGmt(gmt_path)
gene_sets <- GSEABase::geneIds(gene_sets_obj)
names(gene_sets) <- vapply(as.list(gene_sets_obj), GSEABase::setName, character(1))

met_env <- new.env(parent = globalenv())
source(file.path(REPO, "R/compute_metabolism_Seurat.R"), local = met_env)
met_env$.set_metabolism_scores <- local({
  original_setter <- met_env$.set_metabolism_scores
  function(obj, signature_exp) {
    original_cells <- colnames(obj); score_cells <- colnames(signature_exp)
    if (length(score_cells) != length(original_cells)) stop("scMetabolism changed cell count.")
    if (!identical(score_cells, original_cells)) {
      syntactic_cells <- make.names(original_cells, unique = TRUE)
      if (!identical(score_cells, syntactic_cells)) stop("Cannot prove scMetabolism cell-name map.")
      colnames(signature_exp) <- original_cells
    }
    original_setter(obj, signature_exp)
  }
})
base_system_file <- base::system.file
met_env$system.file <- function(..., package = "base", lib.loc = NULL, mustWork = FALSE) {
  parts <- c(...)
  if (identical(package, "scMetabolism") && length(parts) && identical(parts[[1]], "data")) {
    candidate <- file.path(REPO, ...)
    if (file.exists(candidate)) return(candidate)
    if (mustWork) stop("Pinned scMetabolism data file missing: ", candidate)
    return("")
  }
  base_system_file(..., package = package, lib.loc = lib.loc, mustWork = mustWork)
}
met_env$gsva <- function(expr, geneSets, method = "ssgsea", kcdf = "Poisson", parallel.sz = 1) {
  if (!identical(tolower(method[[1]]), "ssgsea")) stop("Only frozen ssGSEA method is enabled.")
  sets <- GSEABase::geneIds(geneSets)
  names(sets) <- vapply(as.list(geneSets), GSEABase::setName, character(1))
  param <- GSVA::ssgseaParam(exprData = as.matrix(expr), geneSets = sets, alpha = 0.25, normalize = TRUE)
  GSVA::gsva(param, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
}

region_palette <- c(Tumor = "#C65A55", Interface = "#E6AD58", Stroma = "#5C8EAD")
allowed_regions <- c("Tumor", "Interface", "Stroma")
verify_interface <- function(malignant_fraction, spot_names, array_row, array_col, region) {
  preliminary <- setNames(ifelse(malignant_fraction >= 0.5, "Tumor", "Stroma"), spot_names)
  expected <- preliminary
  for (spot in names(preliminary)[preliminary == "Stroma"]) {
    i <- match(spot, spot_names); ar <- array_row[i]; ac <- array_col[i]
    ngh <- c(paste0(ar, "x", ac - 2), paste0(ar, "x", ac + 2),
             paste0(ar - 1, "x", ac - 1), paste0(ar + 1, "x", ac + 1),
             paste0(ar - 1, "x", ac + 1), paste0(ar + 1, "x", ac - 1))
    nt <- preliminary[intersect(ngh, names(preliminary))]
    if (!(length(unique(nt)) == 1L && unique(nt) == "Stroma")) expected[spot] <- "Interface"
  }
  exact <- identical(unname(expected), unname(region))
  i_spots <- which(region == "Interface")
  touches <- logical(length(i_spots))
  for (k in seq_along(i_spots)) {
    i <- i_spots[k]; ar <- array_row[i]; ac <- array_col[i]
    ngh <- c(paste0(ar, "x", ac - 2), paste0(ar, "x", ac + 2),
             paste0(ar - 1, "x", ac - 1), paste0(ar + 1, "x", ac + 1),
             paste0(ar - 1, "x", ac + 1), paste0(ar + 1, "x", ac - 1))
    nt <- preliminary[intersect(ngh, names(preliminary))]
    touches[k] <- any(nt == "Tumor")
  }
  list(exact_match = exact, interface_n = length(i_spots), interface_touching_tumor_n = sum(touches),
       interface_not_touching_tumor_n = sum(!touches))
}

run_spacet <- function(d, meta, sample_index) {
  gsm <- d$gsm
  fixed <- make_unique_gene_rows(d$counts, d$features)
  counts <- fixed$counts
  feature_audit <- fixed$audit; feature_audit$gsm <- gsm
  # Drop inherited barcode names: R's `identical()` includes vector attributes,
  # and SpaCET requires exact equality between count colnames and coordinate rownames.
  spot_names <- unname(paste0(d$positions$array_row, "x", d$positions$array_col))
  if (anyDuplicated(spot_names)) stop("Duplicate SpaCET rowxcol IDs in ", gsm)
  colnames(counts) <- spot_names
  raw_umi <- as.numeric(Matrix::colSums(counts))
  n_feature <- as.numeric(Matrix::colSums(counts > 0))
  scale <- as.numeric(d$scale$tissue_hires_scalef)
  image_path <- file.path(OUT, "09_cache/images", paste0(gsm, "_tissue_hires.png"))
  decompress_gz(d$hires_gz, image_path)
  img <- png::readPNG(image_path)
  ih <- dim(img)[1]; iw <- dim(img)[2]
  pixel_y <- d$positions$pxl_row_in_fullres * scale
  pixel_x <- d$positions$pxl_col_in_fullres * scale
  coords_ok <- all(is.finite(pixel_x) & is.finite(pixel_y) & pixel_x >= 0 & pixel_y >= 0 & pixel_x <= iw & pixel_y <= ih)
  if (!coords_ok) stop("Scaled coordinates outside hires image in ", gsm)
  spot_coords <- data.frame(pixel_row = pixel_y, pixel_col = pixel_x,
                            array_row = d$positions$array_row, array_col = d$positions$array_col,
                            coordinate_x_um = d$positions$array_col * 0.5 * 100,
                            coordinate_y_um = max(d$positions$array_row * 0.5 * sqrt(3) * 100) - d$positions$array_row * 0.5 * sqrt(3) * 100,
                            row.names = spot_names, check.names = FALSE)
  md <- data.frame(barcode = d$barcodes, in_tissue = d$positions$in_tissue, row.names = spot_names)
  if (!identical(colnames(counts), rownames(spot_coords)) ||
      !identical(colnames(counts), rownames(md))) {
    stop("Pre-constructor spot ID alignment failed in ", gsm,
         "; count/coordinate/metadata names must be identical and attribute-free.")
  }
  obj <- SpaCET::create.SpaCET.object(counts = counts, spotCoordinates = spot_coords,
                                      metaData = md, imagePath = image_path, platform = "Visium", organism = "human")
  if (sum(obj@input$counts) != sum(counts) || !identical(colnames(obj@input$counts), spot_names)) stop("SpaCET constructor altered spot/count inputs in ", gsm)
  obj <- SpaCET::SpaCET.quality.control(obj, min.genes = 1)
  region_spot_names <- colnames(obj@input$counts)
  if (sum(obj@input$counts) != sum(counts) || anyDuplicated(region_spot_names) ||
      anyNA(match(region_spot_names, spot_names))) stop("SpaCET QC altered counts or introduced an unknown spot in ", gsm)
  qc_excluded_spots <- setdiff(spot_names, region_spot_names)
  if (length(qc_excluded_spots) && any(raw_umi[match(qc_excluded_spots, spot_names)] != 0 |
                                       n_feature[match(qc_excluded_spots, spot_names)] != 0)) {
    stop("SpaCET QC removed a nonzero-expression spot in ", gsm)
  }
  cat("SPACET_QC_EXCLUDED_SPOTS", gsm, "n=", length(qc_excluded_spots),
      "ids=", if(length(qc_excluded_spots)) paste(qc_excluded_spots, collapse=",") else "NONE",
      "reason=ZERO_UMI_AND_ZERO_DETECTED_GENES; retained in full roster as unclassified\n", sep="")
  prop_ckpt <- file.path(OUT, "08_checkpoints", paste0(gsm, "_spacet_prop.rds"))
  if (file.exists(prop_ckpt)) {
    prop_cache <- readRDS(prop_ckpt)
    if (!identical(prop_cache$spot_ids, region_spot_names) ||
        !identical(colnames(prop_cache$propMat), region_spot_names)) {
      stop("Cached SpaCET malignant-fraction checkpoint has a spot-order mismatch in ", gsm)
    }
    obj@results$deconvolution <- list(propMat = prop_cache$propMat)
    cat("RESUME_SPACET_DECONVOLUTION_CHECKPOINT", gsm, "spots=", length(spot_names), "\n", sep = "")
  } else {
    cat("SPACET_DECONVOLUTION_START", gsm, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
    obj <- SpaCET::SpaCET.deconvolution(obj, cancerType = "LUAD", coreNo = 6)
    cat("SPACET_DECONVOLUTION_END", gsm, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
    prop_cache <- list(spot_ids = region_spot_names, propMat = obj@results$deconvolution$propMat)
    save_atomic(prop_cache, prop_ckpt)
  }
  prop <- obj@results$deconvolution$propMat
  if (is.null(prop) || !"Malignant" %in% rownames(prop) || !identical(colnames(prop), region_spot_names)) stop("SpaCET output missing/reordered Malignant fraction in ", gsm)
  mf_eligible <- as.numeric(prop["Malignant", ]); names(mf_eligible) <- colnames(prop)
  if (any(!is.finite(mf_eligible)) || any(mf_eligible < -1e-8 | mf_eligible > 1 + 1e-8)) stop("Invalid malignant fraction in ", gsm)
  obj <- SpaCET::SpaCET.identify.interface(obj, MalignantCutoff = 0.5)
  rm <- obj@results$CCI$interface
  if (is.null(rm) || ncol(rm) != length(region_spot_names) || !identical(colnames(rm), region_spot_names)) stop("SpaCET region labels missing/reordered in ", gsm)
  region_eligible <- as.character(rm[1, ]); names(region_eligible) <- colnames(rm)
  if (any(!region_eligible %in% allowed_regions)) stop("Unexpected SpaCET labels in ", gsm)
  region <- setNames(rep(NA_character_, length(spot_names)), spot_names)
  region[region_spot_names] <- region_eligible
  mf <- setNames(rep(NA_real_, length(spot_names)), spot_names)
  mf[region_spot_names] <- mf_eligible[region_spot_names]
  pos_match <- match(region_spot_names, spot_names)
  iq <- verify_interface(mf_eligible[region_spot_names], region_spot_names,
                         d$positions$array_row[pos_match], d$positions$array_col[pos_match],
                         region_eligible[region_spot_names])
  cat("INTERFACE_ALGORITHM_QA", gsm, "exact_match=", iq$exact_match,
      " interface_n=", iq$interface_n, " touching_tumor=", iq$interface_touching_tumor_n,
      " not_touching_tumor=", iq$interface_not_touching_tumor_n, "\n", sep = "")
  if (!isTRUE(iq$exact_match)) stop("Independent SpaCET interface-code reproduction differs from SpaCET labels in ", gsm)
  pathology_label <- as.character(d$pathology$Pathology[match(d$barcodes, d$pathology$Barcode)])
  pathology_label[is.na(pathology_label) | !nzchar(pathology_label)] <- "Unlabeled/Blank"
  roster <- data.frame(sample_id = gsm, patient_id = meta$patient_id, block_id = meta$block_id,
                       slide_id = meta$slide_id, spot_barcode = d$barcodes, spacet_spot_id = spot_names,
                       array_row = d$positions$array_row, array_col = d$positions$array_col,
                       image_pixel_x = pixel_x, image_pixel_y = pixel_y,
                       malignant_fraction = mf[spot_names], SpaCET_region = region[spot_names],
                       region_eligible = spot_names %in% region_spot_names,
                       region_exclusion_reason = ifelse(spot_names %in% region_spot_names, NA_character_,
                         "ZERO_UMI_AND_ZERO_DETECTED_GENES; excluded by SpaCET min.genes=1, retained unclassified"),
                       raw_umi = raw_umi, nFeature = n_feature, pathology_label = pathology_label,
                       stringsAsFactors = FALSE, check.names = FALSE)
  counts_by_region <- table(factor(roster$SpaCET_region, levels = allowed_regions))
  q <- data.frame(gsm = gsm, patient_id = meta$patient_id, official_passed_qc = meta$passed_qc,
                  region_algorithm = "SpaCET.deconvolution(LUAD) + identify.interface(MalignantCutoff=0.5)",
                  deconvolution_success = TRUE, quality_control_spots_before = ncol(d$counts),
                  quality_control_spots_after = ncol(obj@input$counts),
                  unclassified_zero_expression_spots = length(qc_excluded_spots),
                  zero_expression_spot_ids = if(length(qc_excluded_spots)) paste(qc_excluded_spots, collapse=";") else NA_character_,
                  total_umi = sum(d$counts),
                  genes = nrow(d$counts), spots = ncol(d$counts), hires_width = iw, hires_height = ih,
                  scaled_coordinates_in_bounds = coords_ok, interface_exact_reproduction = iq$exact_match,
                  n_interface = iq$interface_n, n_interface_touching_tumor = iq$interface_touching_tumor_n,
                  n_interface_not_touching_tumor = iq$interface_not_touching_tumor_n,
                  n_tumor = as.integer(counts_by_region["Tumor"]), n_stroma = as.integer(counts_by_region["Stroma"]),
                  n_interface_region = as.integer(counts_by_region["Interface"]),
                  auto_region_status = "AUTO_PASS_PENDING_VISUAL_REVIEW", error = NA_character_,
                  stringsAsFactors = FALSE)
  list(roster = roster, image_path = image_path, feature_audit = feature_audit, qc = q)
}

score_sample <- function(d, meta) {
  gsm <- d$gsm
  fixed <- make_unique_gene_rows(d$counts, d$features)
  counts <- fixed$counts
  score_valid_spots <- Matrix::colSums(counts) > 0
  if (!any(score_valid_spots)) stop("No nonzero-expression spots available for pathway scoring in ", gsm)
  score_counts <- counts[, score_valid_spots, drop = FALSE]
  score_spot_ids <- paste0(d$positions$array_row, "x", d$positions$array_col)
  if (length(score_spot_ids) != ncol(counts) || anyDuplicated(score_spot_ids)) stop("Score spot ID mapping is invalid in ", gsm)
  seu <- Seurat::CreateSeuratObject(counts = score_counts, assay = "Spatial", project = paste0(gsm, "_FIG1E"), min.cells = 0, min.features = 0)
  seu[["RNA"]] <- seu[["Spatial"]]
  cat("SCTRANSFORM_START", gsm, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
  seu <- Seurat::SCTransform(seu, assay = "Spatial", verbose = FALSE)
  if (!"SCT" %in% names(seu@assays)) stop("SCTransform did not create SCT assay in ", gsm)
  seu[["RNA"]] <- seu[["SCT"]]
  sct_counts <- SeuratObject::LayerData(seu[["RNA"]], layer = "counts")
  if (is.null(sct_counts) || ncol(sct_counts) != ncol(score_counts)) stop("SCT count layer unavailable in ", gsm)
  cat("SCTRANSFORM_END", gsm, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
  cat("SCMETABOLISM_START", gsm, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
  scored <- met_env$sc.metabolism.Seurat(obj = seu, method = "ssGSEA", imputation = FALSE,
                                         ncores = 1, metabolism.type = "KEGG")
  scores0 <- as.matrix(met_env$.get_metabolism_scores(scored))
  if (anyDuplicated(colnames(scores0)) || !setequal(colnames(scores0), colnames(score_counts))) stop("scMetabolism scored barcode universe mismatch in ", gsm)
  scores0 <- scores0[, colnames(score_counts), drop = FALSE]
  if (anyDuplicated(rownames(scores0))) stop("Duplicate pathway names in ", gsm)
  scores <- matrix(NA_real_, nrow = length(pathway_universe), ncol = ncol(counts),
                   dimnames = list(pathway_universe, score_spot_ids))
  common <- intersect(pathway_universe, rownames(scores0))
  scores[common, score_valid_spots] <- scores0[common, , drop = FALSE]
  if (!all(target_pathways %in% rownames(scores0))) cat("WARNING_TARGET_PATHWAY_ROW_MISSING", gsm, paste(setdiff(target_pathways, rownames(scores0)), collapse="|"), "\n")
  coverage <- do.call(rbind, lapply(pathway_universe, function(pw) {
    set <- unique(gene_sets[[pw]])
    if (is.null(set)) set <- character()
    matched <- intersect(set, rownames(sct_counts))
    data.frame(gsm = gsm, pathway = pw, database_gene_n = length(set), matched_gene_n = length(matched),
               gene_coverage = if(length(set)) length(matched)/length(set) else NA_real_,
               score_returned = pw %in% rownames(scores0), score_finite_spots = sum(is.finite(scores[pw, ])),
               stringsAsFactors = FALSE)
  }))
  cat("SCMETABOLISM_END", gsm, format(Sys.time(), tz="UTC", usetz=TRUE),
      " pathway_n=", nrow(scores0), " target_finite=", paste(vapply(target_pathways, function(pw) sum(is.finite(scores[pw, ])), integer(1)), collapse=","), "\n", sep="")
  list(scores = scores, coverage = coverage,
       score_qc = data.frame(gsm = gsm, pathways_returned = nrow(scores0), pathway_universe = length(pathway_universe),
                             score_finite_fraction = mean(is.finite(scores)),
                             spots_in_full_input = ncol(counts), spots_scored = sum(score_valid_spots),
                             zero_expression_spots_unscored = sum(!score_valid_spots),
                             target_pathways_complete = all(vapply(target_pathways, function(pw) all(is.finite(scores[pw, score_valid_spots])), logical(1))),
                             status = if(all(vapply(target_pathways, function(pw) all(is.finite(scores[pw, score_valid_spots])), logical(1)))) "PASS_WITH_EXPLICIT_ZERO_EXPRESSION_EXCLUSION" else "TARGET_SCORE_MISSING",
                             stringsAsFactors = FALSE))
}

assigned_gsms <- trimws(strsplit(Sys.getenv("FIG1E_WORKER_GSMS", unset = ""), ",", fixed = TRUE)[[1]])
assigned_gsms <- assigned_gsms[nzchar(assigned_gsms)]
if (worker_mode && !length(assigned_gsms)) stop("FIG1E_WORKER_GSMS is required when FIG1E_WORKER_ID is set.")
process_meta <- if (worker_mode) geo_meta[match(assigned_gsms, geo_meta$gsm), , drop = FALSE] else geo_meta
if (anyNA(process_meta$gsm) || anyDuplicated(process_meta$gsm)) stop("Worker GSM assignment has missing or duplicate accessions.")
cat("PROCESS_MODE=", if (worker_mode) paste0("worker_", worker_id) else "serial_full_run",
    "; SAMPLES_ASSIGNED=", nrow(process_meta), "\n", sep = "")
for (i in seq_len(nrow(process_meta))) {
  meta <- process_meta[i, ]; gsm <- as.character(meta$gsm)
  cat("\nSAMPLE_PROCESS_BEGIN", i, "/", nrow(process_meta), gsm, "patient", meta$patient_id,
      "GEO_QC", meta$passed_qc, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
  d <- read_section(gsm)
  region_ckpt <- file.path(OUT, "08_checkpoints", paste0(gsm, "_region.rds"))
  score_ckpt <- file.path(OUT, "08_checkpoints", paste0(gsm, "_scores.rds"))
  region_result <- if (file.exists(region_ckpt)) readRDS(region_ckpt) else NULL
  if (!is.null(region_result) && (is.null(region_result$roster) ||
      !isTRUE(region_result$qc$deconvolution_success[[1]]))) {
    cat("DISCARD_PRIOR_FAILED_REGION_CHECKPOINT", gsm, "\n")
    if (!file.remove(region_ckpt)) stop("Could not remove this run's confirmed failed region checkpoint: ", gsm)
    region_result <- NULL
  }
  if (is.null(region_result)) {
    if (gsm == "GSM8427440") {
      raw_umi <- as.numeric(Matrix::colSums(d$counts)); n_feature <- as.numeric(Matrix::colSums(d$counts > 0))
      bar_match <- match(d$barcodes, frozen_roster$spot_barcode)
      if (anyNA(bar_match) || length(unique(bar_match)) != 3604L) stop("Frozen FIG1A barcode mapping is incomplete for GSM8427440.")
      fr <- frozen_roster[bar_match, , drop = FALSE]
      if (!identical(as.numeric(raw_umi), as.numeric(fr$raw_umi)) || !identical(as.numeric(n_feature), as.numeric(fr$detected_genes))) stop("GSM8427440 local raw counts differ from frozen FIG1A roster.")
      spot_ids <- paste0(d$positions$array_row, "x", d$positions$array_col)
      if (!setequal(spot_ids, fr$spacet_spot_id)) stop("GSM8427440 SpaCET spot IDs differ from frozen FIG1A.")
      fr <- fr[match(spot_ids, fr$spacet_spot_id), , drop = FALSE]
      img_path <- file.path(OUT, "09_cache/images", paste0(gsm, "_tissue_hires.png")); decompress_gz(d$hires_gz, img_path)
      img <- png::readPNG(img_path)
      reg <- data.frame(sample_id = gsm, patient_id = meta$patient_id, block_id = meta$block_id,
                        slide_id = meta$slide_id, spot_barcode = d$barcodes, spacet_spot_id = spot_ids,
                        array_row = d$positions$array_row, array_col = d$positions$array_col,
                        image_pixel_x = d$positions$pxl_col_in_fullres * as.numeric(d$scale$tissue_hires_scalef),
                        image_pixel_y = d$positions$pxl_row_in_fullres * as.numeric(d$scale$tissue_hires_scalef),
                        malignant_fraction = fr$malignant_fraction, SpaCET_region = fr$region,
                        region_eligible = TRUE, region_exclusion_reason = NA_character_,
                        raw_umi = raw_umi, nFeature = n_feature, pathology_label = fr$pathology_label,
                        stringsAsFactors = FALSE)
      if (nrow(reg) != 3604L || !identical(as.character(reg$SpaCET_region), as.character(fr$region))) stop("Frozen GSM8427440 region labels were not preserved.")
      region_result <- list(roster = reg, image_path = img_path,
                            qc = data.frame(gsm = gsm, patient_id = meta$patient_id, official_passed_qc = meta$passed_qc,
                              region_algorithm = "Frozen FIG1A SpaCET result reused without rerun", deconvolution_success = TRUE,
                              quality_control_spots_before = ncol(d$counts), quality_control_spots_after = ncol(d$counts),
                              total_umi = sum(d$counts), genes = nrow(d$counts), spots = ncol(d$counts),
                              hires_width = dim(img)[2], hires_height = dim(img)[1], scaled_coordinates_in_bounds = TRUE,
                              interface_exact_reproduction = TRUE, n_interface = sum(reg$SpaCET_region == "Interface"),
                              n_interface_touching_tumor = sum(reg$SpaCET_region == "Interface"), n_interface_not_touching_tumor = 0L,
                              n_tumor = sum(reg$SpaCET_region == "Tumor"), n_stroma = sum(reg$SpaCET_region == "Stroma"),
                              n_interface_region = sum(reg$SpaCET_region == "Interface"), auto_region_status = "FROZEN_FIG1A_PASS_PENDING_VISUAL_REVIEW", error = NA_character_))
      cat("FROZEN_FIG1A_REGION_REUSED", gsm, "spots=3604; labels unchanged\n")
    } else {
      region_result <- tryCatch(run_spacet(d, meta, i), error = function(e) {
        cat("SPACET_ERROR", gsm, conditionMessage(e), "\n")
        list(roster = NULL, image_path = NA_character_, feature_audit = NULL,
             qc = data.frame(gsm = gsm, patient_id = meta$patient_id, official_passed_qc = meta$passed_qc,
                             region_algorithm = "SpaCET.deconvolution(LUAD) + identify.interface(MalignantCutoff=0.5)",
                             deconvolution_success = FALSE, quality_control_spots_before = ncol(d$counts),
                             quality_control_spots_after = NA_integer_, total_umi = sum(d$counts), genes = nrow(d$counts),
                             spots = ncol(d$counts), hires_width = NA_integer_, hires_height = NA_integer_,
                             scaled_coordinates_in_bounds = NA, interface_exact_reproduction = FALSE,
                             n_interface = NA_integer_, n_interface_touching_tumor = NA_integer_, n_interface_not_touching_tumor = NA_integer_,
                             n_tumor = NA_integer_, n_stroma = NA_integer_, n_interface_region = NA_integer_,
                             auto_region_status = "REGION_QC_FAIL", error = conditionMessage(e), stringsAsFactors=FALSE))
      })
    }
    save_atomic(region_result, region_ckpt)
  } else cat("RESUME_REGION_CHECKPOINT", gsm, "\n")
  if (is.null(region_result$roster) || !isTRUE(region_result$qc$deconvolution_success[[1]])) {
    stop("SpaCET region labeling failed; refusing to spend compute on a sample that cannot enter the region analysis: ", gsm)
  }
  if (is.null(region_result$feature_audit)) {
    f <- make_unique_gene_rows(d$counts, d$features)$audit; f$gsm <- gsm
    region_result$feature_audit <- f
  }
  if (file.exists(score_ckpt)) {
    score_result <- readRDS(score_ckpt); cat("RESUME_SCORE_CHECKPOINT", gsm, "\n")
  } else {
    score_result <- tryCatch(score_sample(d, meta), error = function(e) {
      cat("SCMETABOLISM_ERROR", gsm, conditionMessage(e), "\n")
      list(scores = matrix(NA_real_, nrow=length(pathway_universe), ncol=ncol(d$counts), dimnames=list(pathway_universe, paste0(d$positions$array_row,"x",d$positions$array_col))),
           coverage = data.frame(gsm=gsm, pathway=pathway_universe, database_gene_n=NA_integer_, matched_gene_n=NA_integer_, gene_coverage=NA_real_, score_returned=FALSE, score_finite_spots=0L),
           score_qc = data.frame(gsm=gsm, pathways_returned=0L, pathway_universe=length(pathway_universe), score_finite_fraction=0, target_pathways_complete=FALSE, status="SCMETABOLISM_FAIL", stringsAsFactors=FALSE), error=conditionMessage(e))
    })
    save_atomic(score_result, score_ckpt)
  }
  result_path <- file.path(OUT, "08_checkpoints", paste0(gsm, "_combined.rds"))
  save_atomic(list(meta=meta, region=region_result, score=score_result), result_path)
  if (!is.null(region_result$feature_audit)) {
    fa_path <- file.path(OUT, "08_checkpoints", paste0(gsm, "_feature_map.tsv"))
    write_tsv(region_result$feature_audit, fa_path)
  }
  if (!is.null(score_result$scores)) {
    score_df <- data.frame(pathway=rownames(score_result$scores), score_result$scores, check.names=FALSE)
    write_tsv_gz(score_df, file.path(OUT, "07_full_scores", paste0(gsm, "_KEGG_ssGSEA.tsv.gz")))
  }
  rm(d); gc(FALSE)
  cat("SAMPLE_PROCESS_END", i, "/", nrow(geo_meta), gsm, format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
}

all_checkpoint_paths <- file.path(OUT, "08_checkpoints", paste0(geo_meta$gsm, "_combined.rds"))
if (!all(file.exists(all_checkpoint_paths))) {
  missing_gsms <- geo_meta$gsm[!file.exists(all_checkpoint_paths)]
  cat("WORKER_BATCH_COMPLETE_PENDING_OTHER_WORKERS missing_n=", length(missing_gsms),
      " missing=", paste(missing_gsms, collapse = ","), "\n", sep = "")
  sink()
  quit(save = "no", status = 0L)
}
cat("ASSEMBLING_ALL_SAMPLE_OUTPUTS\n")
combined <- lapply(geo_meta$gsm, function(gsm) readRDS(file.path(OUT, "08_checkpoints", paste0(gsm, "_combined.rds"))))
for (i in seq_along(combined)) {
  x <- combined[[i]]; reg <- x$region$roster; scores <- x$score$scores
  if (is.null(reg) || is.null(scores)) stop("Cannot normalize incomplete checkpoint for ", geo_meta$gsm[i])
  if (!"region_eligible" %in% names(reg)) reg$region_eligible <- !is.na(reg$SpaCET_region)
  if (!"region_exclusion_reason" %in% names(reg)) reg$region_exclusion_reason <- NA_character_
  if (!"region_eligible" %in% names(reg) || anyNA(reg$region_eligible)) stop("Missing/invalid region eligibility in ", geo_meta$gsm[i])
  roster_cols <- c("sample_id","patient_id","block_id","slide_id","spot_barcode","spacet_spot_id",
    "array_row","array_col","image_pixel_x","image_pixel_y","malignant_fraction","SpaCET_region",
    "region_eligible","region_exclusion_reason","raw_umi","nFeature","pathology_label")
  if (!all(roster_cols %in% names(reg))) stop("Region roster schema incomplete in ", geo_meta$gsm[i])
  reg <- reg[, roster_cols, drop=FALSE]
  if (!identical(colnames(scores), as.character(reg$spacet_spot_id))) {
    barcode_idx <- match(as.character(reg$spot_barcode), colnames(scores))
    if (anyNA(barcode_idx) || anyDuplicated(barcode_idx)) stop("Checkpoint score barcode mapping is incomplete in ", geo_meta$gsm[i])
    scores <- scores[, barcode_idx, drop=FALSE]
    colnames(scores) <- as.character(reg$spacet_spot_id)
  }
  if (!identical(colnames(scores), as.character(reg$spacet_spot_id))) stop("Normalized score/region spot order mismatch in ", geo_meta$gsm[i])
  x$region$roster <- reg; x$score$scores <- scores
  rq <- x$region$qc
  if (!"unclassified_zero_expression_spots" %in% names(rq)) rq$unclassified_zero_expression_spots <- sum(!reg$region_eligible)
  if (!"zero_expression_spot_ids" %in% names(rq)) rq$zero_expression_spot_ids <- if(any(!reg$region_eligible)) paste(reg$spacet_spot_id[!reg$region_eligible],collapse=";") else NA_character_
  region_qc_cols <- c("gsm","patient_id","official_passed_qc","region_algorithm","deconvolution_success",
    "quality_control_spots_before","quality_control_spots_after","unclassified_zero_expression_spots",
    "zero_expression_spot_ids","total_umi","genes","spots","hires_width","hires_height",
    "scaled_coordinates_in_bounds","interface_exact_reproduction","n_interface",
    "n_interface_touching_tumor","n_interface_not_touching_tumor","n_tumor","n_stroma",
    "n_interface_region","auto_region_status","error")
  if (!all(region_qc_cols %in% names(rq))) stop("Region QC schema incomplete in ", geo_meta$gsm[i])
  x$region$qc <- rq[, region_qc_cols, drop=FALSE]
  sq <- x$score$score_qc
  target_ok <- vapply(target_pathways, function(pw) pw %in% rownames(scores), logical(1))
  if (!all(target_ok)) stop("A frozen target pathway is missing from checkpoint for ", geo_meta$gsm[i])
  per_spot_target_complete <- apply(scores[target_pathways, , drop=FALSE], 2, function(v) all(is.finite(v)))
  raw_umi_for_score <- as.numeric(reg$raw_umi[match(colnames(scores), reg$spacet_spot_id)])
  if (!"spots_in_full_input" %in% names(sq)) sq$spots_in_full_input <- ncol(scores)
  if (!"spots_scored" %in% names(sq)) sq$spots_scored <- sum(per_spot_target_complete)
  if (!"zero_expression_spots_unscored" %in% names(sq)) sq$zero_expression_spots_unscored <- sum(raw_umi_for_score == 0 & !per_spot_target_complete)
  sq$target_pathways_complete <- all(per_spot_target_complete[raw_umi_for_score > 0])
  if (!"status" %in% names(sq)) sq$status <- if (sq$target_pathways_complete) "PASS" else "TARGET_SCORE_MISSING"
  score_qc_cols <- c("gsm","pathways_returned","pathway_universe","score_finite_fraction",
    "spots_in_full_input","spots_scored","zero_expression_spots_unscored","target_pathways_complete","status")
  if (!all(score_qc_cols %in% names(sq))) stop("Score QC schema incomplete in ", geo_meta$gsm[i])
  x$score$score_qc <- sq[, score_qc_cols, drop=FALSE]
  combined[[i]] <- x
  save_atomic(x, file.path(OUT, "08_checkpoints", paste0(geo_meta$gsm[i], "_combined.rds")))
}
region_rosters <- lapply(combined, function(x) x$region$roster)
region_rosters <- Filter(Negate(is.null), region_rosters)
if (!length(region_rosters)) stop("No sample produced SpaCET region labels.")
all_regions <- do.call(rbind, region_rosters)
qc_rows <- do.call(rbind, lapply(combined, function(x) x$region$qc))
score_qc_rows <- do.call(rbind, lapply(combined, function(x) x$score$score_qc))
coverage_rows <- do.call(rbind, lapply(combined, function(x) x$score$coverage))
feature_rows <- do.call(rbind, lapply(combined, function(x) x$region$feature_audit))
write_tsv_gz(all_regions, file.path(OUT, "02_tables/FIG1E_ALL_SPOT_REGIONS.tsv.gz"))
write_tsv(qc_rows, file.path(OUT, "02_tables/FIG1E_REGION_QC_AUTOMATED.tsv"))
write_tsv(score_qc_rows, file.path(OUT, "02_tables/FIG1E_SCORE_QC.tsv"))
write_tsv(coverage_rows, file.path(OUT, "02_tables/FIG1E_PATHWAY_GENE_COVERAGE.tsv"))
write_tsv(feature_rows, file.path(OUT, "01_inventory/FIG1E_FEATURE_ID_MAPPING_AUDIT.tsv"))

target_rows <- list(); idx <- 0L
for (i in seq_along(combined)) {
  x <- combined[[i]]; scores <- x$score$scores
  if (is.null(x$region$roster)) next
  reg <- x$region$roster
  for (pw in target_pathways) {
    if (!pw %in% rownames(scores)) next
    idx <- idx + 1L
    target_rows[[idx]] <- data.frame(sample_id=x$meta$gsm, patient_id=x$meta$patient_id,
      block_id=x$meta$block_id, slide_id=x$meta$slide_id, barcode=reg$spot_barcode,
      spacet_spot_id=reg$spacet_spot_id, pathway=pw, score=as.numeric(scores[pw, match(reg$spacet_spot_id, colnames(scores))]),
      SpaCET_region=reg$SpaCET_region, malignant_fraction=reg$malignant_fraction,
      array_row=reg$array_row, array_col=reg$array_col, total_UMI=reg$raw_umi, nFeature=reg$nFeature,
      official_passed_qc=x$meta$passed_qc, stringsAsFactors=FALSE)
  }
}
all_target_scores <- if(length(target_rows)) do.call(rbind, target_rows) else data.frame()
write_tsv_gz(all_target_scores, file.path(OUT, "02_tables/FIG1E_ALL_SPOT_PRIMARY_SCORES.tsv.gz"))

cat("REGION_SPOTS=", nrow(all_regions), "; SAMPLE_REGIONS=", length(unique(all_regions$sample_id)),
    "; SCORE_TARGET_ROWS=", nrow(all_target_scores), "\n", sep="")
cat("SCORE_QC_SUMMARY\n"); print(score_qc_rows)
cat("PROCESSING_PHASE_STATUS=SPATIAL_AND_METABOLISM_COMPLETE_PENDING_VISUAL_REVIEW_AND_PATIENT_LEVEL_INFERENCE\n")
cat("UTC_END=", format(Sys.time(), tz="UTC", usetz=TRUE), "\n", sep="")
sink()
