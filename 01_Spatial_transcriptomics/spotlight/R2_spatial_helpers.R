R2_RAW_ROOT <- "external_data/KPY_FIG1A_RAW_20261021T114059Z"
R2_R1_ALIAS <- "external_data/KPY_FIG4A_OUT_20261028T233836Z"

r2_find_one <- function(path, pattern) {
  z <- list.files(path, pattern = pattern, full.names = TRUE)
  if (length(z) != 1L) stop("Expected one input matching ", pattern, " in ", path, "; found ", length(z))
  z
}

r2_read_spatial_inputs <- function() {
  root <- R2_ROOT
  mapping <- r2_read_tsv(file.path(root, "01_inputs", "SPATIAL_SECTION_PATIENT_MAPPING.tsv"), colClasses = "character")
  mapping$in_tissue_spots <- as.integer(mapping$in_tissue_spots)
  if (nrow(mapping) != 15L || length(unique(mapping$patient_id)) != 13L || any(mapping$gsm == "GSM8427435")) {
    stop("Frozen spatial section map must contain 15 QC-passing sections / 13 patients, excluding GSM8427435.")
  }
  genes <- r2_load_genes()
  feature_map <- r2_read_tsv(file.path(root, "01_inputs", "SPATIAL_FEATURE_ID_MAP.tsv"), colClasses = "character")
  cov <- r2_read_gz_tsv(file.path(root, "01_inputs", "SPATIAL_SPOT_COVARIATES.tsv.gz"), colClasses = "character")
  if (nrow(cov) != 41570L || anyDuplicated(paste(cov$sample_id, cov$spot_barcode, sep = "::"))) {
    stop("Frozen spot covariate table must be one row per 41,570 in-tissue spot.")
  }
  list(mapping = mapping, genes = genes, feature_map = feature_map, covariates = cov)
}

r2_read_one_section <- function(gsm, patient_id, n_expected, section_mapping, genes, feature_map, covariates) {
  expr_dir <- file.path(R2_RAW_ROOT, "expression", gsm)
  spat_dir <- file.path(R2_RAW_ROOT, "spatial", gsm)
  matrix_path <- r2_find_one(expr_dir, "_matrix\\.mtx\\.gz$")
  features_path <- r2_find_one(expr_dir, "_features\\.tsv\\.gz$")
  barcodes_path <- r2_find_one(expr_dir, "_barcodes\\.tsv\\.gz$")
  positions_path <- r2_find_one(spat_dir, "_tissue_positions_list\\.csv\\.gz$")
  scalefactors_path <- r2_find_one(spat_dir, "_scalefactors_json\\.json\\.gz$")
  fmap <- feature_map[feature_map$gsm == gsm, , drop = FALSE]
  if (nrow(fmap) != nrow(genes) || anyDuplicated(fmap$gene_symbol) || anyDuplicated(fmap$feature_id)) {
    stop("Canonical gene-to-feature map is incomplete or nonunique for ", gsm)
  }
  feature_con <- gzfile(features_path, open = "rt")
  features <- utils::read.delim(feature_con, header = FALSE, sep = "\t", quote = "",
                                stringsAsFactors = FALSE, check.names = FALSE)
  close(feature_con)
  feature_ids <- as.character(features[[1]])
  ids_by_gene <- fmap$feature_id[match(genes$gene_symbol, fmap$gene_symbol)]
  if (anyNA(ids_by_gene)) stop("Spatial canonical feature map misses model genes for ", gsm)
  matrix_rows <- match(ids_by_gene, feature_ids)
  if (anyNA(matrix_rows) || anyDuplicated(matrix_rows)) stop("Feature IDs fail to map uniquely to matrix rows for ", gsm)
  barcode_con <- gzfile(barcodes_path, open = "rt")
  barcodes <- readLines(barcode_con, warn = FALSE)
  close(barcode_con)
  count_con <- gzfile(matrix_path, open = "rt")
  full_counts <- Matrix::readMM(count_con)
  close(count_con)
  if (nrow(full_counts) != nrow(features) || ncol(full_counts) != length(barcodes)) {
    stop("Expression matrix dimensions disagree with feature/barcode tables for ", gsm)
  }
  position_con <- gzfile(positions_path, open = "rt")
  position <- utils::read.csv(position_con, header = FALSE, stringsAsFactors = FALSE)
  close(position_con)
  if (ncol(position) != 6L) stop("Unexpected Space Ranger positions schema for ", gsm)
  names(position) <- c("barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres")
  pidx <- match(barcodes, position$barcode)
  if (anyNA(pidx) || anyDuplicated(barcodes) || anyDuplicated(position$barcode)) stop("Barcode-position mapping is incomplete/nonunique for ", gsm)
  position <- position[pidx, , drop = FALSE]
  if (nrow(position) != n_expected || any(position$in_tissue != 1L)) stop("Spot roster differs from frozen in-tissue section size for ", gsm)

  counts <- methods::as(full_counts[matrix_rows, , drop = FALSE], "CsparseMatrix")
  rownames(counts) <- genes$gene_symbol
  spot_ids <- paste(gsm, barcodes, sep = "::")
  colnames(counts) <- spot_ids
  if (any(!is.finite(counts@x)) || any(counts@x < 0) || any(abs(counts@x - round(counts@x)) > 1e-8)) {
    stop("Spatial model counts are not finite nonnegative integers for ", gsm)
  }
  cov_key <- paste(covariates$sample_id, covariates$spot_barcode, sep = "::")
  cov_idx <- match(spot_ids, cov_key)
  if (anyNA(cov_idx) || anyDuplicated(cov_key[cov_idx])) stop("Frozen region/upKpy covariates fail one-to-one barcode linkage for ", gsm)
  cv <- covariates[cov_idx, , drop = FALSE]
  if (any(as.character(cv$patient_id) != as.character(patient_id))) stop("Patient ID mismatch between spatial map and frozen covariate roster for ", gsm)

  sf_con <- gzfile(scalefactors_path, open = "rt")
  sf <- jsonlite::fromJSON(paste(readLines(sf_con, warn = FALSE), collapse = ""))
  close(sf_con)
  if (is.null(sf$tissue_hires_scalef)) stop("No tissue_hires_scalef in ", gsm)
  image_path <- file.path(R2_R1_ALIAS, "07_objects", "image_cache", paste0(gsm, "_tissue_hires_image.png"))
  if (!file.exists(image_path)) stop("Frozen cached H&E image missing: ", image_path)
  image <- png::readPNG(image_path, native = FALSE)
  height <- dim(image)[1]
  width <- dim(image)[2]
  image_x <- as.numeric(position$pxl_col_in_fullres) * as.numeric(sf$tissue_hires_scalef)
  image_y <- as.numeric(position$pxl_row_in_fullres) * as.numeric(sf$tissue_hires_scalef)
  if (any(!is.finite(image_x) | !is.finite(image_y) | image_x < 0 | image_y < 0 | image_x > width | image_y > height)) {
    stop("Spatial coordinate falls outside frozen hires image for ", gsm)
  }
  spots <- data.frame(
    section_id = gsm, sample_id = gsm, patient_id = as.character(patient_id),
    source_sample_id = as.character(section_mapping$sample_id),
    block_id = as.character(section_mapping$block_id),
    slide_id = as.character(section_mapping$slide_id),
    spot_barcode = barcodes, spot_id = spot_ids,
    spatial_x = image_x, spatial_y = image_y,
    array_row = position$array_row, array_col = position$array_col,
    nUMI = as.numeric(Matrix::colSums(full_counts)),
    nUMI_model_genes = as.numeric(Matrix::colSums(counts)),
    nFeature_model_genes = as.numeric(Matrix::colSums(counts > 0)),
    in_tissue = as.integer(position$in_tissue),
    tissue_region = as.character(cv$SpaCET_region),
    pathology_label = as.character(cv$pathology_label),
    SpaCET_malignant_fraction = as.numeric(cv$malignant_fraction),
    frozen_upKpy_AUCell_314 = as.numeric(cv$AUCell_upKpy_314),
    frozen_upKpy_UCell_314_QC = as.character(cv$UCell_upKpy_314_QC),
    zero_count_spot = Matrix::colSums(full_counts) == 0,
    image_width_px = width, image_height_px = height,
    hires_scale = as.numeric(sf$tissue_hires_scalef),
    image_path = image_path,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  list(counts = counts, spots = spots)
}

r2_read_all_spatial_sections <- function() {
  inp <- r2_read_spatial_inputs()
  sections <- vector("list", nrow(inp$mapping))
  names(sections) <- inp$mapping$gsm
  for (i in seq_len(nrow(inp$mapping))) {
    m <- inp$mapping[i, , drop = FALSE]
    sections[[i]] <- r2_read_one_section(as.character(m$gsm), as.character(m$patient_id),
      as.integer(m$in_tissue_spots), m, inp$genes, inp$feature_map, inp$covariates)
    cat("READ_SECTION ", m$gsm, " spots=", nrow(sections[[i]]$spots),
        " genes=", nrow(sections[[i]]$counts), " patient=", m$patient_id, "\n", sep = "")
  }
  list(sections = sections, mapping = inp$mapping, genes = inp$genes)
}
