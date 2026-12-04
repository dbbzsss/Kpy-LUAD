options(stringsAsFactors = FALSE, scipen = 99)
.libPaths(c("external_data/KPY_FIG1A_20261021T114059Z", .libPaths()))

out_root <- "external_data/KPY_FIG1A_OUT_20261021T114059Z"
source_root <- "external_data/KPY_FIG1A_RAW_20261021T114059Z"
sc2a_root <- "external_data/KPY_FIG1A_SC2A_20261021T114059Z"
for (d in c("01_inventory", "02_results/tables", "02_results/figures",
            "02_results/objects", "02_results/input_cache", "03_scripts", "04_logs")) {
  dir.create(file.path(out_root, d), recursive = TRUE, showWarnings = FALSE)
}
log_file <- file.path(out_root, "04_logs/01_FIG1A_RUN_LOG.txt")
sink(log_file, split = TRUE)
cat("KPY-FIG1A single-section SpaCET analysis\n")
cat("UTC_START=", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat("R_VERSION=", R.version.string, "\n", sep = "")
cat("SPACET_VERSION=", as.character(utils::packageVersion("SpaCET")), "\n", sep = "")
cat("LIB_PATHS=\n"); print(.libPaths())

needed <- c("SpaCET", "Matrix", "jsonlite", "png", "ggplot2", "patchwork", "scales")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required packages missing: ", paste(missing, collapse = ", "))

find_one <- function(path, pattern) {
  z <- list.files(path, pattern = pattern, full.names = TRUE)
  if (length(z) != 1L) stop("Expected one file matching ", pattern, " in ", path,
                             "; found ", length(z))
  z[[1]]
}
write_tsv <- function(x, path) {
  utils::write.table(x, file = path, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = TRUE, na = "NA", fileEncoding = "UTF-8")
}
write_tsv_gz <- function(x, path) {
  con <- gzfile(path, open = "wt", compression = 6)
  utils::write.table(x, file = con, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = TRUE, na = "NA")
  close(con)
}
decompress_gz <- function(src, dest) {
  if (file.exists(dest)) return(invisible(dest))
  con_in <- gzfile(src, open = "rb")
  con_out <- file(dest, open = "wb")
  repeat {
    b <- readBin(con_in, what = "raw", n = 1024L * 1024L)
    if (!length(b)) break
    writeBin(b, con_out)
  }
  close(con_in); close(con_out)
  dest
}

sample_id <- "GSM8427440"
sample_name <- "LM_SD_1216_12"
patient_id <- "13034"
slide_id <- "SNV10N16-323-D"
asset_manifest_path <- file.path(sc2a_root, "01_GSE273378_ASSET_MANIFEST.tsv")
asset_manifest <- read.delim(asset_manifest_path, check.names = FALSE, stringsAsFactors = FALSE)
first_name_raw <- charToRaw(names(asset_manifest)[1])
if (length(first_name_raw) >= 3L && identical(as.integer(first_name_raw[1:3]), c(239L, 187L, 191L))) {
  names(asset_manifest)[1] <- rawToChar(first_name_raw[-(1:3)])
  Encoding(names(asset_manifest)[1]) <- "UTF-8"
}
if (!"GSM_ID" %in% names(asset_manifest) || nrow(asset_manifest) != 16L) {
  stop("GSE273378 existing candidate manifest failed schema/row-count validation before analysis.")
}
expr_dir <- file.path(source_root, "expression", sample_id)
spatial_dir <- file.path(source_root, "spatial", sample_id)
annotation_dir <- file.path(source_root, "annotations", sample_id)
matrix_path <- find_one(expr_dir, "matrix.mtx.gz$")
features_path <- find_one(expr_dir, "features.tsv.gz$")
barcodes_path <- find_one(expr_dir, "barcodes.tsv.gz$")
positions_path <- find_one(spatial_dir, "positions_list.csv.gz$")
scalefactors_path <- find_one(spatial_dir, "scalefactors_json.json.gz$")
hires_gz_path <- find_one(spatial_dir, "tissue_hires_image.png.gz$")
pathology_path <- find_one(annotation_dir, "pathology.csv.gz$")
hires_path <- file.path(out_root, "02_results/input_cache/GSM8427440_tissue_hires_image.png")
decompress_gz(hires_gz_path, hires_path)

cat("\nSOURCE_FILES\n")
print(data.frame(role = c("matrix", "features", "barcodes", "positions", "scalefactors",
                          "tissue_hires_image", "pathology"),
                 path = c(matrix_path, features_path, barcodes_path, positions_path,
                          scalefactors_path, hires_gz_path, pathology_path),
                 bytes = file.info(c(matrix_path, features_path, barcodes_path, positions_path,
                                     scalefactors_path, hires_gz_path, pathology_path))$size))

con <- gzfile(features_path, "rt")
features <- read.delim(con, header = FALSE, sep = "\t", quote = "", stringsAsFactors = FALSE)
close(con)
con <- gzfile(barcodes_path, "rt"); barcodes <- readLines(con, warn = FALSE); close(con)
con <- gzfile(matrix_path, "rt"); counts <- Matrix::readMM(con); close(con)
if (ncol(features) < 2L || nrow(counts) != nrow(features) || ncol(counts) != length(barcodes)) {
  stop("Matrix/features/barcode dimensions do not agree.")
}
rownames(counts) <- features[[2]]
colnames(counts) <- barcodes
raw_total_umi <- sum(counts)
raw_spot_umi <- Matrix::colSums(counts)
raw_spot_genes <- Matrix::colSums(counts > 0)

con <- gzfile(positions_path, "rt")
positions <- read.csv(con, header = FALSE, stringsAsFactors = FALSE)
close(con)
if (ncol(positions) != 6L) stop("Unexpected tissue positions schema.")
names(positions) <- c("barcode", "in_tissue", "array_row", "array_col",
                      "pxl_row_in_fullres", "pxl_col_in_fullres")
con <- gzfile(scalefactors_path, "rt"); scale_json <- paste(readLines(con, warn = FALSE), collapse = ""); close(con)
sf <- jsonlite::fromJSON(scale_json)
if (!"tissue_hires_scalef" %in% names(sf)) stop("Missing tissue_hires_scalef.")
pos_idx <- match(barcodes, positions$barcode)
if (anyNA(pos_idx)) stop("At least one expression barcode is absent from tissue positions.")
pos_for_counts <- positions[pos_idx, , drop = FALSE]
if (!all(pos_for_counts$in_tissue == 1L)) stop("Expression matrix contains spots not marked in_tissue=1.")
if (anyDuplicated(barcodes) || anyDuplicated(positions$barcode)) stop("Duplicate barcode detected.")
spot_names <- paste0(pos_for_counts$array_row, "x", pos_for_counts$array_col)
if (anyDuplicated(spot_names)) stop("array_row x array_col IDs are not unique.")
colnames(counts) <- spot_names

# SpaCET's native Visium importer renames barcodes to array_row x array_col for adjacency.
# It also drops duplicate symbols, retaining only the row with greatest total counts.
# Preserve all source UMI values here: make the non-canonical duplicate IDs unique while
# leaving the highest-total row under the canonical symbol, matching SpaCET's reference mapping.
feature_total <- Matrix::rowSums(counts)
gene_symbol <- as.character(features[[2]])
feature_id <- as.character(features[[1]])
object_gene_names <- gene_symbol
duplicate_groups <- split(seq_along(gene_symbol), gene_symbol)
duplicate_groups <- duplicate_groups[lengths(duplicate_groups) > 1L]
duplicate_audit <- data.frame(feature_id = feature_id, gene_symbol = gene_symbol,
                              feature_total_umi = as.numeric(feature_total),
                              object_rowname = object_gene_names,
                              canonical_symbol_for_SpaCET = TRUE,
                              duplicate_policy = "unique symbol; unchanged", stringsAsFactors = FALSE)
if (length(duplicate_groups)) {
  for (g in names(duplicate_groups)) {
    ii <- duplicate_groups[[g]]
    keep <- ii[which.max(feature_total[ii])][1]
    for (j in setdiff(ii, keep)) {
      object_gene_names[j] <- paste0(g, "__DUPLICATE_FEATURE_", feature_id[j])
      duplicate_audit$canonical_symbol_for_SpaCET[j] <- FALSE
      duplicate_audit$duplicate_policy[j] <- "retained counts; ID-suffixed to avoid duplicate symbol mapping"
    }
    duplicate_audit$duplicate_policy[keep] <- "highest-total duplicate kept as canonical symbol (SpaCET rm_duplicates rule)"
  }
}
if (anyDuplicated(object_gene_names)) stop("Feature names remain duplicated after transparent disambiguation.")
rownames(counts) <- object_gene_names
duplicate_audit$object_rowname <- object_gene_names
write_tsv(duplicate_audit, file.path(out_root, "01_inventory/FIG1A_FEATURE_ID_MAPPING_AUDIT.tsv"))

hires <- png::readPNG(hires_path)
img_h <- dim(hires)[1]
img_w <- dim(hires)[2]
image_scale <- as.numeric(sf$tissue_hires_scalef)
pixel_row <- pos_for_counts$pxl_row_in_fullres * image_scale
pixel_col <- pos_for_counts$pxl_col_in_fullres * image_scale
coord_in_bounds <- all(is.finite(pixel_row) & is.finite(pixel_col) &
                       pixel_row >= 0 & pixel_col >= 0 & pixel_row <= img_h & pixel_col <= img_w)
if (!coord_in_bounds) stop("Scaled spot coordinates exceed the hires image bounds.")
spot_coordinates <- data.frame(pixel_row = pixel_row, pixel_col = pixel_col,
                               array_row = pos_for_counts$array_row,
                               array_col = pos_for_counts$array_col,
                               coordinate_x_um = pos_for_counts$array_col * 0.5 * 100,
                               coordinate_y_um = max(pos_for_counts$array_row * 0.5 * sqrt(3) * 100) -
                                                 pos_for_counts$array_row * 0.5 * sqrt(3) * 100,
                               row.names = spot_names, check.names = FALSE)
meta_data <- data.frame(barcode = barcodes, in_tissue = pos_for_counts$in_tissue,
                        row.names = spot_names, stringsAsFactors = FALSE)
if (!identical(colnames(counts), rownames(spot_coordinates)) ||
    !identical(colnames(counts), rownames(meta_data))) stop("Spot IDs do not align exactly.")
if (sum(counts) != raw_total_umi) stop("Raw UMI total changed before SpaCET object construction.")

cat("\nINPUT_QC\n")
cat("matrix_dim=", paste(dim(counts), collapse = "x"), "\n", sep = "")
cat("all_expression_barcodes_in_tissue=", ncol(counts), "\n", sep = "")
cat("all_positions_rows=", nrow(positions), "; positions_in_tissue=", sum(positions$in_tissue == 1), "\n", sep = "")
cat("genes_with_symbols=", length(unique(gene_symbol)), "\n", sep = "")
cat("duplicate_symbol_groups=", length(duplicate_groups), "; duplicate_rows=", sum(lengths(duplicate_groups) - 1L), "\n", sep = "")
cat("raw_total_UMI=", raw_total_umi, "\n", sep = "")
cat("raw_count_values_preserved=TRUE\n")
cat("hires_image_dimensions=", img_w, "x", img_h, "; hires_scale=", image_scale, "\n", sep = "")
cat("scaled_coordinates_in_image_bounds=", coord_in_bounds, "\n", sep = "")
cat("spot_id_example=", spot_names[1], "; original_barcode=", barcodes[1], "\n", sep = "")

cat("\nCONSTRUCT_SPACET_OBJECT\n")
obj <- SpaCET::create.SpaCET.object(counts = counts,
                                    spotCoordinates = spot_coordinates,
                                    metaData = meta_data,
                                    imagePath = hires_path,
                                    platform = "Visium", organism = "human")
if (sum(obj@input$counts) != raw_total_umi) stop("SpaCET object constructor altered total UMI counts.")
if (!identical(colnames(obj@input$counts), spot_names)) stop("SpaCET object changed spot order or identifiers.")
spots_before_qc <- ncol(obj@input$counts)
obj <- SpaCET::SpaCET.quality.control(obj, min.genes = 1)
spots_after_qc <- ncol(obj@input$counts)
if (!identical(colnames(obj@input$counts), spot_names)) stop("QC unexpectedly changed the spot roster.")
if (sum(obj@input$counts) != raw_total_umi) stop("SpaCET QC altered UMI counts.")
cat("spots_before_quality_control=", spots_before_qc, "; spots_after_quality_control=", spots_after_qc, "\n", sep = "")
cat("raw_UMI_conserved_after_constructor_and_QC=TRUE\n")
qc_table <- data.frame(metric = c("spots", "genes", "total_UMI", "median_UMI_per_spot",
                                  "min_UMI_per_spot", "max_UMI_per_spot",
                                  "median_detected_genes_per_spot", "min_detected_genes_per_spot",
                                  "max_detected_genes_per_spot"),
                       value = c(ncol(obj@input$counts), nrow(obj@input$counts), sum(obj@input$counts),
                                 median(Matrix::colSums(obj@input$counts)), min(Matrix::colSums(obj@input$counts)),
                                 max(Matrix::colSums(obj@input$counts)), median(Matrix::colSums(obj@input$counts > 0)),
                                 min(Matrix::colSums(obj@input$counts > 0)), max(Matrix::colSums(obj@input$counts > 0))),
                       stringsAsFactors = FALSE)
write_tsv(qc_table, file.path(out_root, "02_results/tables/FIG1A_INPUT_QC_SUMMARY.tsv"))

cat("\nSPACET_DECONVOLUTION_BEGIN=", format(Sys.time(), tz="UTC", usetz=TRUE), "\n", sep="")
cat("deconvolution_parameters: cancerType=LUAD; coreNo_requested=6; platform=Visium; version=",
    as.character(utils::packageVersion("SpaCET")), "\n", sep = "")
cat("Windows note: SpaCET 1.4.0 source sets coreNo=1 on Windows, regardless of requested coreNo.\n")
obj <- SpaCET::SpaCET.deconvolution(obj, cancerType = "LUAD", coreNo = 6)
cat("SPACET_DECONVOLUTION_END=", format(Sys.time(), tz="UTC",usetz=TRUE), "\n", sep="")
prop <- obj@results$deconvolution$propMat
if (is.null(prop) || !"Malignant" %in% rownames(prop)) stop("SpaCET output lacks Malignant fraction.")
if (!identical(colnames(prop), colnames(obj@input$counts))) stop("Deconvolution spot order differs from input.")
malignant_fraction <- as.numeric(prop["Malignant", ])
names(malignant_fraction) <- colnames(prop)
if (any(!is.finite(malignant_fraction)) || any(malignant_fraction < -1e-8 | malignant_fraction > 1 + 1e-8)) {
  stop("Malignant fraction contains invalid values outside 0-1.")
}

cat("\nSPACET_INTERFACE_BEGIN=", format(Sys.time(),tz="UTC",usetz=TRUE), "\n", sep="")
obj <- SpaCET::SpaCET.identify.interface(obj, MalignantCutoff = 0.5)
cat("SPACET_INTERFACE_END=", format(Sys.time(),tz="UTC",usetz=TRUE), "\n", sep="")
region_matrix <- obj@results$CCI$interface
if (is.null(region_matrix) || ncol(region_matrix) != length(spot_names)) stop("SpaCET interface labels unavailable or wrong length.")
region <- as.character(region_matrix[1, ])
names(region) <- colnames(region_matrix)
if (!identical(names(region), spot_names)) stop("Interface label order differs from original spots.")
allowed_regions <- c("Tumor", "Interface", "Stroma")
if (any(!region %in% allowed_regions)) stop("Unexpected SpaCET interface label.")
saveRDS(obj, file.path(out_root, "02_results/objects/GSM8427440_SpaCET_FIG1A.rds"), compress = "gzip")
cat("SPACET_OBJECT_CHECKPOINT_SAVED=TRUE\n")

# Independent exact reproduction of SpaCET's six-neighbour Interface logic for QA only.
preliminary <- setNames(ifelse(malignant_fraction >= 0.5, "Tumor", "Stroma"), spot_names)
expected_region <- preliminary
for (spot in names(preliminary)[preliminary == "Stroma"]) {
  ij <- match(spot, spot_names)
  ar <- pos_for_counts$array_row[ij]; ac <- pos_for_counts$array_col[ij]
  neighbours <- c(paste0(ar, "x", ac - 2), paste0(ar, "x", ac + 2),
                  paste0(ar - 1, "x", ac - 1), paste0(ar + 1, "x", ac + 1),
                  paste0(ar - 1, "x", ac + 1), paste0(ar + 1, "x", ac - 1))
  ntype <- preliminary[intersect(neighbours, names(preliminary))]
  if (!(length(unique(ntype)) == 1L && unique(ntype) == "Stroma")) expected_region[spot] <- "Interface"
}
interface_exact_match <- identical(unname(expected_region), unname(region))
if (!interface_exact_match) stop("SpaCET labels differ from independent application of its interface source code.")
coords_lookup <- data.frame(spot_id = spot_names, array_row = pos_for_counts$array_row,
                            array_col = pos_for_counts$array_col, stringsAsFactors = FALSE)
interface_spots <- which(region == "Interface")
interface_touches_tumor <- logical(length(interface_spots))
interface_has_neighbour <- logical(length(interface_spots))
for (k in seq_along(interface_spots)) {
  i <- interface_spots[k]
  ar <- pos_for_counts$array_row[i]; ac <- pos_for_counts$array_col[i]
  neighbours <- c(paste0(ar, "x", ac - 2), paste0(ar, "x", ac + 2),
                  paste0(ar - 1, "x", ac - 1), paste0(ar + 1, "x", ac + 1),
                  paste0(ar - 1, "x", ac + 1), paste0(ar + 1, "x", ac - 1))
  ntype <- preliminary[intersect(neighbours, names(preliminary))]
  interface_has_neighbour[k] <- length(ntype) > 0L
  interface_touches_tumor[k] <- any(ntype == "Tumor")
}

con <- gzfile(pathology_path, "rt"); pathology <- read.csv(con, stringsAsFactors = FALSE); close(con)
if (!all(c("Barcode", "Pathology") %in% names(pathology))) stop("Unexpected pathology annotation schema.")
pathology_label <- as.character(pathology$Pathology[match(barcodes, pathology$Barcode)])
pathology_label[is.na(pathology_label) | !nzchar(pathology_label)] <- "Unlabeled/Blank"
roster <- data.frame(sample_id = sample_id, sample_name = sample_name,
                     patient_id = patient_id, slide_id = slide_id,
                     spot_barcode = barcodes, spacet_spot_id = spot_names,
                     array_row = pos_for_counts$array_row,
                     array_col = pos_for_counts$array_col,
                     image_pixel_x = pixel_col, image_pixel_y = pixel_row,
                     malignant_fraction = malignant_fraction[spot_names],
                     region = region[spot_names], pathology_label = pathology_label,
                     raw_umi = as.numeric(Matrix::colSums(obj@input$counts)),
                     detected_genes = as.numeric(Matrix::colSums(obj@input$counts > 0)),
                     stringsAsFactors = FALSE, check.names = FALSE)
write_tsv_gz(roster, file.path(out_root, "02_results/tables/FIG1A_SPOT_REGION_ROSTER.tsv.gz"))

region_counts <- as.data.frame(table(factor(region, levels = allowed_regions)), stringsAsFactors = FALSE)
names(region_counts) <- c("region", "n_spots")
region_counts$proportion <- region_counts$n_spots / length(region)
region_counts$median_malignant_fraction <- vapply(allowed_regions, function(r) median(malignant_fraction[region == r]), numeric(1))
region_counts$mean_malignant_fraction <- vapply(allowed_regions, function(r) mean(malignant_fraction[region == r]), numeric(1))
region_counts$pathology_unlabeled_n <- vapply(allowed_regions, function(r) sum(pathology_label[region == r] == "Unlabeled/Blank"), integer(1))
write_tsv(region_counts, file.path(out_root, "02_results/tables/FIG1A_REGION_SUMMARY.tsv"))
pathology_cross <- as.data.frame.matrix(table(factor(region, levels = allowed_regions), pathology_label))
pathology_cross$region <- rownames(pathology_cross)
pathology_cross <- pathology_cross[, c("region", setdiff(names(pathology_cross), "region")), drop = FALSE]
write_tsv(pathology_cross, file.path(out_root, "02_results/tables/FIG1A_PATHOLOGY_CROSSCHECK.tsv"))
pathology_groups <- split(roster$malignant_fraction, roster$pathology_label)
pathology_summary <- do.call(rbind, lapply(names(pathology_groups), function(label) {
  z <- pathology_groups[[label]]
  data.frame(pathology_label = label, n = length(z),
             median_malignant_fraction = median(z), mean_malignant_fraction = mean(z),
             stringsAsFactors = FALSE)
}))
write_tsv(pathology_summary, file.path(out_root, "02_results/tables/FIG1A_PATHOLOGY_FRACTION_SUMMARY.tsv"))

interface_qa <- data.frame(metric = c("exact_algorithm_label_match", "n_Interface",
                                      "Interface_with_any_in_tissue_neighbour",
                                      "Interface_with_direct_preliminary_Tumor_neighbour",
                                      "Interface_without_in_tissue_neighbour",
                                      "tumor_fraction_cutoff"),
                           value = c(interface_exact_match, length(interface_spots),
                                     sum(interface_has_neighbour), sum(interface_touches_tumor),
                                     sum(!interface_has_neighbour), 0.5),
                           stringsAsFactors = FALSE)
write_tsv(interface_qa, file.path(out_root, "02_results/tables/FIG1A_INTERFACE_ALGORITHM_QA.tsv"))

cat("\nSPACET_RESULTS\n")
cat("fraction_range=", paste(range(malignant_fraction), collapse = " to "), "\n", sep = "")
cat("fraction_nonfinite=", sum(!is.finite(malignant_fraction)), "\n", sep = "")
cat("interface_exact_match=", interface_exact_match, "\n", sep = "")
print(region_counts)
cat("interface_touching_preliminary_tumor=", sum(interface_touches_tumor), "/", length(interface_spots), "\n", sep = "")
cat("interface_no_in_tissue_neighbour=", sum(!interface_has_neighbour), "\n", sep = "")
cat("pathology_crosscheck=\n"); print(pathology_cross)

cat("\nSAMPLE_INVENTORY\n")
inventory_cols <- intersect(c("GSM_ID", "Sample_ID", "Slide_ID", "patient_id", "passed_qc",
                              "include_primary", "zenodo_wsi_filename", "wsi_dimensions", "wsi_mpp_x",
                              "wsi_mpp_y", "objective_power", "scanner_metadata", "wsi_pyramidal",
                              "wsi_pyramid_levels", "n_position_rows", "n_in_tissue_positions",
                              "tissue_hires_scalef", "previous_mapping_status", "status", "notes"),
                            names(asset_manifest))
inventory <- asset_manifest[, inventory_cols, drop = FALSE]
inventory$selected_for_fig1a <- inventory$GSM_ID == sample_id
inventory$run_status <- ifelse(inventory$selected_for_fig1a, "PROCESSED_THIS_RUN", "NOT_RUN_ONE_SAMPLE_SCOPE")
inventory$selection_basis <- ifelse(inventory$selected_for_fig1a,
  "Complete official counts/positions/scalefactors/hires image/pathology; author-QC pass; direct WSI full-resolution identity mapping; 3,604 in-tissue spots and broad pathology labels support tumor/non-tumor/interface review; selection independent of Kpy/metabolic outcomes.",
  "Candidate inventoried only; not run because this phase is limited to one representative section.")
write_tsv(inventory, file.path(out_root, "01_inventory/FIG1A_SAMPLE_INVENTORY.tsv"))
if (nrow(inventory) != 16L) warning("Candidate inventory row count was not 16.")

# Publication-style three-panel exploratory figure. Pixel y is kept in image coordinates (origin top-left).
library(ggplot2)
library(patchwork)
image_raster <- as.raster(hires[img_h:1, , , drop = FALSE])
plot_base <- function(title) {
  ggplot() +
    annotation_raster(image_raster, xmin = 0, xmax = img_w, ymin = 0, ymax = img_h, interpolate = TRUE) +
    scale_x_continuous(limits = c(0, img_w), expand = c(0, 0), breaks = NULL) +
    scale_y_reverse(limits = c(0, img_h), expand = c(0, 0), breaks = NULL) +
    coord_fixed(ratio = 1, clip = "on") +
    labs(title = title, x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(5, 5, 5, 5))
}
theme_spatial <- theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8),
        legend.key.height = grid::unit(4, "mm"), plot.margin = margin(5, 5, 5, 5))

p_a <- plot_base("H&E histology") +
  geom_point(data = roster, aes(x = image_pixel_x, y = image_pixel_y),
             shape = 1, size = 0.45, stroke = 0.10, colour = "#29313A", alpha = 0.28) +
  annotate("rect", xmin = 0.035 * img_w, xmax = 0.035 * img_w + 500 / 0.5036 * image_scale,
           ymin = 0.935 * img_h, ymax = 0.978 * img_h, fill = "#222222", alpha = 0.72) +
  annotate("segment", x = 0.05 * img_w, xend = 0.05 * img_w + 500 / 0.5036 * image_scale,
           y = 0.95 * img_h, yend = 0.95 * img_h, colour = "white", linewidth = 0.7) +
  annotate("text", x = 0.05 * img_w + (500 / 0.5036 * image_scale) / 2,
           y = 0.942 * img_h, label = "500 μm", colour = "white", size = 2.5)

p_b <- ggplot(roster, aes(x = image_pixel_x, y = image_pixel_y, colour = malignant_fraction)) +
  geom_point(size = 0.78, alpha = 0.96) +
  scale_x_continuous(limits = c(0, img_w), expand = c(0, 0), breaks = NULL) +
  scale_y_reverse(limits = c(0, img_h), expand = c(0, 0), breaks = NULL) +
  scale_colour_viridis_c(option = "C", direction = 1, limits = c(0, 1),
                         breaks = seq(0, 1, 0.25), oob = scales::squish,
                         name = "Malignant cell\nfraction") +
  coord_fixed(ratio = 1, clip = "on") + labs(title = "Malignant cell fraction", x = NULL, y = NULL) + theme_spatial

region_palette <- c(Tumor = "#C65A55", Interface = "#E6AD58", Stroma = "#5C8EAD")
p_c <- ggplot(roster, aes(x = image_pixel_x, y = image_pixel_y, colour = region)) +
  geom_point(size = 0.78, alpha = 0.96) +
  scale_x_continuous(limits = c(0, img_w), expand = c(0, 0), breaks = NULL) +
  scale_y_reverse(limits = c(0, img_h), expand = c(0, 0), breaks = NULL) +
  scale_colour_manual(values = region_palette, breaks = allowed_regions,
                      limits = allowed_regions, drop = FALSE, name = "Spatial region") +
  coord_fixed(ratio = 1, clip = "on") + labs(title = "Tumor / Interface / Stroma", x = NULL, y = NULL) + theme_spatial

fig_dir <- file.path(out_root, "02_results/figures")
save_png <- function(plot, path, width_in, height_in, dpi = 300) {
  grDevices::png(filename = path, width = round(width_in * dpi), height = round(height_in * dpi),
                 res = dpi, bg = "white")
  print(plot)
  grDevices::dev.off()
}
ggsave(file.path(fig_dir, "Fig1A_panelA_HE.pdf"), p_a, width = 4.4, height = 4.5, device = "pdf", bg = "white")
ggsave(file.path(fig_dir, "Fig1A_panelB_MalignantFraction.pdf"), p_b, width = 4.4, height = 4.5, device = "pdf", bg = "white")
ggsave(file.path(fig_dir, "Fig1A_panelC_SpatialRegions.pdf"), p_c, width = 4.4, height = 4.5, device = "pdf", bg = "white")
save_png(p_a, file.path(fig_dir, "Fig1A_panelA_HE.png"), 4.4, 4.5, 300)
save_png(p_b, file.path(fig_dir, "Fig1A_panelB_MalignantFraction.png"), 4.4, 4.5, 300)
save_png(p_c, file.path(fig_dir, "Fig1A_panelC_SpatialRegions.png"), 4.4, 4.5, 300)
fig <- p_a + p_b + p_c + plot_layout(nrow = 1, widths = c(1, 1, 1), guides = "collect") &
  theme(legend.position = "right")
fig <- fig + plot_annotation(tag_levels = "A")
ggsave(file.path(fig_dir, "Fig1A_Spatial_Regions.pdf"), fig, width = 14.0, height = 5.0, device = "pdf", bg = "white", limitsize = FALSE)
save_png(fig, file.path(fig_dir, "Fig1A_Spatial_Regions.png"), 14.0, 5.0, 300)
try(ggsave(file.path(fig_dir, "Fig1A_Spatial_Regions.svg"), fig, width = 14.0, height = 5.0,
           device = "svg", bg = "white", limitsize = FALSE), silent = TRUE)
save_png(fig, file.path(fig_dir, "Fig1A_preview_150dpi.png"), 14.0, 5.0, 150)

cat("\nOUTPUT_FILES\n")
print(list.files(file.path(out_root, "02_results/figures"), full.names = TRUE))
cat("UTC_END=", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat("FIG1A_PIPELINE_STATUS=ANALYSIS_RENDERED_PENDING_VISUAL_QA\n")
sink()
