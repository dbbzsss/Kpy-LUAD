root <- "external_data/KPY_FIG4A_R2_WORK_20261029T161619Z"
source(file.path(root, "05_code", "R2_spotlight_helpers.R"), local = TRUE)
log_file <- file.path(root, "06_logs", "01_build_cell_reference.log")
sink(log_file, split = TRUE)
cat("KPY-FIG4A R2 reference build\nUTC start: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat("R: ", R.version.string, "\nSPOTlight: ", as.character(utils::packageVersion("SPOTlight")), "\n", sep = "")

genes <- r2_load_genes()
coarse_meta <- r2_read_gz_tsv(file.path(root, "01_inputs", "COARSE_REFERENCE_CELL_ROSTER.tsv.gz"))
fine_meta <- r2_read_gz_tsv(file.path(root, "01_inputs", "FINE_REFERENCE_CELL_ROSTER.tsv.gz"))
coarse_counts <- r2_read_mtx_gz(file.path(root, "07_objects", "coarse_reference_counts_genes_by_cells.mtx.gz"), genes, coarse_meta, "coarse_class")
fine_counts <- r2_read_mtx_gz(file.path(root, "07_objects", "fine_reference_counts_genes_by_cells.mtx.gz"), genes, fine_meta, "fine_reference_class")

cat("\nCOARSE REFERENCE CELLS\n")
print(as.data.frame(table(coarse_meta$coarse_class, coarse_meta$holdout_role)), row.names = FALSE)
if (length(unique(coarse_meta$coarse_class)) != 8L) stop("Coarse reference does not contain all 8 frozen L1 lineages.")
cat("\nFINE REFERENCE CELLS\n")
print(as.data.frame(table(fine_meta$fine_reference_class, fine_meta$holdout_role)), row.names = FALSE)
if (length(unique(fine_meta$fine_reference_class)) < 20L) stop("Fine model lost required frozen/background reference classes.")

full_coarse <- r2_fit_spotlight(coarse_counts, coarse_meta, "coarse_class",
                                markers_exclude_314_for = character(),
                                seed = 20261029L, verbose = TRUE)
cat("Coarse topic dimensions: ", paste(dim(full_coarse$fit$topic), collapse = " x "), "\n", sep = "")
saveRDS(list(fit = full_coarse$fit, genes = genes$gene_symbol,
             classes = full_coarse$classes, selected_markers = full_coarse$selected_markers,
             mgs = full_coarse$mgs, hvg = full_coarse$hvg, seed = 20261029L,
             package_version = as.character(utils::packageVersion("SPOTlight"))),
        file.path(root, "02_models", "coarse_spotlight_model.rds"), compress = "xz")
r2_write_tsv(full_coarse$markers, file.path(root, "02_models", "coarse_marker_rankings.tsv"))
r2_write_tsv(full_coarse$selected_markers, file.path(root, "02_models", "coarse_selected_markers.tsv"))
r2_write_tsv(data.frame(gene_symbol = full_coarse$hvg, hvg_rank = seq_along(full_coarse$hvg)),
             file.path(root, "02_models", "coarse_hvg.tsv"))
coarse_hvg_n <- length(full_coarse$hvg)
coarse_class_n <- length(full_coarse$classes)
rm(full_coarse)
gc(verbose = FALSE)

full_fine <- r2_fit_spotlight(fine_counts, fine_meta, "fine_reference_class",
                              markers_exclude_314_for = c("High-upKpy malignant", "Low-upKpy malignant"),
                              seed = 20261030L, verbose = TRUE)
cat("Fine topic dimensions: ", paste(dim(full_fine$fit$topic), collapse = " x "), "\n", sep = "")
saveRDS(list(fit = full_fine$fit, genes = genes$gene_symbol,
             classes = full_fine$classes, selected_markers = full_fine$selected_markers,
             mgs = full_fine$mgs, hvg = full_fine$hvg,
             marker_exclusion_classes = full_fine$marker_exclusion_classes,
             seed = 20261030L, package_version = as.character(utils::packageVersion("SPOTlight"))),
        file.path(root, "02_models", "fine_spotlight_model.rds"), compress = "xz")
r2_write_tsv(full_fine$markers, file.path(root, "02_models", "fine_marker_rankings.tsv"))
r2_write_tsv(full_fine$selected_markers, file.path(root, "02_models", "fine_selected_markers.tsv"))
r2_write_tsv(data.frame(gene_symbol = full_fine$hvg, hvg_rank = seq_along(full_fine$hvg)),
             file.path(root, "02_models", "fine_hvg.tsv"))
r2_write_tsv(data.frame(fine_reference_class = full_fine$classes,
                        class_order = seq_along(full_fine$classes)),
             file.path(root, "02_models", "FINE_FULL_MODEL_CLASS_LEVELS.tsv"))

params <- data.frame(
  model = c("coarse_8_L1", "fine_15_report_plus_background"),
  package = "SPOTlight", package_version = as.character(utils::packageVersion("SPOTlight")),
  input_layer = "H5AD layers['counts']; raw integer counts; canonical shared spatial genes",
  selected_reference_cells = c(nrow(coarse_meta), nrow(fine_meta)),
  reference_genes = nrow(genes), hvg_n = c(coarse_hvg_n, length(full_fine$hvg)),
  classes = c(coarse_class_n, length(full_fine$classes)),
  max_cells_per_patient_class = 50L, max_cells_per_dataset_class = 600L,
  maxit = 100L, threads = 8L, tolerance = 1e-5,
  high_low_marker_genes_exclude_frozen_314 = c(FALSE, TRUE),
  seed = c(20261029L, 20261030L), stringsAsFactors = FALSE
)
r2_write_tsv(params, file.path(root, "02_models", "MODEL_PARAMETERS.tsv"))
cat("\nFinished UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
capture.output(utils::sessionInfo(), file = file.path(root, "06_review", "SESSION_INFO.txt"))
sink()
