options(stringsAsFactors = FALSE, scipen = 99)
OUT <- "external_data/KPY_FIG1C_OUTPUT_20261022T010045Z"
IN <- "external_data/KPY_FIG1A_INPUT_20261021T114059Z"
REPO <- "external_data/KPY_FIG1C_PYRUVATE_METABOLIC_LANDSCAPE_20261022T010045Z/06_software/scMetabolism"
PROJECT_LIB <- "external_data/KPY_FIG1C_20261022T010045Z"
.libPaths(c(PROJECT_LIB, "external_data/KPY_FIG1A_20261021T114059Z", .libPaths()))
logfile <- file.path(OUT, "05_logs/SCMETABOLISM_RUN.log")
sink(logfile, split = TRUE)
cat("START_UTC", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
cat("R", R.version.string, "\n")
for (p in c("Seurat", "SeuratObject", "sctransform", "GSVA", "GSEABase", "BiocParallel", "Matrix")) {
  cat("PACKAGE", p, if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "MISSING", "\n")
}

required <- c("Seurat", "GSVA", "GSEABase", "BiocParallel", "Matrix")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
rds_path <- file.path(IN, "02_results/objects/GSM8427440_SpaCET_FIG1A.rds")
roster_path <- file.path(IN, "02_results/tables/FIG1A_SPOT_REGION_ROSTER.tsv.gz")
mapping_path <- file.path(IN, "01_inventory/FIG1A_FEATURE_ID_MAPPING_AUDIT.tsv")
obj_fig1a <- readRDS(rds_path)
counts <- obj_fig1a@input$counts
roster <- read.delim(gzfile(roster_path), check.names = FALSE, stringsAsFactors = FALSE)
mapping <- read.delim(mapping_path, check.names = FALSE, stringsAsFactors = FALSE)
spot_id_col <- intersect(c("spacet_spot_id", "spot_id"), names(roster))[1]
region_col <- intersect(c("SpaCET_region", "region", "location"), names(roster))[1]
if (is.na(spot_id_col) || is.na(region_col)) stop("Frozen roster fields not found.")
if (nrow(counts) != 17943L || ncol(counts) != 3604L || sum(counts) != 45634292) stop("Frozen count input failed expected dimension/UMI check.")
if (!setequal(colnames(counts), roster[[spot_id_col]])) stop("Count-matrix spot IDs do not match frozen roster.")
roster <- roster[match(colnames(counts), roster[[spot_id_col]]), , drop = FALSE]
if (anyNA(roster[[region_col]])) stop("Missing region label after barcode join.")
if (!identical(as.integer(Matrix::colSums(counts)), as.integer(roster$raw_umi))) stop("Per-spot raw counts differ from frozen roster.")
if (!identical(rownames(counts), mapping$object_rowname)) stop("Feature row names differ from frozen Figure 1A mapping.")
cat("INPUT_MATRIX", nrow(counts), "features x", ncol(counts), "spots; UMIs=", sum(counts), "\n")
cat("REGION_COUNTS", paste(capture.output(print(table(factor(roster[[region_col]], levels=c("Tumor", "Interface", "Stroma"))))), collapse=" "), "\n")

sct_object_path <- file.path(OUT, "04_objects/SCMETABOLISM_SCT_WORK_OBJECT.rds")
if (file.exists(sct_object_path)) {
  cat("REUSING_SAVED_SCT_OBJECT", sct_object_path, "\n")
  seu <- readRDS(sct_object_path)
} else {
  # Faithful structural migration of the author's Load10X_Spatial -> SCTransform(Spatial)
  # -> copy SCT assay to RNA workflow, using the already-frozen raw count object.
  seu <- Seurat::CreateSeuratObject(counts = counts, assay = "Spatial", project = "GSM8427440_FIG1C", min.cells = 0, min.features = 0)
  seu[["RNA"]] <- seu[["Spatial"]]
  for (nm in c("SpaCET_region", "malignant_fraction", "array_row", "array_col", "barcode", "patient_id", "sample_id")) {
    if (nm == "SpaCET_region") seu[[nm]] <- factor(roster[[region_col]], levels = c("Stroma", "Interface", "Tumor"))
    else if (nm == "malignant_fraction" && nm %in% names(roster)) seu[[nm]] <- roster[[nm]]
    else if (nm == "barcode") {
      bcol <- intersect(c("spot_barcode", "original_barcode", "barcode"), names(roster))[1]
      if (!is.na(bcol)) seu[[nm]] <- roster[[bcol]]
    } else if (nm %in% c("array_row", "array_col") && nm %in% names(roster)) seu[[nm]] <- roster[[nm]]
    else if (nm == "patient_id") seu[[nm]] <- "13034"
    else if (nm == "sample_id") seu[[nm]] <- "GSM8427440"
  }
  cat("SCTransform_START", format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
  seu <- Seurat::SCTransform(seu, assay = "Spatial", verbose = FALSE)
  if (!"SCT" %in% names(seu@assays)) stop("SCTransform did not produce SCT assay.")
  seu[["RNA"]] <- seu[["SCT"]]
  saveRDS(seu, sct_object_path, compress = "xz")
}
sct_counts <- SeuratObject::LayerData(seu[["RNA"]], layer = "counts")
if (is.null(sct_counts) || ncol(sct_counts) != 3604L) stop("Copied SCT counts are not available as RNA/counts.")
cat("SC_TRANSFORM_COUNTS", nrow(sct_counts), "x", ncol(sct_counts), "\n")

# Use the author's scMetabolism function body from the pinned source checkout.
# A local system.file shim points to this checkout's exact KEGG GMT. The local
# GSVA adapter translates the retired pre-GSVA-2 call to the equivalent
# ssgseaParam/gsva interface (alpha=.25, normalized scores) without changing
# the expression matrix, gene set, ranking method, or imputation setting.
# Windows SnowParam failed within GSVA's parallel error collector, so use the
# deterministic serial BiocParallel backend on the compact 3,604-spot input.
met_env <- new.env(parent = globalenv())
source(file.path(REPO, "R/compute_metabolism_Seurat.R"), local = met_env)
met_env$.set_metabolism_scores <- local({
  original_setter <- met_env$.set_metabolism_scores
  function(obj, signature_exp) {
    original_cells <- colnames(obj)
    score_cells <- colnames(signature_exp)
    if (length(score_cells) != length(original_cells)) {
      stop("scMetabolism score cell count differs from the input Seurat object.")
    }
    if (!identical(score_cells, original_cells)) {
      syntactic_cells <- make.names(original_cells, unique = TRUE)
      if (!identical(score_cells, syntactic_cells)) {
        stop("Cannot prove scMetabolism score columns map one-to-one to original spot IDs.")
      }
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
  if (!identical(tolower(method[[1]]), "ssgsea")) stop("Only the requested ssGSEA method is enabled.")
  sets <- GSEABase::geneIds(geneSets)
  names(sets) <- vapply(as.list(geneSets), GSEABase::setName, character(1))
  param <- GSVA::ssgseaParam(exprData = as.matrix(expr), geneSets = sets, alpha = 0.25, normalize = TRUE)
  bp <- BiocParallel::SerialParam()
  GSVA::gsva(param, verbose = FALSE, BPPARAM = bp)
}
cat("SOURCE_GMT", met_env$system.file("data", "KEGG_metabolism_nc.gmt", package = "scMetabolism"), "\n")
cat("ssGSEA_COMPATIBILITY", "GSVA 2.x ssgseaParam(alpha=0.25, normalize=TRUE); kcdf is not used by ssGSEA; serial BiocParallel after Windows SnowParam error", "\n")
scored <- met_env$sc.metabolism.Seurat(obj = seu, method = "ssGSEA", imputation = FALSE, ncores = 1, metabolism.type = "KEGG")
scores <- as.matrix(met_env$.get_metabolism_scores(scored))
if (ncol(scores) != 3604L || anyDuplicated(colnames(scores)) || any(!is.finite(scores))) stop("Invalid or incomplete KEGG score matrix.")
if (!setequal(colnames(scores), colnames(counts))) stop("Scored barcode universe differs from frozen spots.")
scores <- scores[, colnames(counts), drop = FALSE]
gene_sets <- GSEABase::getGmt(met_env$system.file("data", "KEGG_metabolism_nc.gmt", package = "scMetabolism"))
set_list <- GSEABase::geneIds(gene_sets)
names(set_list) <- vapply(as.list(gene_sets), GSEABase::setName, character(1))
cat("SCORE_ROWNAME_HEAD", paste(head(rownames(scores), 6), collapse = " || "), "\n")
cat("GMT_SETNAME_HEAD", paste(head(names(set_list), 6), collapse = " || "), "\n")
cat("GMT_SCORE_NAME_MISSING_N", sum(!names(set_list) %in% rownames(scores)), "\n")
cat("GMT_SCORE_NAME_MISSING", paste(setdiff(names(set_list), rownames(scores)), collapse = " || "), "\n")
coverage <- base::do.call(base::rbind, lapply(names(set_list), function(pathway) {
  total <- unique(set_list[[pathway]])
  matched <- intersect(total, rownames(sct_counts))
  score_idx <- match(pathway, rownames(scores))
  data.frame(pathway = pathway, database_gene_n = length(total), matched_gene_n = length(matched),
             gene_coverage = if (length(total)) length(matched) / length(total) else NA_real_,
             score_returned = !is.na(score_idx),
             score_spots_n = if (is.na(score_idx)) 0L else sum(is.finite(scores[score_idx, ])),
             score_absent_reason = if (!is.na(score_idx)) NA_character_ else if (!length(matched)) "No pathway genes retained in SCT feature space" else "Pathway absent from returned GSVA score rows despite retained genes",
             stringsAsFactors = FALSE)
}))
cat("KEGG_SCORE_ABSENT_PATHWAYS", paste(coverage$pathway[!coverage$score_returned], collapse = " || "), "\n")
coverage$pathway <- as.character(coverage$pathway)
write.table(coverage, gzfile(file.path(OUT, "02_tables/FIG1C_KEGG_PATHWAY_COVERAGE.tsv.gz")), sep="\t", quote=FALSE, row.names=FALSE)
score_df <- data.frame(pathway = rownames(scores), scores, check.names = FALSE)
write.table(score_df, gzfile(file.path(OUT, "02_tables/FIG1C_KEGG_SPOT_SCORE_MATRIX.tsv.gz")), sep="\t", quote=FALSE, row.names=FALSE)
saveRDS(scores, file.path(OUT, "04_objects/SCMETABOLISM_KEGG_SCORE_MATRIX.rds"), compress="xz")
saveRDS(scored, file.path(OUT, "04_objects/SCMETABOLISM_SCT_SEURAT_OBJECT.rds"), compress="xz")
cat("KEGG_PATHWAYS", nrow(scores), "\n")
cat("SCORE_DIM", paste(dim(scores), collapse="x"), "\n")
cat("SCORE_RANGE", range(scores), "\n")
cat("SCORE_ZERO_ROWS", sum(apply(scores, 1, function(x) diff(range(x)) == 0)), "\n")
cat("END_UTC", format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
sink()
