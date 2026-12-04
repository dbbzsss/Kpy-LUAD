R2_ROOT <- "external_data/KPY_FIG4A_R2_WORK_20261029T161619Z"
R2_TASKLIB <- "external_data/KPY_FIG4A_TASK_RLIB_20261028T233836Z"
.libPaths(c(R2_TASKLIB, .libPaths()))

r2_required <- c("SPOTlight", "SingleCellExperiment", "SummarizedExperiment", "Matrix",
                 "scran", "scuttle", "BiocParallel", "S4Vectors", "jsonlite", "readr")
r2_missing <- r2_required[!vapply(r2_required, requireNamespace, logical(1), quietly = TRUE)]
if (length(r2_missing)) stop("Missing required task-library package(s): ", paste(r2_missing, collapse = ", "))

r2_read_tsv <- function(path, ...) {
  utils::read.delim(path, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE,
                    quote = "", comment.char = "", ...)
}

r2_read_gz_tsv <- function(path, ...) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  r2_read_tsv(con, ...)
}

r2_write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(x, path, sep = "\t", row.names = FALSE, col.names = TRUE,
                     quote = FALSE, na = "")
}

r2_write_gz_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  utils::write.table(x, con, sep = "\t", row.names = FALSE, col.names = TRUE,
                     quote = FALSE, na = "")
}

r2_read_mtx_gz <- function(path, genes, roster, class_col) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  m <- Matrix::readMM(con)
  m <- methods::as(m, "CsparseMatrix")
  if (!identical(dim(m), c(nrow(genes), nrow(roster)))) {
    stop("Matrix/feature/roster dimensions differ for ", basename(path), "; matrix=",
         paste(dim(m), collapse = "x"), " genes=", nrow(genes), " cells=", nrow(roster))
  }
  rownames(m) <- as.character(genes$gene_symbol)
  colnames(m) <- as.character(roster$cell_id)
  if (anyDuplicated(rownames(m)) || anyDuplicated(colnames(m))) stop("Duplicate matrix feature or cell IDs.")
  if (any(!is.finite(m@x)) || any(m@x < 0) || any(abs(m@x - round(m@x)) > 1e-8)) {
    stop("Input reference matrix is not finite, nonnegative integer raw counts.")
  }
  if (!class_col %in% names(roster) || anyNA(roster[[class_col]])) stop("Missing or incomplete class column: ", class_col)
  m
}

r2_load_genes <- function() r2_read_tsv(file.path(R2_ROOT, "01_inputs", "SPATIAL_CANONICAL_GENES.tsv"))

r2_load_314 <- function() {
  x <- r2_read_tsv(file.path(R2_ROOT, "01_inputs", "FROZEN_KPY_314_GENES_FOR_NONCIRCULAR_CHECK.tsv"))
  unique(as.character(x$gene_symbol))
}

r2_fit_spotlight <- function(counts, meta, group_col, hvg_n = 3000L,
                             markers_exclude_314_for = character(),
                             seed = 20261029L, maxit = 100L, threads = 8L,
                             verbose = TRUE) {
  if (ncol(counts) != nrow(meta)) stop("Counts and metadata cell counts differ.")
  if (!all(c("cell_id", "dataset", "patient_id", group_col) %in% names(meta))) {
    stop("Missing model metadata columns for ", group_col)
  }
  groups <- as.character(meta[[group_col]])
  if (anyNA(groups) || any(!nzchar(groups))) stop("Missing reference class labels in ", group_col)
  if (length(unique(groups)) < 2L) stop("At least two reference classes are required.")
  if (anyDuplicated(meta$cell_id) || anyDuplicated(colnames(counts))) stop("Reference cell IDs are not unique.")
  if (!identical(as.character(meta$cell_id), colnames(counts))) stop("Reference matrix columns do not match roster order.")

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(meta)
  )
  SingleCellExperiment::colLabels(sce) <- factor(groups, levels = sort(unique(groups)))
  sce <- scuttle::logNormCounts(sce)
  variance <- scran::modelGeneVar(sce, block = factor(meta$dataset), assay.type = "logcounts",
                                  BPPARAM = BiocParallel::SerialParam())
  hvg <- scran::getTopHVGs(variance, n = min(as.integer(hvg_n), nrow(sce)))
  if (length(hvg) < 500L) stop("Fewer than 500 HVGs; do not train this model.")
  marker_scores <- scran::scoreMarkers(
    sce, groups = SingleCellExperiment::colLabels(sce), assay.type = "logcounts",
    subset.row = hvg, full.stats = FALSE, BPPARAM = BiocParallel::SerialParam()
  )
  kpy314 <- r2_load_314()
  marker_rows <- list()
  selected_rows <- list()
  for (g in names(marker_scores)) {
    tb <- as.data.frame(marker_scores[[g]])
    tb$gene <- rownames(tb)
    if (!all(c("mean.AUC", "mean.logFC.cohen") %in% names(tb))) stop("Unexpected scran marker schema for ", g)
    tb <- tb[is.finite(tb$mean.AUC) & is.finite(tb$mean.logFC.cohen) & tb$mean.logFC.cohen > 0, , drop = FALSE]
    tb <- tb[order(tb$mean.AUC, tb$mean.logFC.cohen, decreasing = TRUE), , drop = FALSE]
    tb$group <- g
    tb$in_frozen_314 <- tb$gene %in% kpy314
    tb$excluded_from_selected_markers <- g %in% markers_exclude_314_for & tb$in_frozen_314
    marker_rows[[g]] <- tb
    pick <- tb[!tb$excluded_from_selected_markers, , drop = FALSE]
    if (!nrow(pick)) stop("No non-314 positive markers remain for class ", g,
                          " in the patient-specific training set.")
    pick <- utils::head(pick, 50L)
    pick$marker_rank <- seq_len(nrow(pick))
    selected_rows[[g]] <- pick
  }
  markers <- do.call(rbind, marker_rows)
  selected <- do.call(rbind, selected_rows)
  rownames(markers) <- NULL
  rownames(selected) <- NULL
  mgs <- data.frame(gene = selected$gene, cluster = selected$group,
                    weight = selected$mean.AUC, stringsAsFactors = FALSE)
  if (anyDuplicated(mgs[c("gene", "cluster")])) stop("Duplicate marker within a class.")
  set.seed(seed)
  fit <- SPOTlight::trainNMF(
    x = methods::as(counts, "dgCMatrix"), y = rownames(counts), groups = groups,
    mgs = mgs, gene_id = "gene", group_id = "cluster", weight_id = "weight",
    hvg = hvg, scale = TRUE, maxit = as.integer(maxit), threads = as.integer(threads),
    tol = 1e-5, verbose = verbose, slot_sc = "counts"
  )
  if (!is.matrix(fit$topic) || !setequal(rownames(fit$topic), unique(groups))) {
    stop("SPOTlight topic row labels do not match trained reference classes for ", group_col)
  }
  list(fit = fit, sce = sce, hvg = hvg, markers = markers, selected_markers = selected,
       mgs = mgs, classes = sort(unique(groups)), gene_n = nrow(counts), cell_n = ncol(counts),
       marker_exclusion_classes = markers_exclude_314_for)
}

r2_deconvolve <- function(counts, fit, threads = 8L) {
  ans <- SPOTlight::runDeconvolution(
    x = counts, mod = fit$mod, ref = fit$topic, scale = TRUE, min_prop = 0.01,
    verbose = TRUE, slot = "counts", threads = as.integer(threads)
  )
  mat <- as.matrix(ans$mat)
  spot_ids <- colnames(counts)
  class_ids <- rownames(fit$topic)
  if (nrow(mat) == length(spot_ids) && ncol(mat) == length(class_ids)) {
    if (!is.null(rownames(mat)) && !setequal(rownames(mat), spot_ids)) stop("SPOTlight row spot IDs do not match input.")
    if (!is.null(colnames(mat)) && !setequal(colnames(mat), class_ids)) stop("SPOTlight output class columns do not match model.")
    if (is.null(rownames(mat))) rownames(mat) <- spot_ids
    if (is.null(colnames(mat))) colnames(mat) <- class_ids
  } else if (nrow(mat) == length(class_ids) && ncol(mat) == length(spot_ids)) {
    if (!is.null(rownames(mat)) && !setequal(rownames(mat), class_ids)) stop("SPOTlight transposed class rows do not match model.")
    if (!is.null(colnames(mat)) && !setequal(colnames(mat), spot_ids)) stop("SPOTlight transposed spot columns do not match input.")
    if (is.null(rownames(mat))) rownames(mat) <- class_ids
    if (is.null(colnames(mat))) colnames(mat) <- spot_ids
    mat <- t(mat)
  } else {
    stop("Unexpected SPOTlight output dimension. input_spots=", length(spot_ids),
         " model_classes=", length(class_ids), " output_dim=", paste(dim(mat), collapse = "x"))
  }
  mat <- mat[spot_ids, class_ids, drop = FALSE]
  list(mat = mat, residual = as.numeric(ans$res_ss), raw = ans)
}

r2_check_proportions <- function(mat, zero_rows = rep(FALSE, nrow(mat)), tolerance = 1e-6) {
  if (any(!is.finite(mat[!zero_rows, , drop = FALSE]))) stop("Non-finite SPOTlight values in nonzero spots.")
  if (any(mat[!zero_rows, , drop = FALSE] < -1e-8)) stop("Negative SPOTlight proportions beyond numeric tolerance.")
  tiny <- is.finite(mat) & mat < 0 & mat >= -1e-8
  mat[tiny] <- 0
  if (any(abs(rowSums(mat[!zero_rows, , drop = FALSE]) - 1) > tolerance)) {
    stop("Assigned spot proportions do not sum to one within tolerance.")
  }
  mat[zero_rows, ] <- NA_real_
  mat
}
