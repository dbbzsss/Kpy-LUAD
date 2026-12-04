options(stringsAsFactors = FALSE)

root <- Sys.getenv("KPY_PROJECT_ROOT_ALIAS", unset = "")
if (!nzchar(root) || !dir.exists(root)) {
  stop("Run through run_kpy_response.ps1 so the Unicode project path is exposed through its task-local ASCII junction.")
}
result_dir <- file.path(root, "03_PLK4_VIRTUAL_KO", "ALL_GENE_RESULTS")
parameter_dir <- file.path(root, "03_PLK4_VIRTUAL_KO", "RUN_PARAMETERS")
network_dir <- file.path(root, "03_PLK4_VIRTUAL_KO", "WT_NETWORKS")
degree_output_basename <- Sys.getenv("KPY_DEGREE_OUTPUT_BASENAME", unset = "WT_DEGREE_MAIN_ALL.tsv")
if (!grepl("^[A-Za-z0-9_.-]+\\.tsv$", degree_output_basename)) {
  stop("KPY_DEGREE_OUTPUT_BASENAME must be a plain TSV filename")
}
out_path <- file.path(root, "04_KPY_RESPONSE", degree_output_basename)
seeds <- c(20261106L, 20261107L, 20261108L)
analyses <- c(
  "MAIN_ALL", "MAIN_HIGH", "MAIN_LOW",
  "STUDY_GSE189357_HIGH", "STUDY_GSE189357_LOW",
  "STUDY_KAP241022_HIGH", "STUDY_KAP241022_LOW"
)

stem_for <- function(analysis, seed) {
  sprintf("%s_seed%d_regressLibSize_TRUE_KO_PLK4", analysis, seed)
}

required_results <- unlist(lapply(analyses, function(a) {
  vapply(seeds, function(s) {
    file.path(result_dir, paste0(stem_for(a, s), ".tsv.gz"))
  }, character(1))
}), use.names = FALSE)
required_main_all_parameters <- vapply(seeds, function(s) {
  file.path(parameter_dir, paste0(stem_for("MAIN_ALL", s), ".tsv"))
}, character(1))
required_main_all_networks <- vapply(seeds, function(s) {
  file.path(network_dir, paste0(stem_for("MAIN_ALL", s), ".rds"))
}, character(1))
required <- c(required_results, required_main_all_parameters, required_main_all_networks)
missing <- required[!file.exists(required)]
if (length(missing)) {
  cat("NOT_READY: required formal TRUE/three-seed results or MAIN_ALL WT networks are missing.\n")
  cat(paste(missing, collapse = "\n"), "\n", sep = "")
  quit(save = "no", status = 2L)
}

for (seed in seeds) {
  analysis <- "MAIN_ALL"
  stem <- stem_for(analysis, seed)
  parameter_path <- file.path(parameter_dir, paste0(stem, ".tsv"))
  p <- read.delim(parameter_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (nrow(p) != 1L || p$analysis[[1]] != analysis ||
      as.integer(p$seed[[1]]) != seed || p$KO_gene[[1]] != "PLK4" ||
      toupper(as.character(p$dr_directionRegressLibSize[[1]])) != "TRUE") {
    stop("Run-parameter identity mismatch: ", parameter_path)
  }
}

degree_frames <- vector("list", length(seeds))
names(degree_frames) <- as.character(seeds)

for (seed in seeds) {
  stem <- stem_for("MAIN_ALL", seed)
  network_path <- file.path(network_dir, paste0(stem, ".rds"))
  wt <- readRDS(network_path)

  if (inherits(wt, "Matrix")) {
    wt <- methods::as(wt, "dgCMatrix")
  } else if (is.matrix(wt)) {
    wt <- Matrix::Matrix(wt, sparse = TRUE)
  } else {
    stop("Unsupported WT network class in ", network_path, ": ",
         paste(class(wt), collapse = "/"))
  }

  if (nrow(wt) != ncol(wt) || is.null(rownames(wt)) || is.null(colnames(wt)) ||
      anyDuplicated(rownames(wt)) || anyDuplicated(colnames(wt)) ||
      !identical(rownames(wt), colnames(wt))) {
    stop("WT network must be square with identical unique row/column gene names: ",
         network_path)
  }

  nonzero <- wt != 0
  adjacency <- nonzero | Matrix::t(nonzero)
  diag(adjacency) <- FALSE
  frame <- data.frame(
    gene = rownames(wt),
    out_degree = as.numeric(Matrix::rowSums(nonzero)),
    in_degree = as.numeric(Matrix::colSums(nonzero)),
    undirected_degree = as.numeric(Matrix::rowSums(adjacency)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  names(frame)[-1L] <- paste0(names(frame)[-1L], "_seed", seed)
  degree_frames[[as.character(seed)]] <- frame
  rm(wt, nonzero, adjacency, frame)
  invisible(gc())
}

out <- Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE, sort = FALSE),
              degree_frames)
degree_columns <- paste0("undirected_degree_seed", seeds)
if (anyNA(out[, degree_columns])) stop("Seed network gene universes do not match")
out$mean_undirected_degree_3seed <- rowMeans(out[, degree_columns, drop = FALSE])
out <- out[order(out$gene), , drop = FALSE]

if (file.exists(out_path)) {
  existing <- read.delim(out_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(names(existing), names(out)) || nrow(existing) != nrow(out) ||
      !identical(existing$gene, out$gene) ||
      !isTRUE(all.equal(existing$mean_undirected_degree_3seed,
                        out$mean_undirected_degree_3seed, tolerance = 0))) {
    stop("Refusing to overwrite a pre-existing, non-matching degree file: ", out_path)
  }
  cat("REUSED_VERIFIED", out_path, "rows", nrow(out), "\n")
} else {
  write.table(out, file = out_path, sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
  cat("WROTE", out_path, "rows", nrow(out), "\n")
}
