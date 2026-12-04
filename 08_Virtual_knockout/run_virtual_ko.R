.libPaths(c("external_data/KPY_PLK4_VKO_RLIB_20261106T030433Z", .libPaths()))
base <- "external_data/KPY_PLK4_VKO_TASK_ALIAS"
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3L) stop("Usage: run_virtual_ko.R <analysis_name> <seed> <regress_lib_size TRUE|FALSE> [KO_gene]")
analysis <- args[[1]]
seed <- as.integer(args[[2]])
regress_lib <- tolower(args[[3]]) %in% c("true", "t", "1", "yes")
ko_gene <- if (length(args) >= 4L) args[[4]] else "PLK4"
mat_dir <- file.path(base, "03_PLK4_VIRTUAL_KO", "INPUT_MATRICES")
res_dir <- file.path(base, "03_PLK4_VIRTUAL_KO", "ALL_GENE_RESULTS")
wt_dir <- file.path(base, "03_PLK4_VIRTUAL_KO", "WT_NETWORKS")
ko_dir <- file.path(base, "03_PLK4_VIRTUAL_KO", "KO_NETWORKS")
obj_dir <- file.path(base, "03_PLK4_VIRTUAL_KO", "RUN_OBJECTS")
param_dir <- file.path(base, "03_PLK4_VIRTUAL_KO", "RUN_PARAMETERS")
for (d in c(res_dir, wt_dir, ko_dir, obj_dir, param_dir)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
if (!grepl("^[A-Za-z0-9_.-]+$", analysis)) stop("Unsafe analysis name")
stem <- sprintf("%s_seed%d_regressLibSize_%s_KO_%s", analysis, seed, regress_lib, ko_gene)
result_path <- file.path(res_dir, paste0(stem, ".tsv.gz"))
wt_path <- file.path(wt_dir, paste0(stem, ".rds"))
ko_path <- file.path(ko_dir, paste0(stem, ".rds"))
obj_path <- file.path(obj_dir, paste0(stem, ".rds"))
param_path <- file.path(param_dir, paste0(stem, ".tsv"))
if (all(file.exists(c(result_path, wt_path, ko_path, obj_path, param_path)))) {
  cat("SKIP_EXISTS", result_path, "\n")
  quit(save="no", status=0)
}
if (file.exists(result_path) || file.exists(wt_path) || file.exists(ko_path) || file.exists(obj_path) || file.exists(param_path)) {
  cat("INCOMPLETE_PRIOR_OUTPUT_WILL_BE_REPLACED", stem, "\n")
}
mtx_path <- file.path(mat_dir, paste0(analysis, "_counts.mtx.gz"))
genes_path <- file.path(mat_dir, paste0(analysis, "_genes.tsv"))
cells_path <- file.path(mat_dir, paste0(analysis, "_cells.tsv"))
if (!all(file.exists(c(mtx_path, genes_path, cells_path)))) stop("Missing prepared input matrix assets")
genes <- read.delim(genes_path, stringsAsFactors=FALSE, check.names=FALSE)$gene
cells <- read.delim(cells_path, stringsAsFactors=FALSE, check.names=FALSE)
counts <- Matrix::readMM(gzfile(mtx_path))
counts <- methods::as(counts, "dgCMatrix")
rownames(counts) <- genes
colnames(counts) <- cells$global_cell_id
if (ncol(counts) < 500L) stop("Input has fewer than 500 unique source cells")
if (nrow(counts) < 5L || !ko_gene %in% rownames(counts)) stop("KO target absent from matrix")
if (any(counts@x < 0) || any(abs(counts@x - round(counts@x)) > 1e-8)) stop("Input matrix is not nonnegative integer-valued counts")
if (anyDuplicated(colnames(counts)) || anyDuplicated(rownames(counts))) stop("Duplicate cell/gene names")
cat("BEGIN", stem, "genes", nrow(counts), "cells", ncol(counts), "KO+cells", sum(counts[ko_gene, ] > 0), "\n")
warnings_seen <- character()
timing <- system.time({
  res <- withCallingHandlers(
    scTenifoldKnk::scTenifoldKnk(
      countMatrix=counts,
      gKO=ko_gene,
      transcriptomeWide=FALSE,
      qc=FALSE,
      nc_nNet=10,
      nc_nCells=500,
      nc_nComp=3,
      td_K=3,
      dr_direction=TRUE,
      dr_directionRegressLibSize=regress_lib,
      nCores=1,
      seed=seed
    ),
    warning=function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
})
WT <- res$tensorNetworks$WT
if (is.null(WT) || !ko_gene %in% rownames(WT)) stop("WT network lacks KO gene")
KO <- WT
KO[ko_gene, ] <- 0
wt_out <- sum(WT[ko_gene, ] != 0)
ko_out <- sum(KO[ko_gene, ] != 0)
DR <- as.data.frame(res$diffRegulation)
required <- c("gene", "distance", "Z", "FC", "p.value", "p.adj")
if (!all(required %in% colnames(DR))) stop(paste("Unexpected diffRegulation schema:", paste(colnames(DR), collapse=",")))
if (wt_out < 1L || ko_out != 0L) stop("WT/KO network edge audit failed")
if (length(warnings_seen) && any(grepl("no outgoing edges", warnings_seen, ignore.case=TRUE))) stop("scTenifoldKnk reports no WT outgoing edges for KO target")

con <- gzfile(result_path, open="wt")
write.table(DR, con, sep="\t", quote=FALSE, row.names=FALSE, na="")
close(con)
saveRDS(WT, wt_path, compress="xz")
saveRDS(KO, ko_path, compress="xz")
saveRDS(res, obj_path, compress="xz")
param <- data.frame(
  analysis=analysis, KO_gene=ko_gene, seed=seed,
  scTenifoldKnk_version=as.character(utils::packageVersion("scTenifoldKnk")),
  scTenifoldNet_version=as.character(utils::packageVersion("scTenifoldNet")),
  transcriptomeWide=FALSE, qc=FALSE, nc_nNet=10L, nc_nCells=500L, nc_nComp=3L,
  td_K=3L, dr_direction=TRUE, dr_directionRegressLibSize=regress_lib,
  nCores=1L, input_genes=nrow(counts), input_cells=ncol(counts),
  target_detected_cells=sum(counts[ko_gene, ] > 0),
  WT_target_outgoing_edges=wt_out, KO_target_outgoing_edges=ko_out,
  significant_FDR_lt_0_05=sum(DR$p.adj < 0.05, na.rm=TRUE),
  elapsed_seconds=unname(timing[["elapsed"]]), warnings=paste(unique(warnings_seen), collapse=" | "),
  result_columns=paste(colnames(DR), collapse=";"),
  stringsAsFactors=FALSE
)
utils::write.table(param, param_path, sep="\t", quote=FALSE, row.names=FALSE, na="")
cat("END", stem, "elapsed_s", unname(timing[["elapsed"]]), "genes", nrow(DR), "FDR<.05", sum(DR$p.adj < 0.05, na.rm=TRUE), "WT_edges", wt_out, "KO_edges", ko_out, "\n")
