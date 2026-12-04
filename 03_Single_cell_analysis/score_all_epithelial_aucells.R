options(stringsAsFactors = FALSE, width = 180)
.libPaths(c("external_data/KPYV2_RLIB", .libPaths()))
suppressPackageStartupMessages(library(AUCell))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(reticulate))
use_python("external_data/ANACONDA/python.exe", required = TRUE)

base <- "external_data/KPY_FGHI_IO_20261023T181424Z/out_v15"
root <- "external_data/KPY_FGHI_IO_20261023T181424Z"
tabdir <- file.path(base, "02_tables")
auditdir <- file.path(base, "06_audit")
logdir <- file.path(base, "05_logs")
log_path <- file.path(logdir, "V15_AUCELL_RUN.log")
sink(log_path, split = TRUE)
start_time <- Sys.time()
cat("V15_AUCELL_START_UTC=2026-10-24T", format(start_time, "%H:%M:%S", tz = "UTC"), "Z\n", sep = "")
cat("R=", R.version.string, "; AUCell=", as.character(packageVersion("AUCell")), "; Matrix=", as.character(packageVersion("Matrix")), "\n", sep = "")
stopifnot(as.character(packageVersion("AUCell")) == "1.34.0")

roster <- fread(file.path(auditdir, "V15_EPITHELIAL_FROZEN_ROSTER.tsv.gz"), showProgress = FALSE)
gene_map <- fread(file.path(tabdir, "FIG2V15_GENE_SET_MAPPING.tsv"), showProgress = FALSE)
py_features <- unique(gene_map[set == "KEGG_Pyruvate_metabolism" & mapped == TRUE, feature_id])
upkpy_features <- unique(gene_map[set == "frozen_upKpy_314" & mapped == TRUE, feature_id])
if (length(py_features) != 37L || length(upkpy_features) != 299L) stop("Frozen gene mapping changed; do not continue")

h5ad <- normalizePath(file.path(root, "integration", "objects", "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"), winslash = "/", mustWork = TRUE)
py_run_string(sprintf("import anndata; adata=anndata.read_h5ad(r'%s', backed='r'); obs_ids=adata.obs_names.astype(str).tolist(); var_ids=adata.var_names.astype(str).tolist(); nobs,nvar=adata.shape; adata.file.close()", h5ad))
obs_ids <- as.character(py_to_r(py$obs_ids))
var_ids <- as.character(py_to_r(py$var_ids))
cell_index <- match(roster$cell_id, obs_ids)
if (anyNA(cell_index) || anyDuplicated(cell_index) || anyDuplicated(roster$cell_id)) stop("Frozen epithelial cell IDs do not map one-to-one into H5AD")
n_features <- length(var_ids)
auc_max_rank <- as.integer(ceiling(0.05 * n_features))
if (n_features != 17226L || auc_max_rank != 862L) stop("Feature universe or aucMaxRank differs from frozen Figure 2 method")
cat("CELLS=", nrow(roster), "; PATIENTS=", uniqueN(roster$patient_id), "; DATASETS=", uniqueN(roster$dataset), "; FEATURES=", n_features, "; aucMaxRank=", auc_max_rank, "; pyruvate_genes=", length(py_features), "; upKpy_genes=", length(upkpy_features), "\n", sep = "")

py_run_string(sprintf("import h5py, numpy as np, scipy.sparse as sp; hf=h5py.File(r'%s','r'); cnt=hf['layers/counts']; n_features=%d", h5ad, n_features))
py_run_string("def read_counts_chunk(start, end):\n    ptr = np.asarray(cnt['indptr'][start:end+1], dtype=np.int64)\n    lo = int(ptr[0]); hi = int(ptr[-1])\n    dat = np.asarray(cnt['data'][lo:hi])\n    idx = np.asarray(cnt['indices'][lo:hi], dtype=np.int64)\n    csr = sp.csr_matrix((dat, idx, ptr - lo), shape=(end-start, n_features))\n    return csr.T.tocsc()")

auc_scores <- matrix(NA_real_, nrow = 2L, ncol = nrow(roster), dimnames = list(c("pyruvate_aucell", "upkpy_aucell"), roster$cell_id))
batch_width <- 1000L
starts <- unique(((cell_index - 1L) %/% batch_width) * batch_width)
set.seed(20261023)
for (k in seq_along(starts)) {
  lo0 <- as.integer(starts[[k]])
  hi0 <- as.integer(min(lo0 + batch_width, length(obs_ids)))
  ii <- which(cell_index > lo0 & cell_index <= hi0)
  if (!length(ii)) next
  xr <- py_to_r(py$read_counts_chunk(lo0, hi0))
  if (!inherits(xr, "sparseMatrix")) stop("H5AD count chunk did not convert to a sparse R matrix")
  local <- cell_index[ii] - lo0
  expr <- xr[, local, drop = FALSE]
  if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")
  rownames(expr) <- var_ids
  colnames(expr) <- roster$cell_id[ii]
  ranks <- AUCell_buildRankings(expr, plotStats = FALSE, splitByBlocks = FALSE, keepZeroesAsNA = FALSE, verbose = FALSE)
  auc <- AUCell_calcAUC(list(Pyruvate_metabolism = py_features, upKpy_314 = upkpy_features), ranks, normAUC = TRUE, aucMaxRank = auc_max_rank, verbose = FALSE)
  sc <- as.matrix(AUCell::getAUC(auc))
  if (!all(c("Pyruvate_metabolism", "upKpy_314") %in% rownames(sc))) stop("AUCell returned unexpected gene-set names")
  auc_scores["pyruvate_aucell", ii] <- sc["Pyruvate_metabolism", match(roster$cell_id[ii], colnames(sc))]
  auc_scores["upkpy_aucell", ii] <- sc["upKpy_314", match(roster$cell_id[ii], colnames(sc))]
  if (k %% 15L == 0L || k == length(starts)) cat("PROGRESS batch=", k, "/", length(starts), " scored_cells=", sum(is.finite(auc_scores[1L, ])), " elapsed_min=", round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 2), "\n", sep = "")
  rm(xr, expr, ranks, auc, sc); gc(verbose = FALSE)
}
py_run_string("hf.close()")
if (any(!is.finite(auc_scores))) stop("At least one epithelial cell did not receive both AUCell scores")
if (any(auc_scores < 0 | auc_scores > 1)) stop("Normalized AUCell score outside [0,1]")

scored <- copy(roster)
scored[, `:=`(pyruvate_aucell = as.numeric(auc_scores["pyruvate_aucell", ]), upkpy_aucell = as.numeric(auc_scores["upkpy_aucell", ]), AUCell_aucMaxRank = auc_max_rank, AUCell_normAUC = TRUE)]
scored <- scored[, .(cell_id, dataset, patient_id, malignancy_label, pathology_stage, UMAP_1, UMAP_2, pyruvate_aucell, upkpy_aucell, AUCell_aucMaxRank, AUCell_normAUC)]
fwrite(scored, file.path(tabdir, "FIG2V15_ALL_EPITHELIAL_AUCELL_SCORES.tsv.gz"), sep = "\t", compress = "gzip", na = "NA")

patient_mal <- scored[malignancy_label %in% c("Normal epithelial", "Malignant epithelial"), .(n_cells = .N, pyruvate_patient_median = median(pyruvate_aucell), upkpy_patient_median = median(upkpy_aucell)), by = .(dataset, patient_id, malignancy_label)]
fwrite(patient_mal, file.path(tabdir, "FIG2V15_PATIENT_MALIGNANCY_SCORE_SUMMARIES.tsv"), sep = "\t", na = "NA")
stage_patient <- scored[dataset == "GSE189357" & malignancy_label == "Malignant epithelial" & pathology_stage %in% c("AIS", "MIA", "IAC"), .(n_cells = .N, pyruvate_patient_median = median(pyruvate_aucell), upkpy_patient_median = median(upkpy_aucell)), by = .(patient_id, pathology_stage)]
fwrite(stage_patient, file.path(tabdir, "FIG2V15_GSE189357_STAGE_PATIENT_SUMMARIES.tsv"), sep = "\t", na = "NA")

cell_counts <- scored[, .(cells = .N, patients = uniqueN(patient_id)), by = .(dataset, malignancy_label, pathology_stage)][order(dataset, malignancy_label, pathology_stage)]
fwrite(cell_counts, file.path(tabdir, "FIG2V15_SCORE_COUNTS.tsv"), sep = "\t", na = "NA")
score_qc <- data.table(
  metric = c("scored_cells", "unique_cell_ids", "unique_patients", "datasets", "finite_pyruvate_scores", "finite_upkpy_scores", "pyruvate_min", "pyruvate_max", "pyruvate_median", "upkpy_min", "upkpy_max", "upkpy_median", "AUCell_aucMaxRank", "AUCell_normAUC"),
  value = c(nrow(scored), uniqueN(scored$cell_id), uniqueN(scored$patient_id), uniqueN(scored$dataset), sum(is.finite(scored$pyruvate_aucell)), sum(is.finite(scored$upkpy_aucell)), min(scored$pyruvate_aucell), max(scored$pyruvate_aucell), median(scored$pyruvate_aucell), min(scored$upkpy_aucell), max(scored$upkpy_aucell), median(scored$upkpy_aucell), auc_max_rank, TRUE)
)
fwrite(score_qc, file.path(tabdir, "FIG2V15_SCORE_QA.tsv"), sep = "\t", na = "NA")
cat("SCORES_WRITTEN=", nrow(scored), "; finite_py=", sum(is.finite(scored$pyruvate_aucell)), "; finite_upkpy=", sum(is.finite(scored$upkpy_aucell)), "\n", sep = "")
cat("V15_AUCELL_COMPLETE=TRUE; elapsed_min=", round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 2), "\n", sep = "")
sink()
