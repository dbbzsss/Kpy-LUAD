options(stringsAsFactors = FALSE)
local_libs <- c("external_data/KPYV2_RLIB", "external_data/KPY2C_WORK/00_admin/Rlib")
.libPaths(unique(c(local_libs[file.exists(local_libs)], .libPaths())))

root <- "external_data/KPY_FIG3A_R1_20261024143648Z"
tmp <- file.path(root, "06_intermediate")
out <- file.path(root, "02_results")
log_file <- file.path(root, "06_logs", "cellchat_run.log")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)

cat("START_UTC\t", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat("R_VERSION\t", R.version.string, "\n", sep = "")
cat("CELLCHAT_VERSION\t", as.character(packageVersion("CellChat")), "\n", sep = "")
cat("INPUT_POLICY\tFrozen H5AD, labels and AUCell inputs were read-only; no clinical outcomes accessed\n")

suppressPackageStartupMessages({
  library(CellChat)
  library(Matrix)
  library(data.table)
})

meta_path <- file.path(tmp, "CELLCHAT_CELL_METADATA.tsv.gz")
feat_path <- file.path(tmp, "CELLCHAT_FEATURES.tsv")
mat_path <- file.path(tmp, "CELLCHAT_LOG1P_NORM_EXPR.mtx.gz")
meta <- fread(meta_path, na.strings = c("", "NA"))
features <- fread(feat_path)
expr <- readMM(gzfile(mat_path))
expr <- as(expr, "dgCMatrix")
if (nrow(expr) != nrow(features) || ncol(expr) != nrow(meta)) stop("Expression dimensions do not match frozen feature/cell manifests")
if (anyDuplicated(meta$cell_id) || anyDuplicated(features$gene_symbol)) stop("Duplicate cell or feature IDs")
rownames(expr) <- features$gene_symbol
colnames(expr) <- meta$cell_id
if (!identical(colnames(expr), meta$cell_id)) stop("Matrix column order differs from metadata order")

group_levels <- c(
  "High-upKpy malignant", "Low-upKpy malignant", "Macrophage", "Monocyte",
  "Dendritic cell", "Other myeloid", "T cell", "NK cell", "T/NK unresolved",
  "B cell", "Plasma cell", "B/Plasma unresolved", "Mast cell", "Endothelial",
  "Fibroblast/CAF", "Pericyte/SMC", "Innate lymphoid cell"
)
if (!all(meta$cellchat_group %in% group_levels)) stop("Unexpected CellChat group label(s)")
meta[, cellchat_group := factor(cellchat_group, levels = group_levels)]
group_n <- meta[, .N, by = cellchat_group][order(match(as.character(cellchat_group), group_levels))]
if (any(group_n$N < 10L)) stop("At least one CellChat group has fewer than min.cells=10")
cat("N_CELLS\t", ncol(expr), "\n", sep = "")
cat("N_GENES\t", nrow(expr), "\n", sep = "")
cat("N_GROUPS\t", nrow(group_n), "\n", sep = "")
cat("GROUP_COUNTS\n")
print(group_n)

data("CellChatDB.human", package = "CellChat", envir = environment())
db <- subsetDB(CellChatDB.human, search = "Secreted Signaling")
cat("DB_SECRETED_INTERACTIONS\t", nrow(db$interaction), "\n", sep = "")
cellchat <- createCellChat(object = expr, meta = as.data.frame(meta), group.by = "cellchat_group")
cellchat@DB <- db

timed <- function(label, expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- eval(substitute(expr), envir = parent.frame())
  elapsed <- proc.time()[["elapsed"]] - t0
  cat("STEP_SECONDS\t", label, "\t", sprintf("%.2f", elapsed), "\n", sep = "")
  value
}

cellchat <- timed("subsetData", subsetData(cellchat))
cellchat <- timed("identifyOverExpressedGenes", identifyOverExpressedGenes(cellchat, do.fast = FALSE))
cellchat <- timed("identifyOverExpressedInteractions", identifyOverExpressedInteractions(cellchat))
set.seed(20261024)
cellchat <- timed("computeCommunProb", computeCommunProb(
  cellchat, type = "triMean", raw.use = TRUE, population.size = FALSE,
  nboot = 100, seed.use = 20261024
))
cellchat <- timed("filterCommunication", filterCommunication(cellchat, min.cells = 10))
cellchat <- timed("computeCommunProbPathway", computeCommunProbPathway(cellchat))
cellchat <- timed("aggregateNet", aggregateNet(cellchat))
saveRDS(cellchat, file.path(tmp, "cellchat_joint_secreted_v2_1_2.rds"), compress = "xz")

receiver_groups <- group_levels[3:length(group_levels)]
high_group <- group_levels[[1]]
low_group <- group_levels[[2]]
all_comm <- subsetCommunication(cellchat, thresh = 1, slot.name = "net")
fwrite(as.data.table(all_comm), file.path(out, "cellchat_all_interactions.tsv.gz"), sep = "\t")
high <- as.data.table(subsetCommunication(cellchat, sources.use = high_group, targets.use = receiver_groups, thresh = 1, slot.name = "net"))
low <- as.data.table(subsetCommunication(cellchat, sources.use = low_group, targets.use = receiver_groups, thresh = 1, slot.name = "net"))
fwrite(high, file.path(out, "cellchat_high_interactions.tsv.gz"), sep = "\t")
fwrite(low, file.path(out, "cellchat_low_interactions.tsv.gz"), sep = "\t")

if (nrow(high)) high[, sender_stratum := "High-upKpy"]
if (nrow(low)) low[, sender_stratum := "Low-upKpy"]
pathway_rows <- rbindlist(list(high, low), fill = TRUE, use.names = TRUE)
if (nrow(pathway_rows)) {
  pathway_summary <- pathway_rows[, .(
    n_retained_LR = .N,
    summed_communication_probability = sum(prob, na.rm = TRUE),
    mean_communication_probability = mean(prob, na.rm = TRUE),
    median_native_pvalue = median(pval, na.rm = TRUE),
    n_native_p_lt_0_05 = sum(pval < 0.05, na.rm = TRUE)
  ), by = .(sender_stratum, source, target, pathway_name)][order(pathway_name, target, sender_stratum)]
} else {
  pathway_summary <- data.table(sender_stratum=character(), source=character(), target=character(), pathway_name=character(), n_retained_LR=integer(), summed_communication_probability=numeric(), mean_communication_probability=numeric(), median_native_pvalue=numeric(), n_native_p_lt_0_05=integer())
}
fwrite(pathway_summary, file.path(out, "cellchat_pathway_summary.tsv"), sep = "\t", na = "NA")

key_cols <- intersect(c("target", "interaction_name", "pathway_name", "ligand", "receptor"), intersect(names(high), names(low)))
if (!all(c("source", "target", "interaction_name") %in% key_cols)) stop("CellChat interaction output lacks expected join keys")
hi <- copy(high); lo <- copy(low)
setnames(hi, c("source", "prob", "pval"), c("source_high", "prob_high", "pval_high"))
setnames(lo, c("source", "prob", "pval"), c("source_low", "prob_low", "pval_low"))
comparison <- merge(hi, lo, by = key_cols, all = TRUE, suffixes = c("_high", "_low"))
comparison[, retained_in_both := !is.na(prob_high) & !is.na(prob_low)]
comparison[, delta_prob_high_minus_low := fifelse(retained_in_both, prob_high - prob_low, NA_real_)]
comparison[, retention_status := fifelse(retained_in_both, "retained_in_both", fifelse(!is.na(prob_high), "retained_high_only", "retained_low_only"))]
fwrite(comparison, file.path(out, "high_low_communication_comparison.tsv.gz"), sep = "\t")

# Native network count and weight summaries from the same fitted CellChat object.
net_rows <- list()
for (metric in c("count", "weight")) {
  mat <- cellchat@net[[metric]]
  if (is.null(mat)) next
  for (sender in c(high_group, low_group)) for (receiver in receiver_groups) {
    if (sender %in% rownames(mat) && receiver %in% colnames(mat)) {
      net_rows[[length(net_rows) + 1L]] <- data.table(
        sender_stratum = if (sender == high_group) "High-upKpy" else "Low-upKpy",
        source = sender, target = receiver, metric = metric,
        value = as.numeric(mat[sender, receiver])
      )
    }
  }
}
network_data <- rbindlist(net_rows, fill = TRUE)
fwrite(network_data, file.path(out, "figure3a_plotting_data.tsv"), sep = "\t")

# MIF/MDK and other requested signal families are audited from this CellChat run only.
focus_genes <- c("MDK", "MIF", "SPP1", "CXCL", "CCL")
focus <- comparison[grepl("MDK|MIF|SPP1|CXCL|CCL", paste(ligand, receptor, interaction_name, pathway_name), ignore.case = TRUE)]
if (!nrow(focus)) {
  focus_audit <- data.table(signal_family = focus_genes, found_in_cellchat = FALSE, n_high=0L, n_low=0L, direction="NOT_PRESENT_IN_RETAINED_CELLCHAT_OUTPUT")
} else {
  focus_audit <- rbindlist(lapply(focus_genes, function(g) {
    pat <- if (g %in% c("CXCL", "CCL")) paste0("(^|[^A-Z])", g, "[0-9A-Z]*") else paste0("(^|[^A-Z])", g, "([^A-Z]|$)")
    sub <- focus[grepl(pat, paste(ligand, receptor, interaction_name, pathway_name), ignore.case = TRUE)]
    data.table(signal_family=g, found_in_cellchat=nrow(sub)>0,
      n_high=sum(!is.na(sub$prob_high)), n_low=sum(!is.na(sub$prob_low)),
      direction=if (!nrow(sub)) "NOT_PRESENT_IN_RETAINED_CELLCHAT_OUTPUT" else if (any(sub$retained_in_both) && mean(sub[retained_in_both]$delta_prob_high_minus_low, na.rm=TRUE)>0) "HIGH_GREATER_ON_MEAN_SHARED_RETAINED_LR" else if (any(sub$retained_in_both) && mean(sub[retained_in_both]$delta_prob_high_minus_low, na.rm=TRUE)<0) "LOW_GREATER_ON_MEAN_SHARED_RETAINED_LR" else "NO_SHARED_RETAINED_DIRECTION" )
  }), fill=TRUE)
}
fwrite(focus_audit, file.path(out, "SIGNAL_FOCUS_AUDIT.tsv"), sep = "\t")
fwrite(focus, file.path(out, "SIGNAL_FOCUS_INTERACTIONS.tsv"), sep = "\t")

cat("N_HIGH_INTERACTIONS\t", nrow(high), "\n", sep = "")
cat("N_LOW_INTERACTIONS\t", nrow(low), "\n", sep = "")
cat("N_HIGH_LOW_JOINED\t", nrow(comparison), "\n", sep = "")
cat("CELLCHAT_OBJECT_SAVED\t", normalizePath(file.path(tmp, "cellchat_joint_secreted_v2_1_2.rds"), winslash = "/", mustWork = TRUE), "\n", sep = "")
cat("END_UTC\t", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
sink()
close(log_con)
