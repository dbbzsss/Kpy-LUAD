suppressPackageStartupMessages({
  library(edgeR)
})

root <- "external_data/KPY_FIG3E_R2_RUN"
runtime <- file.path(root, "07_runtime")
results <- file.path(root, "02_results")
state <- read.delim(file.path(results, "l3_receiver_support_and_pairing.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
meta_all <- read.delim(file.path(runtime, "pseudobulk_sample_metadata.tsv"), check.names = FALSE, stringsAsFactors = FALSE)

read_counts <- function(family) {
  path <- file.path(runtime, paste0(tolower(family), "_pseudobulk_counts.tsv.gz"))
  if (!file.exists(path)) stop("Missing count matrix: ", path)
  x <- read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(names(x)[1], "gene_symbol")) stop("Unexpected count matrix schema: ", family)
  genes <- x$gene_symbol
  mat <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(mat) <- "integer"
  rownames(mat) <- genes
  mat
}

all_deg <- list()
summary_rows <- list()
log_lines <- c("Patient-paired edgeR quasi-likelihood analysis across all frozen receiver L3 states.", paste("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))

for (family in c("Macrophage", "DC", "CAF")) {
  cat("Loading", family, "pseudobulk counts...\n")
  full_mat <- read_counts(family)
  ids <- state$analysis_id[state$receiver_family == family]
  for (analysis_id in ids) {
    s <- state[state$analysis_id == analysis_id, , drop = FALSE]
    m <- meta_all[meta_all$analysis_id == analysis_id, , drop = FALSE]
    if (nrow(m) == 0 || nrow(m) %% 2 != 0) {
      summary_rows[[analysis_id]] <- data.frame(analysis_id = analysis_id, DE_status = "NOT_ESTIMABLE_NO_BALANCED_PAIRED_SAMPLES", genes_tested = 0, up_DE_FDR_lt_0_05 = 0, warning = "", stringsAsFactors = FALSE)
      next
    }
    if (length(unique(m$patient_id)) < 2 || !all(c("receiver_state", "lineage_comparator") %in% unique(m$state))) {
      summary_rows[[analysis_id]] <- data.frame(analysis_id = analysis_id, DE_status = "NOT_ESTIMABLE_LT_2_PAIRED_PATIENTS", genes_tested = 0, up_DE_FDR_lt_0_05 = 0, warning = "", stringsAsFactors = FALSE)
      next
    }
    if (!all(m$sample_key %in% colnames(full_mat))) stop("Sample keys missing from count matrix: ", analysis_id)
    mat <- full_mat[, m$sample_key, drop = FALSE]
    if (!identical(colnames(mat), as.character(m$sample_key))) stop("Count/metadata sample order mismatch: ", analysis_id)
    m$patient_id <- factor(m$patient_id)
    m$state <- factor(m$state, levels = c("lineage_comparator", "receiver_state"))
    design <- model.matrix(~ patient_id + state, data = m)
    if (qr(design)$rank != ncol(design)) {
      summary_rows[[analysis_id]] <- data.frame(analysis_id = analysis_id, DE_status = "NOT_ESTIMABLE_NON_FULL_RANK", genes_tested = 0, up_DE_FDR_lt_0_05 = 0, warning = "design rank deficient", stringsAsFactors = FALSE)
      next
    }
    warning_text <- character()
    fit_status <- "PASS"
    tab <- tryCatch(withCallingHandlers({
      y <- DGEList(counts = mat)
      keep <- filterByExpr(y, design = design)
      if (sum(keep) < 10) stop("Fewer than 10 genes pass filterByExpr")
      y <- y[keep, , keep.lib.sizes = FALSE]
      y <- calcNormFactors(y, method = "TMM")
      y <- estimateDisp(y, design, robust = TRUE)
      fit <- glmQLFit(y, design, robust = TRUE)
      coef <- which(colnames(design) == "statereceiver_state")
      if (length(coef) != 1) stop("Could not identify receiver-state coefficient")
      qlf <- glmQLFTest(fit, coef = coef)
      z <- topTags(qlf, n = Inf, sort.by = "PValue")$table
      z$gene_symbol <- rownames(z)
      z
    }, warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      fit_status <<- paste0("FAILED:", conditionMessage(e))
      NULL
    })
    if (is.null(tab)) {
      summary_rows[[analysis_id]] <- data.frame(analysis_id = analysis_id, DE_status = fit_status, genes_tested = 0, up_DE_FDR_lt_0_05 = 0, warning = paste(unique(warning_text), collapse = " | "), stringsAsFactors = FALSE)
      next
    }
    tested <- data.frame(gene_symbol = rownames(full_mat), stringsAsFactors = FALSE)
    tested <- merge(tested, tab, by = "gene_symbol", all.x = TRUE, sort = FALSE)
    tested$analysis_id <- analysis_id
    tested$receiver_family <- s$receiver_family
    tested$L2_final_display <- s$L2_final_display
    tested$L3_final_display <- s$L3_final_display
    tested$n_paired_patients <- length(unique(m$patient_id))
    tested$n_target_cells <- s$paired_target_cells
    tested$n_comparator_cells <- s$paired_comparator_cells
    tested$DE_direction <- ifelse(is.na(tested$logFC), NA_character_, ifelse(tested$logFC > 0, "higher_in_L3_state", ifelse(tested$logFC < 0, "higher_in_sibling_states", "tie")))
    tested$is_DE_up <- !is.na(tested$FDR) & tested$FDR < 0.05 & tested$logFC > 0
    all_deg[[analysis_id]] <- tested
    summary_rows[[analysis_id]] <- data.frame(analysis_id = analysis_id, DE_status = "PASS", genes_tested = sum(!is.na(tested$PValue)), up_DE_FDR_lt_0_05 = sum(tested$is_DE_up, na.rm = TRUE), warning = paste(unique(warning_text), collapse = " | "), stringsAsFactors = FALSE)
    cat("Completed", analysis_id, "paired patients", length(unique(m$patient_id)), "up genes", sum(tested$is_DE_up, na.rm = TRUE), "\n")
  }
  rm(full_mat); gc(verbose = FALSE)
}

deg <- if (length(all_deg)) do.call(rbind, all_deg) else data.frame()
summary <- do.call(rbind, summary_rows)
state$DE_status_extraction <- state$DE_status
state$DE_status <- summary$DE_status[match(state$analysis_id, summary$analysis_id)]
state$genes_tested <- summary$genes_tested[match(state$analysis_id, summary$analysis_id)]
state$up_DE_FDR_lt_0_05 <- summary$up_DE_FDR_lt_0_05[match(state$analysis_id, summary$analysis_id)]
state$warning <- summary$warning[match(state$analysis_id, summary$analysis_id)]
state$DE_status[is.na(state$DE_status)] <- "NOT_ESTIMABLE_NO_PAIRED_MODEL"
state$genes_tested[is.na(state$genes_tested)] <- 0
state$up_DE_FDR_lt_0_05[is.na(state$up_DE_FDR_lt_0_05)] <- 0
write.table(deg, gzfile(file.path(results, "l3_receiver_state_DEG.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
geneset <- if (nrow(deg)) deg[deg$is_DE_up %in% TRUE, c("analysis_id", "receiver_family", "L2_final_display", "L3_final_display", "gene_symbol", "logFC", "logCPM", "PValue", "FDR", "n_paired_patients", "n_target_cells", "n_comparator_cells"), drop = FALSE] else data.frame()
write.table(geneset, gzfile(file.path(results, "l3_receiver_geneset_oi.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(state, file.path(results, "l3_receiver_support_and_pairing.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
log_lines <- c(log_lines, paste("Finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), paste("Analyzed states:", nrow(state)), paste("DE PASS:", sum(state$DE_status == "PASS")), paste("Geneset rows:", nrow(geneset)))
writeLines(log_lines, file.path(root, "06_logs", "all_l3_edgeR.log"))
cat("DONE: states", nrow(state), "pass", sum(state$DE_status == "PASS"), "target rows", nrow(geneset), "\n")
