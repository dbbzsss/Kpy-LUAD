task_lib <- "external_data/KPY_FIG3E_RLIB_20261025T152244Z"
.libPaths(c(task_lib, .libPaths()))
suppressPackageStartupMessages(library(nichenetr))

root <- "external_data/KPY_FIG3E_R2_RUN"
runtime <- file.path(root, "07_runtime")
results <- file.path(root, "02_results")
prior <- "external_data/KPY_FIG3E_RLIB_20261025T152244Z/output/07_runtime/resources"
ltm_path <- file.path(prior, "ligand_target_matrix_nsga2r_final.rds")
lr_path <- file.path(prior, "lr_network_human_21122021.rds")
if (!file.exists(ltm_path) || file.info(ltm_path)$size != 262116605) stop("Official human ligand-target matrix missing/incorrect size")
if (!file.exists(lr_path) || file.info(lr_path)$size != 20724) stop("Official human LR prior missing/incorrect size")

ltm <- readRDS(ltm_path)
if (!is.matrix(ltm) || is.null(rownames(ltm)) || is.null(colnames(ltm))) stop("NicheNet ligand-target matrix has unexpected structure")
lr <- as.data.frame(readRDS(lr_path), stringsAsFactors = FALSE)
if (!all(c("from", "to") %in% names(lr))) stop("Unexpected LR prior schema")
lr$from <- as.character(lr$from); lr$to <- as.character(lr$to)

state <- read.delim(file.path(results, "l3_receiver_support_and_pairing.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
deg <- read.delim(gzfile(file.path(results, "l3_receiver_state_DEG.tsv.gz")), check.names = FALSE, stringsAsFactors = FALSE)
background <- read.delim(gzfile(file.path(results, "receiver_expressed_background.tsv.gz")), check.names = FALSE, stringsAsFactors = FALSE)
receiver_expr <- read.delim(file.path(results, "receiver_receptor_expression.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
sender_expr <- read.delim(file.path(root, "01_inputs", "frozen_sender_ligand_expression_reused.tsv"), check.names = FALSE, stringsAsFactors = FALSE)

family_ligand <- c(Macrophage = "MIF", DC = "MIF", CAF = "MDK")
family_receptors <- list(Macrophage = c("CD74", "CD44"), DC = c("CD74", "CXCR4"), CAF = "LRP1")
contains_component <- function(x, component) x == component | grepl(paste0("(^|[_+;|])", component, "($|[_+;|])"), x)
activity_rows <- list(); target_rows <- list(); receptor_rows <- list(); selected_rows <- list(); bg_in_model <- list(); state_qc <- list()

for (i in seq_len(nrow(state))) {
  s <- state[i, , drop = FALSE]
  aid <- as.character(s$analysis_id)
  family <- as.character(s$receiver_family)
  ligand <- unname(family_ligand[family])
  receptors <- family_receptors[[family]]
  b <- background[background$analysis_id == aid, , drop = FALSE]
  b$expressed_at_least_10pct <- toupper(as.character(b$expressed_at_least_10pct)) %in% c("TRUE", "T", "1")
  b$in_model <- b$gene_symbol %in% rownames(ltm)
  bg <- unique(b$gene_symbol[b$expressed_at_least_10pct & b$in_model])
  d <- deg[deg$analysis_id == aid & !is.na(deg$PValue), , drop = FALSE]
  gs_all <- unique(d$gene_symbol[d$is_DE_up %in% TRUE])
  gs <- intersect(intersect(gs_all, bg), rownames(ltm))
  bg_in_model[[aid]] <- transform(b, included_in_NicheNet_background = expressed_at_least_10pct & in_model)

  send <- sender_expr[sender_expr$gene_symbol == ligand, , drop = FALSE]
  sender_pass <- nrow(send) > 0 && is.finite(send$pct_cells_detected[1]) && send$pct_cells_detected[1] >= 10
  lr_edges <- lr[lr$from == ligand & vapply(lr$to, function(to) any(vapply(receptors, function(rec) contains_component(to, rec), logical(1))), logical(1)), , drop = FALSE]
  lr_pass <- nrow(lr_edges) > 0
  model_pass <- ligand %in% colnames(ltm)
  potential <- if (sender_pass && lr_pass && model_pass) ligand else character()
  act <- NULL
  activity_status <- if (length(gs) == 0) "NOT_EVALUABLE_NO_UP_DE_TARGETS" else if (!length(potential)) "NOT_EVALUABLE_SENDER_OR_LR_OR_MODEL_GATE" else "PASS"
  if (length(gs) > 0 && length(potential) > 0) {
    act <- tryCatch(nichenetr::predict_ligand_activities(geneset = gs, background_expressed_genes = bg, ligand_target_matrix = ltm, potential_ligands = potential, single = TRUE), error = function(e) { activity_status <<- paste0("FAILED:", conditionMessage(e)); NULL })
  }
  if (is.null(act) || !nrow(act)) {
    act <- data.frame(test_ligand = ligand, auroc = NA_real_, aupr = NA_real_, aupr_corrected = NA_real_, pearson = NA_real_, stringsAsFactors = FALSE)
  }
  act$analysis_id <- aid; act$receiver_family <- family; act$L2_final_display <- s$L2_final_display; act$L3_final_display <- s$L3_final_display
  act$designated_ligand <- ligand; act$geneset_up_DE <- length(gs_all); act$geneset_in_background_and_model <- length(gs); act$background_size <- length(bg); act$activity_status <- activity_status
  act$activity_scope <- "Single prespecified candidate ligand per receiver family; not a whole-ligand screen."
  activity_rows[[aid]] <- act

  for (rec in receptors) {
    edges <- lr[lr$from == ligand & vapply(lr$to, contains_component, logical(1), component = rec), , drop = FALSE]
    ex <- receiver_expr[receiver_expr$analysis_id == aid & receiver_expr$gene_symbol == rec, , drop = FALSE]
    receptor_rows[[length(receptor_rows) + 1L]] <- data.frame(
      analysis_id = aid, receiver_family = family, L2_final_display = s$L2_final_display, L3_final_display = s$L3_final_display,
      candidate_ligand = ligand, receptor_component = rec, prior_LR_edge_count = nrow(edges),
      prior_edge_labels = if (nrow(edges)) paste(unique(edges$to), collapse = ";") else "NONE",
      pct_receiver_cells_detected = if (nrow(ex)) ex$pct_cells_detected[1] else NA_real_,
      mean_log1p_CPM10k = if (nrow(ex)) ex$mean_log1p_CPM10k[1] else NA_real_,
      interpretation = "Prior compatibility and receiver mRNA only; not receptor activation or ligand-induced causality.", stringsAsFactors = FALSE)
  }

  if (length(gs) > 0 && length(potential) > 0) {
    w <- as.numeric(ltm[gs, ligand]); names(w) <- gs
    de_idx <- match(gs, d$gene_symbol); bg_idx <- match(gs, b$gene_symbol)
    target_rows[[aid]] <- data.frame(
      analysis_id = aid, receiver_family = family, L2_final_display = s$L2_final_display, L3_final_display = s$L3_final_display,
      ligand = ligand, target = gs, regulatory_potential = unname(w[gs]), target_in_state_up_DE_geneset = TRUE,
      target_fraction_detected = b$fraction_detected[bg_idx], target_logFC = d$logFC[de_idx], target_FDR = d$FDR[de_idx],
      stringsAsFactors = FALSE)
    markers <- unique(unlist(regmatches(as.character(s$L3_final_display), gregexpr("[A-Z0-9]+(?=\\+)", as.character(s$L3_final_display), perl = TRUE))))
    keep <- names(w) %in% gs & is.finite(w) & w > 0
    keep <- keep & !(names(w) %in% markers)
    keep <- keep & b$expressed_at_least_10pct[match(names(w), b$gene_symbol)]
    cand <- data.frame(target = names(w)[keep], weight = unname(w[keep]), stringsAsFactors = FALSE)
    cand <- cand[order(-cand$weight, cand$target), , drop = FALSE]
    cand <- head(cand, 5)
    if (nrow(cand)) {
      cand$analysis_id <- aid; cand$receiver_family <- family; cand$L2_final_display <- s$L2_final_display; cand$L3_final_display <- s$L3_final_display
      cand$ligand <- ligand; cand$selection_rule <- "Top 5 positive NicheNet weights among state-up-DE, >=10%-expressed targets, excluding marker symbols in frozen L3 label; fewer if unavailable."
      cand$target_logFC <- d$logFC[match(cand$target, d$gene_symbol)]; cand$target_FDR <- d$FDR[match(cand$target, d$gene_symbol)]
      cand$target_fraction_detected <- b$fraction_detected[match(cand$target, b$gene_symbol)]
      selected_rows[[aid]] <- cand
    }
  }
  state_qc[[aid]] <- data.frame(analysis_id = aid, receiver_family = family, L2_final_display = s$L2_final_display, L3_final_display = s$L3_final_display,
    cells_all = s$cells_all, patients_all = s$patients_all, paired_patients = s$paired_patients, paired_target_cells = s$paired_target_cells,
    up_DE_genes = length(gs_all), mapped_expressed_targets = length(gs), background_genes = length(bg), ligand = ligand,
    sender_expression_pct = if (nrow(send)) send$pct_cells_detected[1] else NA_real_, sender_pass_ge_10pct = sender_pass,
    lr_prior_support = lr_pass, ligand_in_ltm = model_pass, receptor_any_detected = any(vapply(receptors, function(g) { z <- receiver_expr[receiver_expr$analysis_id == aid & receiver_expr$gene_symbol == g, , drop = FALSE]; nrow(z) > 0 && z$pct_cells_detected[1] > 0 }, logical(1))),
    activity_status = activity_status, selected_targets = if (aid %in% names(selected_rows)) nrow(selected_rows[[aid]]) else 0,
    stringsAsFactors = FALSE)
  cat("NicheNet", aid, "state", s$L3_final_display, "up DE", length(gs), "activity", activity_status, "selected", if (aid %in% names(selected_rows)) nrow(selected_rows[[aid]]) else 0, "\n")
}

write.table(do.call(rbind, activity_rows), file.path(results, "l3_nichenet_ligand_activity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(if (length(target_rows)) do.call(rbind, target_rows) else data.frame(), gzfile(file.path(results, "l3_nichenet_ligand_target_all.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(do.call(rbind, receptor_rows), file.path(results, "l3_nichenet_receptor_support.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(do.call(rbind, bg_in_model), gzfile(file.path(results, "l3_receiver_expressed_background.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(if (length(selected_rows)) do.call(rbind, selected_rows) else data.frame(), file.path(results, "l3_figure3d_selected_targets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(do.call(rbind, state_qc), file.path(results, "l3_nichenet_state_QA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("NicheNet complete; frozen L3 states:", nrow(state), "selected target rows:", sum(vapply(selected_rows, nrow, integer(1))), "\n")
