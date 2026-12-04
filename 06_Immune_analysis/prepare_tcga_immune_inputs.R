options(stringsAsFactors = FALSE)

root <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
d2 <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
d3 <- "external_data/KPY_FIG4_D3_TEMPLATE_KM_TIME_ROC_20261103T120723Z"

pred_path <- file.path(d2, "05_COHORT_PREDICTIONS", "TEN_COHORT_PATIENT_PREDICTIONS.tsv.gz")
model_ready_path <- file.path(d2, "02_FROZEN_DATA", "TCGA_MODEL_READY_PATIENTS.tsv")
model_path <- file.path(d2, "04_MODELS", "RSF", "RSF_selected_final_model.rds")
risk_group_path <- file.path(d3, "02_RISK_GROUPS", "TEN_COHORT_RSF_RISK_GROUPS.tsv.gz")
cutoff_path <- file.path(d3, "02_RISK_GROUPS", "COHORT_MEDIAN_CUTOFFS.tsv")

required <- c(pred_path, model_ready_path, model_path, risk_group_path, cutoff_path)
existence <- file.exists(required)
if (!all(existence)) {
  cat(paste0(ifelse(existence, "FOUND  ", "MISSING"), " | ", required, collapse = "\n"), "\n")
  stop("One or more frozen Figure 4 inputs are missing.")
}

pred <- read.delim(gzfile(pred_path), check.names = FALSE)
model_ready <- read.delim(model_ready_path, check.names = FALSE)
groups <- read.delim(gzfile(risk_group_path), check.names = FALSE)
cutoffs <- read.delim(cutoff_path, check.names = FALSE)

required_pred <- c("cohort", "patient_id", "sample_id", "algorithm", "OS_time", "OS_event", "risk_score", "score_source")
required_group <- c("cohort", "patient_id", "sample_id", "RSF_risk_score", "cohort_median", "risk_group", "score_source")
if (!all(required_pred %in% names(pred))) stop("D2 predictions schema mismatch.")
if (!all(required_group %in% names(groups))) stop("D3 risk-group schema mismatch.")

pred_tcga <- pred[pred$cohort == "TCGA_LUAD" & pred$algorithm == "RSF" &
                    pred$score_source == "TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX", , drop = FALSE]
group_tcga <- groups[groups$cohort == "TCGA_LUAD", , drop = FALSE]
cut_tcga <- cutoffs[cutoffs$cohort == "TCGA_LUAD", , drop = FALSE]
if (nrow(pred_tcga) != 504L || nrow(group_tcga) != 504L || nrow(cut_tcga) != 1L) {
  stop(sprintf("Frozen cohort count mismatch: D2=%d, D3=%d, cutoff rows=%d.", nrow(pred_tcga), nrow(group_tcga), nrow(cut_tcga)))
}
if (anyDuplicated(pred_tcga$patient_id) || anyDuplicated(group_tcga$patient_id)) stop("Duplicate TCGA patient IDs in frozen score/group inputs.")
if (anyDuplicated(pred_tcga$sample_id) || anyDuplicated(group_tcga$sample_id)) stop("Duplicate TCGA sample IDs in frozen score/group inputs.")

key <- c("patient_id", "sample_id")
joined <- merge(pred_tcga, group_tcga, by = key, all = TRUE, sort = FALSE, suffixes = c("_D2", "_D3"))
if (nrow(joined) != 504L || anyNA(joined$RSF_risk_score) || anyNA(joined$risk_score)) stop("D2/D3 patient-level score join is incomplete.")
if (any(abs(joined$risk_score - joined$RSF_risk_score) > 1e-10)) stop("D2 and Figure 4C risk scores differ; refusing to substitute/recalculate.")
if (any(joined$score_source_D2 != joined$score_source_D3)) stop("D2/D3 score source labels do not match.")

cut_value <- as.numeric(cut_tcga$median_cutoff[1])
if (any(abs(joined$cohort_median - cut_value) > 1e-10)) stop("Patient-level median differs from frozen Figure 4C cutoff.")
recomputed_group <- ifelse(joined$RSF_risk_score > cut_value, "High risk", "Low risk")
if (any(recomputed_group != joined$risk_group)) stop("Frozen Figure 4C group labels do not match the stated cutoff rule.")

mr <- model_ready[model_ready$cohort == "TCGA_LUAD", , drop = FALSE]
if (nrow(mr) != 504L || anyDuplicated(mr$patient_id)) stop("TCGA model-ready roster does not contain 504 unique patients.")
if (!setequal(mr$patient_id, joined$patient_id)) stop("Frozen model-ready patients do not equal the Figure 4C risk-score patients.")

out <- data.frame(
  cohort = "TCGA_LUAD",
  patient_id = joined$patient_id,
  sample_id = joined$sample_id,
  RSF_score = joined$RSF_risk_score,
  risk_median_cutoff = cut_value,
  risk_group = joined$risk_group,
  score_source = joined$score_source_D3,
  stringsAsFactors = FALSE
)
out <- out[order(out$patient_id), , drop = FALSE]

out_path <- file.path(root, "01_FROZEN_RISK", "TCGA_RSF_RISK_504.tsv")
write.table(out, out_path, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = "")

qc <- data.frame(
  check = c("D2_RSFPREDICTION_ROWS", "D3_RISK_GROUP_ROWS", "UNIQUE_PATIENTS", "UNIQUE_SAMPLES",
            "D2_D3_SCORE_MATCH", "FIXED_MEDIAN_MATCH", "RISK_GROUP_RECONSTRUCTION", "HIGH_RISK_N",
            "LOW_RISK_N", "MODEL_READY_PATIENT_SET_MATCH", "RISK_SCORE_SOURCE"),
  status = c("PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS"),
  value = c(nrow(pred_tcga), nrow(group_tcga), length(unique(out$patient_id)), length(unique(out$sample_id)),
            sprintf("max_abs_diff=%.12g", max(abs(joined$risk_score - joined$RSF_risk_score))),
            sprintf("%.12g", cut_value), "High iff score > frozen TCGA median; Low otherwise",
            sum(out$risk_group == "High risk"), sum(out$risk_group == "Low risk"),
            "exact 504-patient set", unique(out$score_source)),
  stringsAsFactors = FALSE
)
write.table(qc, file.path(root, "01_FROZEN_RISK", "RISK_MATCH_QC.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

manifest <- data.frame(
  role = c("D2 patient-level RSF predictions", "D2 TCGA model-ready patient roster", "D2 fitted RSF object",
           "D3 Figure 4C frozen risk groups", "D3 frozen cohort median cutoffs"),
  path = required,
  bytes = file.info(required)$size,
  stringsAsFactors = FALSE
)
write.table(manifest, file.path(root, "01_FROZEN_RISK", "INPUT_MANIFEST.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("PASS: locked %d TCGA-LUAD patients; High=%d, Low=%d; cutoff=%.12g\n",
            nrow(out), sum(out$risk_group == "High risk"), sum(out$risk_group == "Low risk"), cut_value))
cat("No model fitting, risk direction change, or threshold re-selection was performed.\n")
