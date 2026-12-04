suppressPackageStartupMessages({
  library(data.table)
})

root <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
out_code <- file.path(root, "08_CODE")
review_dir <- file.path(root, "09_REVIEW")
figure_data_dir <- file.path(root, "07_FIGURE_SOURCE_DATA")
dir.create(out_code, recursive=TRUE, showWarnings=FALSE)
dir.create(review_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(figure_data_dir, recursive=TRUE, showWarnings=FALSE)

read_tsv <- function(rel) {
  p <- file.path(root, rel)
  if (!file.exists(p)) stop("Required input missing: ", rel)
  fread(p, na.strings=c("NA", "NaN", ""), showProgress=FALSE)
}
write_tsv <- function(x, rel) {
  p <- file.path(root, rel)
  dir.create(dirname(p), recursive=TRUE, showWarnings=FALSE)
  if (grepl("\\.gz$", p, ignore.case=TRUE)) {
    fwrite(x, p, sep="\t", na="NA", quote=FALSE, compress="gzip")
  } else {
    fwrite(x, p, sep="\t", na="NA", quote=FALSE)
  }
}
assert_cols <- function(x, cols, label) {
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop(label, " missing columns: ", paste(miss, collapse=", "))
}

risk <- read_tsv("01_FROZEN_RISK/TCGA_RSF_RISK_504.tsv")
assert_cols(risk, c("patient_id","sample_id","RSF_score","risk_median_cutoff","risk_group","score_source"), "frozen risk")
if (nrow(risk)!=504L || anyDuplicated(risk$patient_id) || anyDuplicated(risk$sample_id)) stop("Frozen risk roster failed 504-unique-patient/sample check")
if (!all(risk$risk_group %in% c("High risk","Low risk")) || sum(risk$risk_group=="High risk")!=252L || sum(risk$risk_group=="Low risk")!=252L) stop("Frozen risk group counts failed")
if (length(unique(risk$risk_median_cutoff))!=1L || abs(unique(risk$risk_median_cutoff)-48.6034842512761)>1e-10) stop("Frozen risk cutoff differs from contract")
if (length(unique(risk$score_source))!=1L || unique(risk$score_source)!="TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX") stop("Unexpected risk score source")

standardize_long <- function(x, module, match_level, metric_col="metric_id", val_col="value", label_col=NULL) {
  x <- as.data.table(copy(x))
  assert_cols(x, c("patient_id", metric_col, val_col), module)
  if (!is.null(label_col)) assert_cols(x, label_col, module)
  if (any(!x$patient_id %in% risk$patient_id)) stop(module, " contains patient IDs outside frozen 504-patient roster")
  ri <- match(x$patient_id, risk$patient_id)
  if ("risk_group" %in% names(x)) {
    bad <- !is.na(x$risk_group) & x$risk_group != risk$risk_group[ri]
    if (any(bad)) stop(module, " risk labels conflict with frozen roster")
  }
  x[, risk_group := risk$risk_group[ri]]
  x[, sample_id_frozen := risk$sample_id[ri]]
  x[, source_match_level := match_level]
  x[, module := module]
  setnames(x, c(metric_col,val_col), c("metric_id","value"))
  if (!is.null(label_col)) setnames(x, label_col, "metric_label")
  x
}

## A: official TIDE outputs (the four prespecified primary metrics only).
tide <- read_tsv("02_TIDE_TIL/TIDE/TIDE_PATIENT_SCORES.tsv.gz")
assert_cols(tide, c("patient_id","sample_id","risk_group","TIDE","Exclusion","MDSC"), "TIDE scores")
if (nrow(tide)!=504L || anyDuplicated(tide$patient_id)) stop("TIDE roster is not 504 unique patients")
tide_long <- melt(tide, id.vars=c("patient_id","sample_id","risk_group"), measure.vars=c("TIDE","Exclusion","MDSC"), variable.name="metric_id", value.name="value")
tide_labels <- c(TIDE="TIDE score", Exclusion="T-cell exclusion score", MDSC="MDSC score")
tide_long[, metric_label := unname(tide_labels[metric_id])]
tide_long <- standardize_long(tide_long, "FIG5A_TIDE", "EXACT_FROZEN_SAMPLE", "metric_id", "value", "metric_label")
til <- read_tsv("02_TIDE_TIL/TIL/SALTZ_TILMAP_LUAD_FROZEN_PATIENTS.tsv.gz")
til_long <- as.data.table(til)[, .(patient_id, sample_id, risk_group, metric_id="Saltz_TIL_positive_patch_percent", metric_label="Saltz image-derived TIL-positive patch percentage", value=Saltz_TIL_positive_patch_percent, source_record_id=Slide)]
til_long <- standardize_long(til_long, "FIG5A_TIL", "PATIENT_ONLY_IMAGE_SLIDE_LINK", "metric_id", "value", "metric_label")
fig5a_long <- rbindlist(list(tide_long,til_long), fill=TRUE)

## D: Thorsson TCR/BCR metrics, preserving the module's source-level adjudication.
tcr <- read_tsv("03_TCR_BCR/FIG5D/TCGA_LUAD_TCR_BCR_METRICS_LONG.tsv")
tcr <- standardize_long(tcr, "FIG5D_TCR_BCR", "PATIENT_LEVEL_SOURCE_MATCH", "metric", "value", "metric_label")

## E: genomic instability metrics. Source conflict flags are preserved and summarized separately.
genomic <- read_tsv("04_GENOMIC_INSTABILITY/FIG5E/TCGA_LUAD_ANEUPLOIDY_HRD_METRICS_LONG.tsv")
genomic <- standardize_long(genomic, "FIG5E_GENOMIC_INSTABILITY", "SAMPLE_TYPE_01_MATCH_SOURCE_NO_VIAL", "metric", "value", "metric_label")

## F: published TIMER estimates matched at exact TCGA sample barcode.
timer <- read_tsv("05_TIMER/TIMER_ESTIMATES_WIDE.tsv")
timer_vars <- setdiff(names(timer), c("patient_id","sample_id","risk_group","timer_selected_source"))
timer_long <- melt(timer, id.vars=intersect(c("patient_id","sample_id","risk_group","timer_selected_source"), names(timer)), measure.vars=timer_vars, variable.name="metric_id", value.name="value")
timer_labels <- c(B_cell="B cells", T_cell.CD4="CD4+ T cells", T_cell.CD8="CD8+ T cells", Macrophage="Macrophages", Neutrophil="Neutrophils", DC="Dendritic cells")
timer_long[, metric_label := unname(timer_labels[metric_id])]
timer_long <- standardize_long(timer_long, "FIG5F_TIMER", "EXACT_FROZEN_SAMPLE", "metric_id", "value", "metric_label")

## G: original MCP-counter scores matched at exact TCGA sample barcode.
mcp <- read_tsv("06_MCPCOUNTER/MCPCOUNTER_ESTIMATES_WIDE.tsv")
mcp_vars <- setdiff(names(mcp), c("patient_id","sample_id","risk_group"))
mcp_long <- melt(mcp, id.vars=intersect(c("patient_id","sample_id","risk_group"), names(mcp)), measure.vars=mcp_vars, variable.name="metric_id", value.name="value")
mcp_long[, metric_label := metric_id]
mcp_long <- standardize_long(mcp_long, "FIG5G_MCPCOUNTER", "EXACT_FROZEN_SAMPLE", "metric_id", "value", "metric_label")

all_long <- rbindlist(list(fig5a_long,tcr,genomic,timer_long,mcp_long), fill=TRUE, use.names=TRUE)
if (anyDuplicated(all_long[, .(module,patient_id,metric_id)])) stop("Duplicate patient-metric rows in unified source data")
write_tsv(all_long, "07_FIGURE_SOURCE_DATA/ALL_IMMUNE_PATIENT_LEVEL.tsv.gz")

## Reformat existing module summaries/statistics without refitting or retesting.
norm_tide <- read_tsv("02_TIDE_TIL/TIDE_TIL_GROUP_STATISTICS.tsv")
assert_cols(norm_tide, c("metric_id","metric","analysis_family","high_n","high_median","high_q1","high_q3","low_n","low_median","low_q1","low_q3","p_two_sided","p_report","p_numeric_status","p_log10_stable","BH_q_primary4","BH_q_primary4_report"), "FIG5A stats")
norm_tide <- norm_tide[analysis_family=="PRIMARY_FOUR", .(module="FIG5A", metric_id, metric, n_high=high_n, median_high=high_median, q1_high=high_q1, q3_high=high_q3, n_low=low_n, median_low=low_median, q1_low=low_q1, q3_low=low_q3, p=p_two_sided, p_report, p_numeric_status, p_log10_stable, fdr=BH_q_primary4, fdr_report=BH_q_primary4_report, inference_unit)]

make_group_stats <- function(group_file, test_file, module, metric_col="metric", label_col="metric_label") {
  g <- read_tsv(group_file); s <- read_tsv(test_file)
  assert_cols(g, c(metric_col,label_col,"risk_group","n_nonmissing","median","q1","q3"), paste(module,"group stats"))
  assert_cols(s, c(metric_col,"p_value","BH_FDR_figure_family"), paste(module,"test stats"))
  h <- g[risk_group=="High risk"]
  l <- g[risk_group=="Low risk"]
  z <- merge(h[, .(metric_id=get(metric_col), metric=get(label_col), n_high=n_nonmissing, median_high=median, q1_high=q1, q3_high=q3)],
             l[, .(metric_id=get(metric_col), n_low=n_nonmissing, median_low=median, q1_low=q1, q3_low=q3)], by="metric_id", all=TRUE)
  ss <- s[, .(metric_id=get(metric_col), p=p_value, fdr=BH_FDR_figure_family)]
  z <- merge(z, ss, by="metric_id", all.x=TRUE)
  z[, `:=`(module=module, inference_unit="patient-level; unpaired two-sided Wilcoxon rank-sum; p/FDR imported from frozen module output")]
  z
}
norm_d <- make_group_stats("03_TCR_BCR/FIG5D/FIG5D_GROUP_SUMMARY.tsv","03_TCR_BCR/FIG5D/FIG5D_WILCOXON_BH.tsv","FIG5D")
norm_e <- make_group_stats("04_GENOMIC_INSTABILITY/FIG5E/FIG5E_GROUP_SUMMARY.tsv","04_GENOMIC_INSTABILITY/FIG5E/FIG5E_WILCOXON_BH.tsv","FIG5E")

timer_stats <- read_tsv("05_TIMER/TIMER_HIGH_LOW_STATISTICS.tsv")
norm_f <- timer_stats[, .(module="FIG5F", metric_id=timer_output_field, metric=cell_type, n_high, median_high, q1_high, q3_high, n_low, median_low, q1_low, q3_low, p=wilcoxon_p, fdr=BH_FDR, inference_unit="patient-level; unpaired two-sided Wilcoxon rank-sum; BH across six TIMER populations")]
mcp_stats <- read_tsv("06_MCPCOUNTER/MCPCOUNTER_HIGH_LOW_STATISTICS.tsv")
norm_g <- mcp_stats[, .(module="FIG5G", metric_id=cell_type, metric=cell_type, n_high, median_high, q1_high, q3_high, n_low, median_low, q1_low, q3_low, p=wilcoxon_p, fdr=BH_FDR, inference_unit="patient-level; unpaired two-sided Wilcoxon rank-sum; BH across ten MCP-counter populations")]
all_stats <- rbindlist(list(norm_tide,norm_d,norm_e,norm_f,norm_g), fill=TRUE)
all_stats[, source_match_level := fcase(module=="FIG5A" & metric_id=="Saltz_TIL_positive_patch_percent", "PATIENT_ONLY_IMAGE_SLIDE_LINK", module=="FIG5A", "EXACT_FROZEN_SAMPLE", module=="FIG5E", "SAMPLE_TYPE_01_MATCH_SOURCE_NO_VIAL", module=="FIG5D", "PATIENT_LEVEL_SOURCE_MATCH", default="EXACT_FROZEN_SAMPLE")]
all_stats[, direction_high_vs_low := fifelse(median_high>median_low,"Higher in High risk",fifelse(median_high<median_low,"Lower in High risk","Equal medians"))]
write_tsv(all_stats, "07_FIGURE_SOURCE_DATA/ALL_IMMUNE_COMPARISONS.tsv")

## Metric-level availability and exact group-specific denominator report.
availability <- all_long[, .(n_nonmissing=sum(is.finite(as.numeric(value))), n_patients=uniqueN(patient_id[is.finite(as.numeric(value))]), n_high=sum(is.finite(as.numeric(value)) & risk_group=="High risk"), n_low=sum(is.finite(as.numeric(value)) & risk_group=="Low risk"), source_match_level=first(source_match_level)), by=.(module,metric_id,metric_label)]
setorder(availability,module,metric_id)
write_tsv(availability, "07_FIGURE_SOURCE_DATA/PATIENT_MATCH_COUNTS.tsv")

## Contract-name copies of the module result data and comparison tables.
write_tsv(tide, "02_TIDE_TIL/TIDE_RESULTS.tsv")
write_tsv(til, "02_TIDE_TIL/TIL_PERCENTAGE.tsv")
write_tsv(norm_tide, "02_TIDE_TIL/FIG5A_COMPARISON.tsv")
write_tsv(tcr, "03_TCR_BCR/TCR_BCR_MATCHED.tsv")
write_tsv(norm_d, "03_TCR_BCR/FIG5D_COMPARISON.tsv")
write_tsv(genomic, "04_GENOMIC_INSTABILITY/HRD_ANEUPLOIDY_MATCHED.tsv")
write_tsv(norm_e, "04_GENOMIC_INSTABILITY/FIG5E_COMPARISON.tsv")
write_tsv(timer_long, "05_TIMER/TIMER_MATCHED.tsv")
write_tsv(norm_f, "05_TIMER/FIG5F_COMPARISON.tsv")
write_tsv(mcp_long, "06_MCPCOUNTER/MCPCOUNTER_MATCHED.tsv")
write_tsv(norm_g, "06_MCPCOUNTER/FIG5G_COMPARISON.tsv")

cat("D1 integration complete\n")
cat("Risk roster:", nrow(risk), "patients; High", sum(risk$risk_group=="High risk"), "; Low", sum(risk$risk_group=="Low risk"), "\n")
cat("Unified patient-metric rows:", nrow(all_long), "; comparison rows:", nrow(all_stats), "\n")
print(availability)
writeLines(capture.output(sessionInfo()), file.path(out_code, "sessionInfo.txt"), useBytes=TRUE)
