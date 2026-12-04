.libPaths(c("external_data/KPY_FIG4_D2_20261103T031620Z", .libPaths()))
suppressPackageStartupMessages(library(data.table))

root <- "external_data/KPY_FIG5_D2_IMMUNOTHERAPY_RESPONSE_COHORTS_20261104T034517Z"
proj_root <- file.path(root, "04_RSF_PROJECTION")
out_root <- file.path(root, "05_RESPONSE_ANALYSIS")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
read_tsv <- function(path) fread(path, sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = c("", "NA"))
write_tsv <- function(x, path) fwrite(x, path, sep = "\t", na = "", quote = FALSE)

dat <- read_tsv(file.path(proj_root, "PRJEB23709_RSF_PREDICTIONS.tsv.gz"))
dat <- dat[dat$sample_timing == "pre-treatment" & dat$prediction_status == "PROJECTED_FROZEN_RSF", , drop = FALSE]
if (nrow(dat) != 73L || anyDuplicated(dat$patient_id) || any(!dat$response_group %in% c("R", "NR")) || any(!is.finite(dat$RSF_risk_score))) {
  stop("PRJEB23709 response-analysis roster is not 73 unique labeled finite-score PRE patients")
}
dat$response_group <- factor(dat$response_group, levels = c("NR", "R"))

auc_delong <- function(score, response) {
  pos <- score[response == "NR"]
  neg <- score[response == "R"]
  if (length(pos) < 2L || length(neg) < 2L) return(c(auc = NA_real_, lower = NA_real_, upper = NA_real_, se = NA_real_))
  phi <- outer(pos, neg, function(a, b) ifelse(a > b, 1, ifelse(a == b, 0.5, 0)))
  v10 <- rowMeans(phi)
  v01 <- colMeans(phi)
  auc <- mean(phi)
  variance <- stats::var(v10) / length(pos) + stats::var(v01) / length(neg)
  se <- sqrt(max(variance, 0))
  c(auc = auc, lower = max(0, auc - qnorm(0.975) * se),
    upper = min(1, auc + qnorm(0.975) * se), se = se)
}

summarize_comparison <- function(d, label, treatment_label) {
  nr <- d$RSF_risk_score[d$response_group == "NR"]
  r <- d$RSF_risk_score[d$response_group == "R"]
  if (length(nr) < 2L || length(r) < 2L) {
    return(list(stats = NULL, auc = NULL, summary = NULL))
  }
  wt <- stats::wilcox.test(nr, r, alternative = "two.sided", exact = FALSE, correct = TRUE)
  ac <- auc_delong(d$RSF_risk_score, as.character(d$response_group))
  stats_row <- data.frame(
    cohort = "PRJEB23709", treatment_group = treatment_label,
    n_NR = length(nr), n_R = length(r),
    NR_median = median(nr), NR_Q1 = unname(quantile(nr, 0.25)), NR_Q3 = unname(quantile(nr, 0.75)),
    R_median = median(r), R_Q1 = unname(quantile(r, 0.25)), R_Q3 = unname(quantile(r, 0.75)),
    median_difference_NR_minus_R = median(nr) - median(r),
    wilcoxon_p = wt$p.value, wilcoxon_method = wt$method,
    n_patients = nrow(d), stringsAsFactors = FALSE
  )
  auc_row <- data.frame(
    cohort = "PRJEB23709", treatment_group = treatment_label, event_class = "NR",
    score_direction = "higher_score_predicts_NR", auc = unname(ac["auc"]),
    ci95_lower = unname(ac["lower"]), ci95_upper = unname(ac["upper"]),
    ci_method = "Nonparametric DeLong variance; normal 95% interval, clipped to [0,1]",
    n_NR = length(nr), n_R = length(r), stringsAsFactors = FALSE
  )
  group_summary <- data.frame(
    cohort = "PRJEB23709", treatment_group = treatment_label,
    response_group = c("NR", "R"), n = c(length(nr), length(r)),
    median = c(median(nr), median(r)), Q1 = c(unname(quantile(nr, 0.25)), unname(quantile(r, 0.25))),
    Q3 = c(unname(quantile(nr, 0.75)), unname(quantile(r, 0.75))),
    mean = c(mean(nr), mean(r)), sd = c(sd(nr), sd(r)), stringsAsFactors = FALSE
  )
  list(stats = stats_row, auc = auc_row, summary = group_summary)
}

main <- summarize_comparison(dat, "PRIMARY", "all pretreatment therapies combined")
if (is.null(main$stats)) stop("Primary PRJEB comparison could not be estimated")
stats_rows <- list(main$stats)
auc_rows <- list(main$auc)
summary_rows <- list(main$summary)
subgroup_rows <- list()
for (arm in unique(dat$treatment)) {
  d <- dat[dat$treatment == arm, , drop = FALSE]
  z <- summarize_comparison(d, "DESCRIPTIVE_SUBGROUP", arm)
  if (!is.null(z$stats)) {
    stats_rows[[length(stats_rows) + 1L]] <- z$stats
    auc_rows[[length(auc_rows) + 1L]] <- z$auc
    summary_rows[[length(summary_rows) + 1L]] <- z$summary
    subgroup_rows[[length(subgroup_rows) + 1L]] <- data.frame(
      treatment = arm, n_patients = nrow(d), n_R = sum(d$response_group == "R"),
      n_NR = sum(d$response_group == "NR"), median_difference_NR_minus_R = z$stats$median_difference_NR_minus_R,
      wilcoxon_p = z$stats$wilcoxon_p, auc_NR = z$auc$auc,
      auc_ci95_lower = z$auc$ci95_lower, auc_ci95_upper = z$auc$ci95_upper,
      interpretation = "descriptive treatment-arm subgroup; not an independent model validation",
      stringsAsFactors = FALSE
    )
  }
}
all_stats <- do.call(rbind, stats_rows)
all_auc <- do.call(rbind, auc_rows)
all_summary <- do.call(rbind, summary_rows)
subgroups <- if (length(subgroup_rows)) do.call(rbind, subgroup_rows) else data.frame()
write_tsv(all_stats, file.path(out_root, "NR_VS_R_STATISTICS.tsv"))
write_tsv(all_auc, file.path(out_root, "RESPONSE_AUC.tsv"))
write_tsv(all_summary, file.path(out_root, "SCORE_SUMMARY_BY_RESPONSE.tsv"))
write_tsv(subgroups, file.path(out_root, "TREATMENT_SUBGROUP_ANALYSIS.tsv"))
write_tsv(dat[order(dat$response_group, dat$sample_id), ], file.path(out_root, "FIGURE_SOURCE_DATA.tsv"))
write_tsv(data.frame(
  cohort = "PRJEB23709", n = nrow(dat), n_R = sum(dat$response_group == "R"),
  n_NR = sum(dat$response_group == "NR"), n_patients = length(unique(dat$patient_id)),
  n_finite_scores = sum(is.finite(dat$RSF_risk_score)), n_duplicate_patients = sum(duplicated(dat$patient_id)),
  score_min = min(dat$RSF_risk_score), score_max = max(dat$RSF_risk_score),
  score_median = median(dat$RSF_risk_score), score_IQR = IQR(dat$RSF_risk_score),
  higher_score_means = "higher model-predicted survival risk; AUC event defined as NR",
  stringsAsFactors = FALSE
), file.path(out_root, "RISK_SCORE_RESPONSE_QC.tsv"))

message(sprintf("PRJEB23709: n=73, NR=%d, R=%d; Wilcoxon P=%.6g; NR-oriented AUC=%.3f (95%% CI %.3f-%.3f)",
                main$stats$n_NR, main$stats$n_R, main$stats$wilcoxon_p,
                main$auc$auc, main$auc$ci95_lower, main$auc$ci95_upper))
