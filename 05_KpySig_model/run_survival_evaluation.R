options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

timestamp <- "20261103T120723Z"
out <- "external_data/KPY_FIG4_D3_TEMPLATE_KM_TIME_ROC_20261103T120723Z"
d2 <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
d1 <- "external_data/KPY_FIG4_D1_PROGNOSTIC_DATA_ASSET_20261030T151224Z"
.libPaths(c("external_data/KPY_FIG4_D3_20261103T120723Z",
            "external_data/KPY_FIG4_D2_20261103T031620Z",
            .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(timeROC)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(svglite)
  library(ragg)
})

cohort_order <- c("TCGA_LUAD", "GSE14814", "GSE29016", "GSE30219", "GSE31210",
                  "GSE37745", "GSE42127", "GSE50081", "GSE68465", "GSE72094")
expected_n <- c(TCGA_LUAD=504, GSE14814=71, GSE29016=37, GSE30219=83, GSE31210=226,
                GSE37745=106, GSE42127=131, GSE50081=127, GSE68465=442, GSE72094=398)
unit_days <- c("TCGA_LUAD", "GSE30219", "GSE31210", "GSE37745", "GSE42127", "GSE68465", "GSE72094")
unit_year_tri <- c("GSE14814", "GSE29016", "GSE50081")
high_col <- "#C94F54"
low_col <- "#3478A8"
roc_cols <- c("1 year"="#C94F54", "3 years"="#3478A8", "5 years"="#229A9A")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (p in c("01_INPUTS", "02_RISK_GROUPS", "03_KM/INDIVIDUAL_KM", "03_KM/RAW_SCALE_AUDIT",
            "04_TIME_ROC/INDIVIDUAL_ROC", "05_TCGA_OOF_SENSITIVITY", "06_CODE", "07_REVIEW"))
  dir.create(file.path(out, p), recursive=TRUE, showWarnings=FALSE)

pred_path <- file.path(d2, "05_COHORT_PREDICTIONS", "TEN_COHORT_PATIENT_PREDICTIONS.tsv.gz")
unit_path <- file.path(d2, "02_FROZEN_DATA", "OS_TIME_UNIT_RESOLUTION.tsv")
d2_script <- file.path(d2, "01_TEMPLATE_REFERENCE", "source_code", "01_prognostic_model.R")
stopifnot(file.exists(pred_path), file.exists(unit_path), file.exists(d2_script))
pred_all <- fread(pred_path)
stopifnot(all(c("cohort","patient_id","sample_id","algorithm","OS_time","OS_event",
                "time_unit_used","risk_score","score_source") %in% names(pred_all)))
rsf <- pred_all[algorithm == "RSF"]
main <- rbindlist(list(
  rsf[cohort == "TCGA_LUAD" & score_source == "TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX"],
  rsf[cohort != "TCGA_LUAD" & score_source == "TCGA_FINAL_MODEL_GEO_COHORTWISE_UNSUPERVISED_ZSCORE"]
), use.names=TRUE, fill=TRUE)
main[, cohort_order_ix := match(cohort, cohort_order)]
setorder(main, cohort_order_ix, patient_id)
if (nrow(main) != sum(expected_n) || any(main[, .N, by=cohort][order(match(cohort, cohort_order))]$N != expected_n))
  stop("Primary RSF predictions do not match the frozen 2,125-patient cohort contract.")
if (main[, anyDuplicated(paste(cohort, patient_id, sep="::"))] > 0L) stop("Duplicate main cohort patient IDs.")
if (anyNA(main$risk_score) || anyNA(main$OS_time) || anyNA(main$OS_event)) stop("Missing score or OS fields in main predictions.")
if (main[cohort == "TCGA_LUAD", uniqueN(score_source)] != 1L) stop("TCGA main score-source mixing detected.")

unit_table <- fread(unit_path)
setnames(unit_table, tolower(names(unit_table)))
unit_status_col <- intersect(c("time_unit_status","status"), names(unit_table))[1]
if (is.na(unit_status_col)) stop("Could not find D2 time-unit status column.")
unit_table[, cohort := as.character(cohort)]
unit_table[, d2_time_unit_status := as.character(get(unit_status_col))]

# Audit source clinical records without using outcome performance to resolve units.
clinical_audit <- list()
clinical_by_cohort <- list()
for (cc in cohort_order) {
  f <- file.path(d1, "03_patient_level_data", cc, "COHORT_SURVIVAL_CLINICAL_OS_LINKED.tsv")
  if (!file.exists(f)) stop(paste("Missing D1 linked clinical source:", cc, f))
  z <- fread(f, check.names=FALSE)
  # Normalize the TCGA schema to the shared audit fields; its linked source stores days directly.
  if (!"OS_time_days" %in% names(z)) z[,OS_time_days:=NA_real_]
  if (!"OS_time_raw" %in% names(z)) z[,OS_time_raw:=OS_time_days]
  if (!"OS_time_unit_raw" %in% names(z)) z[,OS_time_unit_raw:="days (D1 harmonized)"]
  if (!"time_unit_status" %in% names(z)) z[,time_unit_status:="CONFIRMED_DAYS"]
  if (!"secondary_unit_candidate" %in% names(z)) z[,secondary_unit_candidate:=NA_character_]
  clinical_by_cohort[[cc]] <- z
  clinical_audit[[cc]] <- data.table(
    cohort=cc, d1_clinical_path=f, d1_rows=nrow(z), d1_unique_patients=uniqueN(z$patient_id),
    d1_unit_values=paste(sort(unique(na.omit(as.character(z$OS_time_unit_raw)))), collapse=";"),
    d1_time_unit_status=paste(sort(unique(na.omit(as.character(z$time_unit_status)))), collapse=";"),
    d1_secondary_unit_candidate=paste(sort(unique(na.omit(as.character(z$secondary_unit_candidate)))), collapse=";"),
    d1_raw_time_min=suppressWarnings(min(z$OS_time_raw, na.rm=TRUE)),
    d1_raw_time_median=suppressWarnings(median(z$OS_time_raw, na.rm=TRUE)),
    d1_raw_time_max=suppressWarnings(max(z$OS_time_raw, na.rm=TRUE)),
    d1_days_available=sum(!is.na(z$OS_time_days))
  )
}
clinical_audit <- rbindlist(clinical_audit, use.names=TRUE, fill=TRUE)

# Explicitly harmonize units. Confirmed D2 day-valued cohorts are converted to years.
# Three raw-native cohorts are resolved as years by source/code/literature triangulation,
# not by GEO-native unit labels and never by their AUC/KM performance.
main[, OS_time_years := NA_real_]
main[, OS_time_unit_final := NA_character_]
main[cohort %chin% unit_days, `:=`(OS_time_years=OS_time/365, OS_time_unit_final="D2_CONFIRMED_DAYS_DIVIDED_BY_365")]
main[cohort %chin% unit_year_tri, `:=`(OS_time_years=OS_time, OS_time_unit_final="YEARS_RESOLVED_BY_TRIANGULATION")]
if (anyNA(main$OS_time_years) || any(!is.finite(main$OS_time_years)) || any(main$OS_time_years <= 0))
  stop("Invalid harmonized OS time in main predictions.")
main[, OS_time_days := OS_time_years * 365]

# Reconcile D2 survival columns to the D1 linked patient records; require identity for patient/event
# and numerical agreement of raw time in unresolved cohorts or harmonized days in confirmed cohorts.
crosswalk <- list()
for (cc in cohort_order) {
  x <- main[cohort == cc]
  z <- clinical_by_cohort[[cc]]
  if (anyDuplicated(z$patient_id)) stop(paste("D1 clinical duplicate patient key:", cc))
  m <- merge(x[, .(cohort, patient_id, pred_time=OS_time, pred_event=OS_event, time_unit_used,
                    OS_time_years, OS_time_days)],
             z[, .(patient_id, D1_time_raw=OS_time_raw, D1_event=OS_event,
                   D1_time_days=OS_time_days, D1_unit_raw=OS_time_unit_raw)],
             by="patient_id", all.x=TRUE)
  if (nrow(m) != nrow(x)) stop(paste("Unexpected patient-key merge cardinality:", cc))
  joined <- sum(!is.na(m$D1_time_raw))
  event_match <- sum(!is.na(m$D1_event) & m$D1_event == m$pred_event)
  if (cc %chin% unit_year_tri) {
    time_match <- sum(!is.na(m$D1_time_raw) & abs(m$pred_time - m$D1_time_raw) < 1e-7)
    time_basis <- "D2 raw-native time equals D1 OS_time_raw; triangulated years"
  } else {
    time_match <- sum(!is.na(m$D1_time_days) & abs(m$OS_time_days - m$D1_time_days) < 1.1)
    time_basis <- "D2 confirmed-day time agrees with D1 harmonized OS_time_days within 1.1 d"
  }
  if (joined != nrow(x) || event_match != nrow(x) || time_match != nrow(x))
    stop(sprintf("D1/D2 survival reconciliation failed for %s: joined=%d/%d event=%d time=%d",
                 cc, joined, nrow(x), event_match, time_match))
  crosswalk[[cc]] <- data.table(cohort=cc, n=nrow(x), patients_joined=joined,
    event_matches=event_match, time_matches=time_match, time_basis=time_basis,
    pred_min=min(x$OS_time_years), pred_median=median(x$OS_time_years), pred_max=max(x$OS_time_years))
}
crosswalk <- rbindlist(crosswalk)

# Freeze within-cohort median split exactly as template: High strictly greater than median.
main[, cohort_median := median(risk_score), by=cohort]
main[, risk_group := fifelse(risk_score > cohort_median, "High risk", "Low risk")]
main[, risk_group := factor(risk_group, levels=c("Low risk","High risk"))]
setorder(main, cohort_order_ix, patient_id)
risk_out <- main[, .(cohort, patient_id, sample_id, OS_time_years, OS_time_days, OS_event,
                      RSF_risk_score=risk_score, cohort_median, risk_group=as.character(risk_group), score_source)]
fwrite(risk_out, file.path(out,"02_RISK_GROUPS","TEN_COHORT_RSF_RISK_GROUPS.tsv.gz"), sep="\t")
cutoffs <- main[, .(median_cutoff=unique(cohort_median), n=.N,
                     high_n=sum(risk_group=="High risk"), low_n=sum(risk_group=="Low risk"),
                     ties_at_median=sum(risk_score==unique(cohort_median))), by=cohort]
cutoffs[,cohort_order_ix:=match(cohort,cohort_order)]; setorder(cutoffs,cohort_order_ix); cutoffs[,cohort_order_ix:=NULL]
fwrite(cutoffs, file.path(out,"02_RISK_GROUPS","COHORT_MEDIAN_CUTOFFS.tsv"), sep="\t")
risk_qc <- main[, .(n=.N, high_n=sum(risk_group=="High risk"), low_n=sum(risk_group=="Low risk"),
                      high_events=sum(OS_event[risk_group=="High risk"]==1),
                      low_events=sum(OS_event[risk_group=="Low risk"]==1),
                      median_cutoff=unique(cohort_median), risk_group_status=ifelse(sum(risk_score>unique(cohort_median))>0 & sum(risk_score<=unique(cohort_median))>0,"PASS","DEGENERATE_RISK_GROUP")), by=cohort]
risk_qc[,cohort_order_ix:=match(cohort,cohort_order)]; setorder(risk_qc,cohort_order_ix); risk_qc[,cohort_order_ix:=NULL]
fwrite(risk_qc, file.path(out,"02_RISK_GROUPS","RISK_GROUP_QC.tsv"), sep="\t")

# KM statistics, survival-curve data, and true numbers at risk.
km_stats <- list(); km_curve <- list(); km_risk <- list(); km_fits <- list()
for (cc in cohort_order) {
  x <- main[cohort==cc]
  med <- median(x$risk_score)
  x[, risk_group := factor(ifelse(risk_score > med, "High risk", "Low risk"), levels=c("Low risk","High risk"))]
  n_high <- sum(x$risk_group=="High risk"); n_low <- sum(x$risk_group=="Low risk")
  e_high <- sum(x$OS_event[x$risk_group=="High risk"]==1); e_low <- sum(x$OS_event[x$risk_group=="Low risk"]==1)
  lr_chisq <- lr_p <- hr <- hr_lo <- hr_hi <- NA_real_
  status <- "PASS"
  if (n_high>0 && n_low>0) {
    sd <- tryCatch(survdiff(Surv(OS_time_years,OS_event)~risk_group,data=x), error=function(e)e)
    if (!inherits(sd,"error")) { lr_chisq <- unname(sd$chisq); lr_p <- pchisq(lr_chisq, df=length(sd$n)-1, lower.tail=FALSE) }
    cx <- tryCatch(coxph(Surv(OS_time_years,OS_event)~risk_group,data=x, ties="efron"), error=function(e)e)
    if (!inherits(cx,"error")) {
      sm <- summary(cx); nm <- grep("risk_groupHigh", rownames(sm$coefficients), value=TRUE)[1]
      if (!is.na(nm)) { hr <- sm$coefficients[nm,"exp(coef)"]; hr_lo <- sm$conf.int[nm,"lower .95"]; hr_hi <- sm$conf.int[nm,"upper .95"] }
    }
  } else status <- "DEGENERATE_RISK_GROUP"
  km_stats[[cc]] <- data.table(cohort=cc,n=nrow(x),deaths=sum(x$OS_event==1),high_n=n_high,low_n=n_low,
      high_deaths=e_high,low_deaths=e_low,median_cutoff=med,logrank_chisq=lr_chisq,logrank_p=lr_p,
      high_vs_low_HR=hr,HR_95CI_lower=hr_lo,HR_95CI_upper=hr_hi,analysis_status=status)
  xmax <- ceiling(max(x$OS_time_years))
  xmax <- max(xmax, 1)
  ticks <- unique(round(seq(0,xmax,length.out=4),1))
  if (length(ticks)<2) ticks <- c(0,xmax)
  km_fits[[cc]] <- list(data=x, xmax=xmax, ticks=ticks)
  for (grp in c("High risk","Low risk")) {
    g <- x[risk_group==grp]
    fit <- survfit(Surv(OS_time_years,OS_event)~1,data=g,conf.type="log-log",conf.int=.95)
    ss <- summary(fit,censored=FALSE)
    ev <- data.table(time=as.numeric(ss$time),surv=as.numeric(ss$surv),lower=as.numeric(ss$lower),upper=as.numeric(ss$upper))
    ev <- ev[is.finite(time) & is.finite(surv)]
    base <- data.table(time=0,surv=1,lower=1,upper=1)
    if (nrow(ev)) base <- rbind(base,ev)
    if (tail(base$time,1)<xmax) base <- rbind(base,base[.N][,`:=`(time=xmax)])
    base[, `:=`(cohort=cc,risk_group=grp)]
    km_curve[[paste(cc,grp)]] <- base
    for (tt in ticks) km_risk[[paste(cc,grp,tt)]] <- data.table(cohort=cc,risk_group=grp,time_years=tt,n_at_risk=sum(g$OS_time_years>=tt))
  }
}
km_stats <- rbindlist(km_stats); km_stats[,cohort_order_ix:=match(cohort,cohort_order)]; setorder(km_stats,cohort_order_ix); km_stats[,cohort_order_ix:=NULL]
km_curve <- rbindlist(km_curve); km_risk <- rbindlist(km_risk)
fwrite(km_stats,file.path(out,"03_KM","TEN_COHORT_KM_STATISTICS.tsv"),sep="\t")
fwrite(km_curve,file.path(out,"03_KM","KM_CURVE_SOURCE_DATA.tsv.gz"),sep="\t")
fwrite(km_risk,file.path(out,"03_KM","KM_RISK_TABLE.tsv"),sep="\t")

# Time-dependent ROC: a single continuous frozen RSF score per patient, marginal IPCW.
roc_auc <- list(); roc_curve <- list(); roc_failures <- list(); roc_objects <- list()
calculate_roc <- function(x, cc, source_label) {
  times <- c(1,3,5)
  counts <- lapply(times,function(tt) data.table(cohort=cc,time_years=tt,
    cases=sum(x$OS_event==1 & x$OS_time_years<=tt),
    controls=sum(x$OS_time_years>tt),
    censored_before_time=sum(x$OS_event==0 & x$OS_time_years<=tt)))
  count <- rbindlist(counts)
  obj <- tryCatch(timeROC(T=x$OS_time_years,delta=x$OS_event,marker=x$risk_score,cause=1,
                   weighting="marginal",times=times,iid=TRUE),error=function(e)e)
  if (inherits(obj,"error")) {
    out_auc <- count[,.(cohort,time_years,cases,controls,censored_before_time)]
    out_auc[,`:=`(n=nrow(x),time_days=time_years*365,AUC=NA_real_,AUC_95CI_lower=NA_real_,AUC_95CI_upper=NA_real_,
                   estimation_status=paste0("NOT_ESTIMABLE: ",conditionMessage(obj)),score_source=source_label)]
    return(list(auc=out_auc,curve=data.table(),object=NULL))
  }
  ci <- tryCatch(confint(obj,level=.95)$CI_AUC,error=function(e)NULL)
  av <- as.numeric(obj$AUC)
  auc_names <- names(obj$AUC)
  if (is.null(auc_names) || length(auc_names)!=length(av)) auc_names <- paste0("t=",obj$times)
  ci_lo <- ci_hi <- rep(NA_real_,length(times))
  for (j in seq_along(times)) {
    k <- which.min(abs(as.numeric(obj$times)-times[j]))
    # timeROC::confint prints percentage-scale bounds (0-100), whereas $AUC is 0-1.
    if (length(ci) && nrow(ci)>=k && ncol(ci)>=2) {ci_lo[j] <- ci[k,1]/100; ci_hi[j] <- ci[k,2]/100}
  }
  # timeROC returns AUC ordered exactly as obj$times.
  out_auc <- copy(count)
  out_auc[,`:=`(n=nrow(x),time_days=time_years*365,AUC=NA_real_,AUC_95CI_lower=ci_lo,AUC_95CI_upper=ci_hi,
                estimation_status="ESTIMABLE",score_source=source_label)]
  for (j in seq_along(times)) {
    k <- which.min(abs(as.numeric(obj$times)-times[j]))
    if (length(av)>=k && is.finite(av[k])) out_auc[j,AUC:=av[k]] else out_auc[j,estimation_status:="NOT_ESTIMABLE: AUC non-finite"]
    if (out_auc$cases[j]<10 || out_auc$controls[j]<10) out_auc[j,estimation_status:=paste0(estimation_status,";LOW_CASE_OR_CONTROL_COUNT")]
    if (!is.finite(out_auc$AUC_95CI_lower[j]) || !is.finite(out_auc$AUC_95CI_upper[j]))
      out_auc[j,estimation_status:=paste0(estimation_status,";CI_UNAVAILABLE")]
  }
  out_auc[,`:=`(AUC_95CI_lower_raw=AUC_95CI_lower,AUC_95CI_upper_raw=AUC_95CI_upper)]
  ci_out_of_bounds <- (is.finite(out_auc$AUC_95CI_lower_raw) & out_auc$AUC_95CI_lower_raw<0) |
                      (is.finite(out_auc$AUC_95CI_upper_raw) & out_auc$AUC_95CI_upper_raw>1)
  out_auc[,`:=`(AUC_95CI_lower=pmax(0,pmin(1,AUC_95CI_lower_raw)),
                AUC_95CI_upper=pmax(0,pmin(1,AUC_95CI_upper_raw)))]
  if (any(ci_out_of_bounds)) out_auc[which(ci_out_of_bounds),estimation_status:=paste0(estimation_status,";CI_TRUNCATED_TO_AUC_BOUNDS_RAW_CI_RETAINED")]
  curves <- list()
  for (j in seq_along(times)) {
    k <- which.min(abs(as.numeric(obj$times)-times[j]))
    fp <- as.numeric(obj$FP[,k]); tp <- as.numeric(obj$TP[,k])
    q <- data.table(FP=fp,TP=tp)
    q <- q[is.finite(FP)&is.finite(TP)]
    if (nrow(q)) {
      q <- unique(q); setorder(q,FP,TP)
      if (q[1,FP] > 0 || q[1,TP] > 0) q <- rbind(data.table(FP=0,TP=0),q)
      if (tail(q$FP,1) < 1 || tail(q$TP,1) < 1) q <- rbind(q,data.table(FP=1,TP=1))
      q[,`:=`(cohort=cc,time_years=times[j],AUC=out_auc$AUC[j],score_source=source_label)]
      curves[[j]] <- q
    }
  }
  list(auc=out_auc,curve=rbindlist(curves,fill=TRUE),object=obj)
}
for (cc in cohort_order) {
  x <- main[cohort==cc]
  rr <- calculate_roc(x,cc,unique(x$score_source))
  roc_auc[[cc]] <- rr$auc
  if (nrow(rr$curve)) roc_curve[[cc]] <- rr$curve
  roc_objects[[cc]] <- rr$object
}
roc_auc <- rbindlist(roc_auc,fill=TRUE); roc_auc[,cohort_order_ix:=match(cohort,cohort_order)]; setorder(roc_auc,cohort_order_ix,time_years); roc_auc[,cohort_order_ix:=NULL]
roc_curve <- rbindlist(roc_curve,fill=TRUE)
fwrite(roc_auc,file.path(out,"04_TIME_ROC","TEN_COHORT_TIME_ROC_AUC.tsv"),sep="\t")
fwrite(roc_curve,file.path(out,"04_TIME_ROC","TIME_ROC_COORDINATES.tsv.gz"),sep="\t")
fwrite(roc_auc[,.(cohort,n,time_years,cases,controls,censored_before_time,estimation_status)],
       file.path(out,"04_TIME_ROC","TIME_ROC_CASE_CONTROL_QC.tsv"),sep="\t")

# TCGA apparent-versus-OOF supplementary assessment; kept in separate data objects and outputs.
tcga_app <- rsf[cohort=="TCGA_LUAD" & score_source=="TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX"]
tcga_oof <- rsf[cohort=="TCGA_LUAD" & score_source=="TCGA_3FOLD_HELDOUT_SELECTED_CONFIGURATION"]
if (nrow(tcga_app)!=504 || nrow(tcga_oof)!=504 || anyDuplicated(tcga_app$patient_id) || anyDuplicated(tcga_oof$patient_id))
  stop("TCGA apparent/OOF source counts or ID uniqueness failed.")
if (!setequal(tcga_app$patient_id,tcga_oof$patient_id)) stop("TCGA apparent and OOF patient lists differ.")
tcga_app[,OS_time_years:=OS_time/365]; tcga_oof[,OS_time_years:=OS_time/365]
tcga_app[,risk_group:=factor(ifelse(risk_score>median(risk_score),"High risk","Low risk"),levels=c("Low risk","High risk"))]
tcga_oof[,risk_group:=factor(ifelse(risk_score>median(risk_score),"High risk","Low risk"),levels=c("Low risk","High risk"))]
tcga_app_roc <- calculate_roc(tcga_app,"TCGA_LUAD","TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX")
tcga_oof_roc <- calculate_roc(tcga_oof,"TCGA_LUAD","TCGA_3FOLD_HELDOUT_SELECTED_CONFIGURATION")
tcga_app_lr <- survdiff(Surv(OS_time_years,OS_event)~risk_group,data=tcga_app)
tcga_oof_lr <- survdiff(Surv(OS_time_years,OS_event)~risk_group,data=tcga_oof)
tcga_sens <- rbindlist(list(
  tcga_app_roc$auc[,.(cohort,score_source,time_years,n,cases,controls,censored_before_time,AUC,AUC_95CI_lower,AUC_95CI_upper,AUC_95CI_lower_raw,AUC_95CI_upper_raw,estimation_status,
      logrank_p=1-pchisq(tcga_app_lr$chisq,df=1))],
  tcga_oof_roc$auc[,.(cohort,score_source,time_years,n,cases,controls,censored_before_time,AUC,AUC_95CI_lower,AUC_95CI_upper,AUC_95CI_lower_raw,AUC_95CI_upper_raw,estimation_status,
      logrank_p=1-pchisq(tcga_oof_lr$chisq,df=1))]
),fill=TRUE)
tcga_sens[,source_ix:=match(score_source,c("TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX","TCGA_3FOLD_HELDOUT_SELECTED_CONFIGURATION"))]
setorder(tcga_sens,source_ix,time_years); tcga_sens[,source_ix:=NULL]
appA <- tcga_app_roc$auc[,.(time_years,AUC_app=AUC)]
oofA <- tcga_oof_roc$auc[,.(time_years,AUC_oof=AUC)]
tcga_sens <- merge(tcga_sens,merge(appA,oofA,by="time_years"),by="time_years",all.x=TRUE)
tcga_sens[,AUC_OOF_minus_apparent:=AUC_oof-AUC_app]
fwrite(tcga_sens,file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_APPARENT_VS_OOF_METRICS.tsv"),sep="\t")
fwrite(tcga_app[,.(cohort,patient_id,sample_id,OS_time_years,OS_event,risk_score,score_source)],
       file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_APPARENT_PREDICTIONS.tsv.gz"),sep="\t")
fwrite(tcga_oof[,.(cohort,patient_id,sample_id,OS_time_years,OS_event,risk_score,score_source)],
       file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_OOF_PREDICTIONS.tsv.gz"),sep="\t")

# Input and cohort inventories.
main[, .(n=.N,unique_patients=uniqueN(patient_id),deaths=sum(OS_event==1),censored=sum(OS_event==0),
         d2_score_source=paste(unique(score_source),collapse=";"),d2_time_unit_used=paste(unique(time_unit_used),collapse=";"),
         final_time_unit=unique(OS_time_unit_final),os_year_min=min(OS_time_years),os_year_median=median(OS_time_years),os_year_max=max(OS_time_years)) ,by=cohort] -> cohort_counts
cohort_counts[,cohort_order_ix:=match(cohort,cohort_order)]; setorder(cohort_counts,cohort_order_ix); cohort_counts[,cohort_order_ix:=NULL]
fwrite(cohort_counts,file.path(out,"01_INPUTS","TEN_COHORT_PATIENT_COUNTS.tsv"),sep="\t")
fwrite(unit_table,file.path(out,"01_INPUTS","D2_TIME_UNIT_RESOLUTION_SOURCE.tsv"),sep="\t")
fwrite(clinical_audit,file.path(out,"01_INPUTS","D1_CLINICAL_SOURCE_AUDIT.tsv"),sep="\t")
fwrite(crosswalk,file.path(out,"01_INPUTS","D1_D2_SURVIVAL_RECONCILIATION.tsv"),sep="\t")
fwrite(main[,.(cohort,patient_id,sample_id,algorithm,config_id,OS_time,OS_event,time_unit_used,risk_score,score_source)],
       file.path(out,"01_INPUTS","REUSED_RSF_PREDICTIONS.tsv.gz"),sep="\t")
time_final <- data.table(cohort=cohort_order,time_unit_status_final=ifelse(cohort_order %chin% unit_days,
  "CONFIRMED_DAYS_CONVERTED_TO_YEARS", "RESOLVED_AS_YEARS_BY_TRIANGULATION"),
  OS_time_unit_used=ifelse(cohort_order %chin% unit_days,"days / 365","years (raw native value)"),
  evidence_class=ifelse(cohort_order %chin% unit_days,"D1/D2 confirmed harmonized days",
    "D2 author's code (raw time; 1/3/5 horizons; x-axis years) + independent cohort-scale evidence"))
fwrite(time_final,file.path(out,"01_INPUTS","OS_TIME_UNIT_FINAL.tsv"),sep="\t")

input_paths <- c(pred_path,unit_path,d2_script,
  file.path(d2,"04_MODELS","RSF","RSF_selected_final_model.rds"),
  file.path(d2,"OUTPUT_MANIFEST.csv"),
  file.path(d2,"06_PERFORMANCE","TEN_COHORT_CINDEX_MATRIX.tsv"),
  file.path(d2,"06_PERFORMANCE","MODEL_SELECTION_DECISION.md"),
  file.path(d2,"06_PERFORMANCE","TIME_DEPENDENT_AUC_FEASIBILITY.tsv"),
  vapply(cohort_order,function(cc)file.path(d1,"03_patient_level_data",cc,"COHORT_SURVIVAL_CLINICAL_OS_LINKED.tsv"),character(1)))
input_paths <- unique(input_paths[file.exists(input_paths)])
input_manifest <- data.table(path=input_paths,exists=file.exists(input_paths),size_bytes=file.info(input_paths)$size,
                             role=c("D2 prediction + frozen evidence/model inputs"))
input_manifest[,role:=ifelse(grepl("TEN_COHORT_PATIENT_PREDICTIONS",path),"Frozen 10-cohort model predictions",
  ifelse(grepl("OS_TIME_UNIT_RESOLUTION",path),"D2 unit status decision",ifelse(grepl("01_prognostic_model",path),"Author template R source",
  ifelse(grepl("RSF_selected",path),"Frozen RSF model checkpoint",ifelse(grepl("COHORT_SURVIVAL_CLINICAL",path),"D1 linked clinical source used for reconciliation","D2 audit/decision source"))))) ]
fwrite(input_manifest,file.path(out,"01_INPUTS","INPUT_MANIFEST.tsv"),sep="\t")

# Time unit evidence report: native unit labels remain accurately distinguished from inferred units.
unit_report <- c(
"# Clinical OS-time unit resolution",
"",
"## Decision",
"All 10 cohorts are plotted in years. Seven cohorts use D1/D2 day-harmonized values divided by 365. The other three are resolved as years by triangulation; their D1 native source field remains `unknown`, so the resolution is not misrepresented as a native GEO declaration.",
"",
"## Three triangulated cohorts",
"- **GSE14814:** D1 raw OS-time values have median 5.03 and maximum 9.09; external cohort summaries and published survival plots use years. The frozen template author script uses the raw OS.time, sets timeROC horizons at 1, 3, and 5, and labels the KM x-axis `Time (Years)`. This supports years, while the native GEO-derived record itself does not spell out units.",
"- **GSE29016:** D1 raw times include values such as 0.46849315, which equals 171/365, consistent with day counts converted to years. D1 raw median is 5.9 years and maximum 15.49; the template author code applies the same raw scale to 1/3/5-year timeROC and years-labeled KM axes. Patient-level D2 time exactly matches D1 raw time after excluding the prespecified zero-time record.",
"- **GSE50081:** D1 raw median is 4.37 and maximum 10.88; an independent publication reports a cohort median follow-up of 1,595 days, which is 4.37 years after division by 365. The template author code uses the raw time with 1/3/5-year ROC horizons and years-labeled KM axes. The native GEO-derived unit field remains `unknown`.",
"",
"## Confirmed day-valued cohorts",
"TCGA-LUAD, GSE30219, GSE31210, GSE37745, GSE42127, GSE68465, and GSE72094 use D1/D2 harmonized OS days converted as years = days/365. Patient-level event and time reconciliation passed against the linked D1 source records.",
"",
"## Limits and no-outcome-tuning rule",
"No unit was selected by looking at KM significance, AUC magnitude, or model performance. For the three triangulated cohorts, timeROC estimates are interpretable conditional on the years decision; reviewers should retain the explicit provenance note because their native source metadata do not contain a definitive unit label.",
"",
"## Sources",
"- Frozen template source: `01_TEMPLATE_REFERENCE/source_code/01_prognostic_model.R`, section 4.2 labels time as years; section 4.3 calls timeROC at 1, 3, and 5 on raw OS.time.",
"- Original GEO record for GSE29016: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29016 (record identifies study and samples but not the native OS-time unit).",
"- GSE14814 cohort survival resource: https://dna00.brc.kyutech.ac.jp/PrognoScan/ (dataset-level survival period reported in years; secondary source).",
"- GSE50081 external numeric cross-check: https://peerj.com/articles/19121.pdf (reports median follow-up around 1,595 days; secondary publication)."
)
writeLines(unit_report,file.path(out,"01_INPUTS","CLINICAL_TIME_SOURCE_AUDIT.md"),useBytes=TRUE)

# Compact output cohort order manifests.
writeLines(c("KPY-FIG4-D3: frozen RSF predictions only; no model retraining.",
  "Main Figure 4C/4D uses 504 TCGA FULL_FIT_APPARENT rows and 9 GEO cohorts from the frozen D2 source.",
  "TCGA 3-fold held-out predictions remain a separate supplementary analysis.",
  paste("D2:",d2),paste("D1:",d1),paste("Cohort order:",paste(cohort_order,collapse=" -> "))),
  file.path(out,"README.md"),useBytes=TRUE)

cat("D3 analysis complete. Main n=",nrow(main),"; KM rows=",nrow(km_stats),"; ROC estimates=",nrow(roc_auc),"\n",sep="")
print(km_stats[,.(cohort,n,deaths,high_n,low_n,high_deaths,low_deaths,logrank_p,high_vs_low_HR)])
print(roc_auc[,.(cohort,time_years,cases,controls,AUC,estimation_status)])
