options(stringsAsFactors = FALSE, scipen = 99)
OUT <- "external_data/KPY_FIG1E_OUT_20261022T082756Z"
FIG1C <- "external_data/KPY_FIG1C_OUTPUT_20261022T010045Z"
.libPaths(c("external_data/KPY_FIG1C_20261022T010045Z",
            "external_data/KPY_FIG1A_20261021T114059Z", .libPaths()))
sink(file.path(OUT, "06_logs/03_fig1e_patient_analysis_attempt03.log"), split = TRUE)
cat("FIG1E PATIENT-LEVEL ANALYSIS\nUTC_START=", format(Sys.time(), tz="UTC", usetz=TRUE), "\n", sep="")
required <- c("Matrix", "png", "ggplot2", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required packages unavailable: ", paste(missing, collapse = ", "))
write_tsv <- function(x, path) utils::write.table(x, path, sep="\t", quote=FALSE,
  row.names=FALSE, col.names=TRUE, na="NA", fileEncoding="UTF-8")
write_tsv_gz <- function(x, path) {
  con <- gzfile(path, "wt", compression=6)
  utils::write.table(x, con, sep="\t", quote=FALSE, row.names=FALSE, col.names=TRUE, na="NA")
  close(con)
}
save_png_cairo <- function(path, plot, width, height, dpi=300) {
  if (!isTRUE(capabilities("cairo"))) stop("Cairo PNG device unavailable; refusing to claim PNG output.")
  grDevices::png(filename=path, width=width, height=height, units="in", res=dpi, type="cairo", bg="white")
  device_id <- grDevices::dev.cur()
  tryCatch(print(plot), finally={if (grDevices::dev.cur() == device_id) grDevices::dev.off()})
  fi <- file.info(path)
  if (!file.exists(path) || is.na(fi$size) || fi$size < 1000) stop("PNG file failed write validation: ", path)
  invisible(fi$size)
}
safe_median <- function(x) if (length(x) && any(is.finite(x))) stats::median(x[is.finite(x)]) else NA_real_
safe_quantile <- function(x, p) if (length(x) && any(is.finite(x)))
  unname(stats::quantile(x[is.finite(x)], probs=p, names=FALSE, type=7)) else NA_real_
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L) return(NA_real_)
  suppressWarnings(stats::cor(x[ok], y[ok], method="spearman"))
}
geo <- read.delim(file.path(OUT, "01_inventory/FIG1E_GEO_OFFICIAL_METADATA.tsv"),
                  check.names=FALSE, stringsAsFactors=FALSE, fileEncoding="UTF-8")
decision_path <- file.path(OUT, "04_spatial_qc/FIG1E_VISUAL_REVIEW_DECISIONS.tsv")
if (!file.exists(decision_path)) stop("Manual visual review decision file missing; do not infer visual pass from automated checks.")
visual <- read.delim(decision_path, check.names=FALSE, stringsAsFactors=FALSE, fileEncoding="UTF-8")
if (!all(c("gsm", "visual_review_status", "visual_review_note") %in% names(visual)) ||
    nrow(visual) != 16L || anyDuplicated(visual$gsm) || !setequal(visual$gsm, geo$gsm) ||
    any(!visual$visual_review_status %in% c("PASS", "FAIL"))) {
  stop("Visual review decisions must cover all 16 official samples with PASS/FAIL and notes.")
}
frozen_roster <- read.delim(gzfile(file.path("external_data/KPY_FIG1A_OUT_20261021T114059Z",
  "02_results/tables/FIG1A_SPOT_REGION_ROSTER.tsv.gz")), check.names=FALSE, stringsAsFactors=FALSE)
frozen_scores <- as.matrix(readRDS(file.path(FIG1C, "04_objects/SCMETABOLISM_KEGG_SCORE_MATRIX.rds")))
targets <- c("Pyruvate metabolism", "Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)")
gsm_order <- as.character(geo$gsm)
combined_paths <- file.path(OUT, "08_checkpoints", paste0(gsm_order, "_combined.rds"))
if (!all(file.exists(combined_paths))) stop("Not all 16 combined sample checkpoints exist.")
dec_idx <- match(gsm_order, visual$gsm)
combined <- lapply(combined_paths, readRDS); names(combined) <- gsm_order
sample_qc <- read.delim(file.path(OUT, "02_tables/FIG1E_REGION_QC_SUMMARY.tsv"),
                        check.names=FALSE, stringsAsFactors=FALSE)
if (nrow(sample_qc) != 16L || !setequal(sample_qc$gsm, gsm_order)) stop("Spatial region QC table is incomplete.")
sample_qc <- sample_qc[match(gsm_order, sample_qc$gsm), , drop=FALSE]
sample_qc$visual_review_status <- visual$visual_review_status[dec_idx]
sample_qc$visual_review_note <- visual$visual_review_note[dec_idx]
sample_qc$region_QC_flag <- ifelse(sample_qc$region_QC_auto_pass & sample_qc$visual_review_status == "PASS",
                                   "PASS", "REGION_QC_FAIL")
write_tsv(sample_qc, file.path(OUT, "02_tables/FIG1E_REGION_QC_SUMMARY.tsv"))

region_rows <- list(); depth_rows <- list(); n_region_rows <- 0L
for (gsm in gsm_order) {
  x <- combined[[gsm]]; reg <- x$region$roster; mat <- x$score$scores
  if (is.null(reg) || is.null(mat) || !identical(as.character(reg$spacet_spot_id), as.character(colnames(mat))))
    stop("Region/score checkpoint mismatch for ", gsm)
  if (!all(targets %in% rownames(mat))) stop("Target pathway absent for ", gsm)
  qrow <- sample_qc[match(gsm, sample_qc$gsm), , drop=FALSE]
  for (pw in targets) {
    sc <- as.numeric(mat[pw, reg$spacet_spot_id])
    umi <- as.numeric(reg$raw_umi)
    for (r in c("Tumor", "Interface", "Stroma")) {
      ii <- which(reg$SpaCET_region == r & is.finite(sc))
      n <- length(ii); vals <- sc[ii]
      n_region_rows <- n_region_rows + 1L
      region_rows[[n_region_rows]] <- data.frame(
        patient_id = as.character(x$meta$patient_id), sample_id = gsm, pathway = pw, region = r,
        n_spots = n, median_score = safe_median(vals), Q1 = safe_quantile(vals, 0.25), Q3 = safe_quantile(vals, 0.75),
        median_UMI = safe_median(umi[ii]), median_nFeature = safe_median(as.numeric(reg$nFeature[ii])),
        official_passed_qc = as.character(x$meta$passed_qc), region_QC_flag = qrow$region_QC_flag,
        quality_flag = if (qrow$region_QC_flag != "PASS") "REGION_QC_FAIL" else if (n < 30L) "LOW_N_REGION" else "PASS",
        stringsAsFactors=FALSE)
    }
    ok <- is.finite(sc) & is.finite(umi)
    rho <- safe_cor(sc[ok], log1p(umi[ok]))
    depth_rows[[length(depth_rows)+1L]] <- data.frame(
      record_type="WITHIN_SECTION_SCORE_VS_LOG_UMI_SPEARMAN", sample_id=gsm,
      patient_id=as.character(x$meta$patient_id), pathway=pw, n=sum(ok), estimate=rho,
      detail="Descriptive spot-level rho only; no spot-level inferential P value",
      stringsAsFactors=FALSE)
  }
}
section <- do.call(rbind, region_rows)
write_tsv(section, file.path(OUT, "02_tables/FIG1E_SECTION_REGION_SUMMARY.tsv"))
section$official_passed_qc <- as.character(section$official_passed_qc)
usable <- section[section$official_passed_qc == "TRUE" & section$region_QC_flag == "PASS" &
                  section$quality_flag == "PASS", , drop=FALSE]

patient_region_rows <- list(); k <- 0L
for (pid in unique(usable$patient_id)) for (pw in targets) for (r in c("Tumor", "Interface", "Stroma")) {
  z <- usable[usable$patient_id == pid & usable$pathway == pw & usable$region == r, , drop=FALSE]
  if (!nrow(z)) next
  k <- k + 1L
  patient_region_rows[[k]] <- data.frame(patient_id=pid, pathway=pw, region=r,
    n_sections=nrow(z), section_ids=paste(z$sample_id, collapse=";"),
    patient_region_median=stats::median(z$median_score),
    median_section_UMI=stats::median(z$median_UMI), median_section_nFeature=stats::median(z$median_nFeature),
    stringsAsFactors=FALSE)
}
patient_region <- if (length(patient_region_rows)) do.call(rbind, patient_region_rows) else data.frame()
write_tsv(patient_region, file.path(OUT, "02_tables/FIG1E_PATIENT_REGION_SUMMARY.tsv"))

comparison_specs <- data.frame(
  comparison=c("Pyruvate_Tumor_vs_Stroma", "Pyruvate_Tumor_vs_Interface", "Pyruvate_Interface_vs_Stroma",
               "Glycolysis_Tumor_vs_Stroma", "TCA_Tumor_vs_Stroma"),
  pathway=c(targets[1], targets[1], targets[1], targets[2], targets[3]),
  region_a=c("Tumor", "Tumor", "Interface", "Tumor", "Tumor"),
  region_b=c("Stroma", "Interface", "Stroma", "Stroma", "Stroma"),
  stringsAsFactors=FALSE)
contrast_rows <- list(); ci <- 0L
for (s in seq_len(nrow(comparison_specs))) {
  spec <- comparison_specs[s, ]
  sec <- usable[usable$pathway == spec$pathway & usable$region %in% c(spec$region_a, spec$region_b), , drop=FALSE]
  for (pid in unique(geo$patient_id)) {
    ss <- unique(sec$sample_id[sec$patient_id == pid])
    deltas <- numeric(); used_samples <- character()
    for (gsm in ss) {
      a <- sec[sec$patient_id == pid & sec$sample_id == gsm & sec$region == spec$region_a, , drop=FALSE]
      b <- sec[sec$patient_id == pid & sec$sample_id == gsm & sec$region == spec$region_b, , drop=FALSE]
      if (nrow(a) == 1L && nrow(b) == 1L && a$n_spots >= 30L && b$n_spots >= 30L &&
          is.finite(a$median_score) && is.finite(b$median_score)) {
        deltas <- c(deltas, a$median_score - b$median_score); used_samples <- c(used_samples, gsm)
      }
    }
    if (!length(deltas)) next
    ci <- ci + 1L
    contrast_rows[[ci]] <- data.frame(
      patient_id=as.character(pid), pathway=spec$pathway, comparison=spec$comparison,
      region_a=spec$region_a, region_b=spec$region_b, n_eligible_sections=length(deltas),
      section_ids=paste(used_samples, collapse=";"), patient_delta=stats::median(deltas),
      min_section_delta=min(deltas), max_section_delta=max(deltas),
      direction=ifelse(stats::median(deltas)>0,"positive",ifelse(stats::median(deltas)<0,"negative","zero")),
      stringsAsFactors=FALSE)
  }
}
contrasts <- if (length(contrast_rows)) do.call(rbind, contrast_rows) else data.frame()
write_tsv(contrasts, file.path(OUT, "02_tables/FIG1E_PATIENT_PAIRED_CONTRASTS.tsv"))

test_contrast <- function(comp, pathway, primary=FALSE) {
  z <- contrasts[contrasts$comparison == comp, , drop=FALSE]
  d <- z$patient_delta[is.finite(z$patient_delta)]; n <- length(d)
  p <- if (n >= 2L && any(d != 0)) tryCatch(stats::wilcox.test(d, mu=0, alternative="two.sided",
             exact=FALSE, correct=FALSE)$p.value, error=function(e) NA_real_) else NA_real_
  ci_low <- ci_high <- NA_real_
  if (primary && n >= 2L) {
    set.seed(20261022)
    b <- replicate(10000L, stats::median(sample(d, size=n, replace=TRUE)))
    ci_low <- unname(stats::quantile(b, 0.025, names=FALSE, type=7))
    ci_high <- unname(stats::quantile(b, 0.975, names=FALSE, type=7))
  }
  data.frame(comparison=comp, pathway=pathway, n_patients=n,
    positive_n=sum(d>0), negative_n=sum(d<0), zero_n=sum(d==0),
    positive_fraction=if(n) sum(d>0)/n else NA_real_, median_patient_delta=safe_median(d),
    bootstrap_95ci_lower=ci_low, bootstrap_95ci_upper=ci_high,
    wilcoxon_signed_rank_p=p, p_adjusted_holm=NA_real_,
    interpretation_note=if(n<6L) "Fewer than 6 patients: effect and directions emphasized; P is not interpreted substantively" else "Patient-level paired inference; each patient contributes one median contrast",
    stringsAsFactors=FALSE)
}
primary <- test_contrast("Pyruvate_Tumor_vs_Stroma", targets[1], primary=TRUE)
write_tsv(primary, file.path(OUT, "02_tables/FIG1E_PYRUVATE_PRIMARY_ANALYSIS.tsv"))
secondary_names <- comparison_specs$comparison[-1]
secondary <- do.call(rbind, lapply(seq_along(secondary_names), function(i) {
  spec <- comparison_specs[match(secondary_names[i], comparison_specs$comparison), ]
  test_contrast(spec$comparison, spec$pathway, primary=FALSE)
}))
secondary$p_adjusted_holm <- stats::p.adjust(secondary$wilcoxon_signed_rank_p, method="holm")
write_tsv(secondary, file.path(OUT, "02_tables/FIG1E_SECONDARY_COMPARISONS.tsv"))

# Three-region display is limited to patients with at least one same section containing all regions at n>=30.
tri_rows <- list(); ti <- 0L
for (gsm in gsm_order) for (pw in targets) {
  z <- usable[usable$sample_id == gsm & usable$pathway == pw & usable$region %in% c("Tumor","Interface","Stroma"), , drop=FALSE]
  if (!all(c("Tumor","Interface","Stroma") %in% z$region)) next
  if (any(z$n_spots[z$region %in% c("Tumor","Interface","Stroma")] < 30L)) next
  for (r in c("Tumor","Interface","Stroma")) {
    row <- z[z$region == r, , drop=FALSE]
    if (nrow(row) != 1L) next
    ti <- ti + 1L
    tri_rows[[ti]] <- data.frame(patient_id=row$patient_id, sample_id=gsm, pathway=pw,
      region=r, section_median=row$median_score, stringsAsFactors=FALSE)
  }
}
tri_sections <- if(length(tri_rows)) do.call(rbind,tri_rows) else data.frame()
tri_patient <- data.frame()
if(nrow(tri_sections)) {
  tri_patient <- do.call(rbind, lapply(split(tri_sections,
    interaction(tri_sections$patient_id, tri_sections$pathway, drop=TRUE)), function(z) {
      do.call(rbind, lapply(c("Tumor","Interface","Stroma"), function(r) {
        q <- z[z$region==r, , drop=FALSE]
        data.frame(patient_id=z$patient_id[1], pathway=z$pathway[1], region=r,
          n_qualifying_sections=length(unique(q$sample_id)), section_ids=paste(unique(q$sample_id),collapse=";"),
          patient_region_score=stats::median(q$section_median), stringsAsFactors=FALSE)
      }))
    }))
}
write_tsv(tri_patient, file.path(OUT, "02_tables/FIG1E_PATIENT_THREE_REGION_SUMMARY.tsv"))
ordering_rows <- list(); oi <- 0L
if(nrow(tri_patient)) for (key in unique(interaction(tri_patient$patient_id, tri_patient$pathway, drop=TRUE))) {
  z <- tri_patient[interaction(tri_patient$patient_id, tri_patient$pathway, drop=TRUE)==key, , drop=FALSE]
  if(nrow(z)!=3L || any(!is.finite(z$patient_region_score))) next
  ord <- z$region[order(z$patient_region_score, decreasing=TRUE)]
  oi <- oi+1L
  ordering_rows[[oi]] <- data.frame(patient_id=z$patient_id[1],pathway=z$pathway[1],
     ordering=paste(ord,collapse=" > "), n_qualifying_sections=max(z$n_qualifying_sections),stringsAsFactors=FALSE)
}
ordering <- if(length(ordering_rows)) do.call(rbind,ordering_rows) else data.frame()
write_tsv(ordering, file.path(OUT, "02_tables/FIG1E_PATIENT_REGION_ORDERING.tsv"))

# Technical-depth summaries use no spot-level P values.
depth <- do.call(rbind, depth_rows)
py_sec <- usable[usable$pathway==targets[1] & usable$region %in% c("Tumor","Stroma"),,drop=FALSE]
umi_delta <- list(); ui <- 0L
for(pid in unique(geo$patient_id)) {
  ss <- unique(py_sec$sample_id[py_sec$patient_id==pid]); ds <- numeric(); ids <- character()
  for(gsm in ss) {
    a <- py_sec[py_sec$patient_id==pid & py_sec$sample_id==gsm & py_sec$region=="Tumor",,drop=FALSE]
    b <- py_sec[py_sec$patient_id==pid & py_sec$sample_id==gsm & py_sec$region=="Stroma",,drop=FALSE]
    if(nrow(a)==1L && nrow(b)==1L) { ds<-c(ds,a$median_UMI-b$median_UMI); ids<-c(ids,gsm) }
  }
  if(length(ds)) { ui<-ui+1L; umi_delta[[ui]]<-data.frame(patient_id=as.character(pid),n_sections=length(ds),
    section_ids=paste(ids,collapse=";"),patient_delta_UMI=stats::median(ds),stringsAsFactors=FALSE) }
}
umi_patient <- if(length(umi_delta)) do.call(rbind,umi_delta) else data.frame()
primary_contrasts <- contrasts[contrasts$comparison=="Pyruvate_Tumor_vs_Stroma",,drop=FALSE]
if(nrow(umi_patient) && nrow(primary_contrasts)) {
  pair <- merge(primary_contrasts[,c("patient_id","patient_delta")],umi_patient[,c("patient_id","patient_delta_UMI")],by="patient_id")
  depth <- rbind(depth,data.frame(record_type="PATIENT_PYRUvate_DELTA_VS_TUMOR_STROMA_UMI_DELTA_SPEARMAN",
    sample_id=NA_character_,patient_id=NA_character_,pathway=targets[1],n=nrow(pair),
    estimate=safe_cor(pair$patient_delta,pair$patient_delta_UMI),
    detail="Descriptive patient-level association; no P value"))
}
coverage <- read.delim(file.path(OUT,"02_tables/FIG1E_PATHWAY_GENE_COVERAGE.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
if(nrow(primary_contrasts) && all(c("gsm","pathway","gene_coverage") %in% names(coverage))) {
  cov_patient_rows <- lapply(seq_len(nrow(primary_contrasts)), function(i) {
    z <- primary_contrasts[i, , drop=FALSE]
    ids <- strsplit(as.character(z$section_ids), ";", fixed=TRUE)[[1]]
    cc <- coverage[coverage$pathway==targets[1] & coverage$gsm %in% ids, , drop=FALSE]
    if (!nrow(cc)) return(NULL)
    data.frame(patient_id=z$patient_id,median_coverage=stats::median(cc$gene_coverage,na.rm=TRUE),
      stringsAsFactors=FALSE)
  })
  cov_patient <- do.call(rbind,Filter(Negate(is.null),cov_patient_rows))
  pair <- merge(primary_contrasts[,c("patient_id","patient_delta")],cov_patient,by="patient_id")
  depth <- rbind(depth,data.frame(record_type="PATIENT_PYRUvate_DELTA_VS_GENE_COVERAGE_SPEARMAN",
    sample_id=NA_character_,patient_id=NA_character_,pathway=targets[1],n=nrow(pair),
    estimate=safe_cor(pair$patient_delta,pair$median_coverage),detail="Descriptive patient-level association; no P value"))
}
if(nrow(primary_contrasts)) {
  d <- primary_contrasts$patient_delta; names(d) <- primary_contrasts$patient_id
  for(pid in names(d)) {
    rem <- d[names(d)!=pid]
    depth <- rbind(depth,data.frame(record_type="LEAVE_ONE_PATIENT_OUT_PRIMARY_MEDIAN_DELTA",
      sample_id=NA_character_,patient_id=pid,pathway=targets[1],n=length(rem),
      estimate=safe_median(rem),detail=paste0("remaining_positive=",sum(rem>0),"/",length(rem),
        "; omitted patient=",pid),stringsAsFactors=FALSE))
  }
}
if(nrow(umi_patient)) for(i in seq_len(nrow(umi_patient))) depth <- rbind(depth,
  data.frame(record_type="PATIENT_TUMOR_MINUS_STROMA_MEDIAN_UMI",sample_id=umi_patient$section_ids[i],
    patient_id=umi_patient$patient_id[i],pathway=targets[1],n=umi_patient$n_sections[i],
    estimate=umi_patient$patient_delta_UMI[i],detail="Median across within-section Tumor-Stroma UMI differences"))
write_tsv(depth, file.path(OUT,"02_tables/FIG1E_DEPTH_AND_SENSITIVITY.tsv"))
write_tsv(umi_patient, file.path(OUT,"02_tables/FIG1E_PATIENT_UMI_CONTRASTS.tsv"))

# Scientific figures; one marker/line per patient, not per spot.
if(nrow(tri_patient) && any(tri_patient$pathway==targets[1])) {
  plot_data <- tri_patient[tri_patient$pathway==targets[1],,drop=FALSE]
  plot_data$region <- factor(plot_data$region,levels=c("Stroma","Interface","Tumor"))
  n_tri <- length(unique(plot_data$patient_id))
  p1 <- ggplot2::ggplot(plot_data,ggplot2::aes(x=region,y=patient_region_score,group=patient_id,color=patient_id))+
    ggplot2::geom_line(linewidth=0.55,alpha=0.7)+ggplot2::geom_point(size=2.3)+
    ggplot2::scale_color_hue(name="Patient")+
    ggplot2::labs(title="Patient-level Pyruvate metabolism by SpaCET region",
      subtitle=paste0("N=",n_tri," patients; within-patient region medians. Absolute scores are not compared across patients."),
      x=NULL,y="Within-section median ssGSEA score")+
    ggplot2::theme_classic(base_size=11)+ggplot2::theme(legend.position="right",
      axis.text.x=ggplot2::element_text(size=10),plot.title=ggplot2::element_text(face="bold"))
  ggplot2::ggsave(file.path(OUT,"03_figures/Fig1E_Patient_Level_Pyruvate_Comparison.pdf"),p1,width=10.5,height=6.4,bg="white")
  save_png_cairo(file.path(OUT,"03_figures/Fig1E_Patient_Level_Pyruvate_Comparison.png"),p1,width=10.5,height=6.4,dpi=300)
} else {
  p1 <- ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,label="No patient has all three regions with >=30 spots")+
    ggplot2::theme_void()
  ggplot2::ggsave(file.path(OUT,"03_figures/Fig1E_Patient_Level_Pyruvate_Comparison.pdf"),p1,width=8,height=4,bg="white")
  save_png_cairo(file.path(OUT,"03_figures/Fig1E_Patient_Level_Pyruvate_Comparison.png"),p1,width=8,height=4,dpi=300)
}
plot2 <- contrasts[contrasts$comparison %in% c("Pyruvate_Tumor_vs_Stroma","Glycolysis_Tumor_vs_Stroma","TCA_Tumor_vs_Stroma"),,drop=FALSE]
if (nrow(plot2)) {
  plot2$pathway <- factor(plot2$pathway,levels=targets)
  plot2$patient_id <- factor(plot2$patient_id,levels=rev(unique(plot2$patient_id)))
  plot2$sign <- ifelse(plot2$patient_delta>0,"Tumor > Stroma",ifelse(plot2$patient_delta<0,"Tumor < Stroma","Equal"))
  p2 <- ggplot2::ggplot(plot2,ggplot2::aes(y=patient_id,x=patient_delta))+
    ggplot2::geom_vline(xintercept=0,linetype="dashed",color="grey45",linewidth=0.45)+
    ggplot2::geom_segment(ggplot2::aes(x=min_section_delta,xend=max_section_delta,yend=patient_id),
      color="grey65",linewidth=0.65,na.rm=TRUE)+
    ggplot2::geom_point(ggplot2::aes(color=sign),size=2.2,na.rm=TRUE)+
    ggplot2::scale_color_manual(values=c("Tumor > Stroma"="#B54A4A","Tumor < Stroma"="#3F7898","Equal"="#777777"),name="Direction")+
    ggplot2::facet_wrap(~pathway,scales="free_x",ncol=1)+
    ggplot2::labs(title="Patient-level Tumor-Stroma metabolic contrasts",
      subtitle="Each dot is one patient; line spans the patient's section-specific contrast range when multiple sections qualify.",
      x="Median Tumor minus median Stroma ssGSEA score",y="Patient")+
    ggplot2::theme_classic(base_size=10)+ggplot2::theme(plot.title=ggplot2::element_text(face="bold"),
      strip.background=ggplot2::element_rect(fill="grey95",color=NA),strip.text=ggplot2::element_text(face="bold"),
      legend.position="bottom",panel.spacing=grid::unit(0.8,"lines"))
} else {
  p2 <- ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,label="No eligible patient-level Tumor-Stroma contrasts")+
    ggplot2::theme_void()
}
ggplot2::ggsave(file.path(OUT,"03_figures/Fig1E_Patient_Contrast_Consistency.pdf"),p2,width=9.2,height=10.5,bg="white")
save_png_cairo(file.path(OUT,"03_figures/Fig1E_Patient_Contrast_Consistency.png"),p2,width=9.2,height=10.5,dpi=300)

# Update the all-spot region roster with the audited sample-level decision.
all_regions <- do.call(rbind,lapply(gsm_order,function(g) combined[[g]]$region$roster))
all_regions$region_QC_flag <- sample_qc$region_QC_flag[match(all_regions$sample_id,sample_qc$gsm)]
all_regions$visual_review_status <- sample_qc$visual_review_status[match(all_regions$sample_id,sample_qc$gsm)]
write_tsv_gz(all_regions,file.path(OUT,"02_tables/FIG1E_ALL_SPOT_REGIONS.tsv.gz"))

# Compact software and final decision records.
versions <- data.frame(package=c("R","SpaCET","Seurat","SeuratObject","sctransform","GSVA","GSEABase","Matrix","ggplot2"),
  version=c(as.character(getRversion()),vapply(c("SpaCET","Seurat","SeuratObject","sctransform","GSVA","GSEABase","Matrix","ggplot2"),
    function(p) as.character(utils::packageVersion(p)),character(1))),stringsAsFactors=FALSE)
write_tsv(versions,file.path(OUT,"01_inventory/FIG1E_SOFTWARE_VERSIONS.tsv"))
valid_primary <- contrasts[contrasts$comparison=="Pyruvate_Tumor_vs_Stroma",,drop=FALSE]
valid_primary_n <- nrow(valid_primary)
sample_region_pass_n <- sum(sample_qc$region_QC_flag=="PASS")
official_pass_samples <- sum(geo$passed_qc=="TRUE")
official_pass_patients <- length(unique(geo$patient_id[geo$passed_qc=="TRUE"]))
primary_region_pass_samples <- sum(sample_qc$region_QC_flag=="PASS" & sample_qc$official_passed_qc=="TRUE")
majority_region_gate <- primary_region_pass_samples > official_pass_samples/2
fig1e_ready <- majority_region_gate && valid_primary_n>=6L &&
  all(vapply(combined,function(x) isTRUE(x$score$score_qc$target_pathways_complete[[1]]),logical(1)))
decision <- data.frame(metric=c("official_samples","official_patients","official_qc_pass_samples",
  "official_qc_pass_patients","local_complete_samples","region_visual_qc_pass_samples",
  "region_visual_qc_pass_official_qc_samples","majority_region_coverage_gate_pass",
  "primary_tumor_stroma_patients","pyruvate_positive_patients","pyruvate_median_delta",
  "pyruvate_bootstrap_95ci_lower","pyruvate_bootstrap_95ci_upper","pyruvate_wilcoxon_p",
  "figure1e_acceptance","ready_for_figure1f"),value=c(16,14,official_pass_samples,official_pass_patients,
  nrow(sample_qc),sample_region_pass_n,primary_region_pass_samples,majority_region_gate,
  valid_primary_n,primary$positive_n,
  primary$median_patient_delta,primary$bootstrap_95ci_lower,primary$bootstrap_95ci_upper,
  primary$wilcoxon_signed_rank_p,ifelse(fig1e_ready,"PASS","LIMITED_OR_FAIL"),
  ifelse(fig1e_ready,"YES_WITH_REPORTED_LIMITATIONS","NO_OR_INSUFFICIENT_PATIENT_SUPPORT")),
  stringsAsFactors=FALSE)
write_tsv(decision,file.path(OUT,"02_tables/FIG1E_FINAL_DECISION.tsv"))

tri_order <- ordering[ordering$pathway==targets[1],,drop=FALSE]
order_summary <- if(nrow(tri_order)) paste(names(sort(table(tri_order$ordering),decreasing=TRUE)),
  as.integer(sort(table(tri_order$ordering),decreasing=TRUE)),sep=": ",collapse="; ") else "not evaluable"
fmt <- function(v,d=4) ifelse(is.finite(v),formatC(v,digits=d,format="f"),"NA")
primary_line <- if(valid_primary_n) paste0(primary$positive_n,"/",valid_primary_n," patients positive; median delta=",
  fmt(primary$median_patient_delta)," (bootstrap 95% CI ",fmt(primary$bootstrap_95ci_lower)," to ",
  fmt(primary$bootstrap_95ci_upper),"); signed-rank P=",fmt(primary$wilcoxon_signed_rank_p)) else "No eligible patient-level Tumor-Stroma contrast."
finding <- c(
  "# FIG1E scientific findings",
  "",
  paste0("- Official roster: 16 sections from 14 GEO patient IDs; local expression/spatial/image/annotation coverage: ",nrow(sample_qc),"/16."),
  paste0("- Official sample-level QC pass: ",official_pass_samples," sections across ",official_pass_patients," patients."),
  paste0("- SpaCET spatial-region visual-QC pass: ",sample_region_pass_n,"/16 sections. Region QC and official study QC are separate gates."),
  paste0("- Of ",official_pass_samples," official-QC-passing sections, ",primary_region_pass_samples," passed visual region QC; readiness requires a majority (>50%)."),
  paste0("- Primary Pyruvate Tumor-Stroma result: ",primary_line,"."),
  paste0("- Patients with a same-section, >=30-spot three-region comparison: ",
    if(nrow(tri_order)) length(unique(tri_order$patient_id)) else 0L,"; Pyruvate region order counts: ",order_summary,"."),
  paste0("- Secondary comparisons: see FIG1E_SECONDARY_COMPARISONS.tsv; four prespecified tests use Holm adjustment."),
  paste0("- Scoring-depth association and leave-one-patient-out results: see FIG1E_DEPTH_AND_SENSITIVITY.tsv; spot-level P values were not used."),
  "- These are within-section spatial transcriptomic pathway scores, not direct measurements of Kpy modification, pyruvate concentration, or metabolic flux.",
  paste0("- Figure 1E status: ",ifelse(fig1e_ready,"PASS with reported limitations","LIMITED/NOT READY"),
    "; Figure 1F readiness: ",ifelse(fig1e_ready,"YES, after review of this package","NO pending stronger patient-level support or QC"),".")
)
writeLines(enc2utf8(finding),file.path(OUT,"FIG1E_SCIENTIFIC_FINDINGS.md"),useBytes=TRUE)
methods <- c("# FIG1E methods and statistics","",
  "- Official GSE273378 sample/patient identities and sample-level QC were read from GEO metadata and checked against the frozen Figure 1A roster.",
  "- Each sample was processed independently. SpaCET 1.4.0 LUAD deconvolution was followed by SpaCET.identify.interface(MalignantCutoff=0.5); GSM8427440 region labels were reused from frozen Figure 1A.",
  "- For GSM8427440, all 84 pathway scores used the frozen Figure 1C matrix. The locally recomputed matrix was retained for concordance audit only.",
  "- Per-sample expression counts were transformed with the Figure 1C SCTransform/scMetabolism workflow and scored with the pinned KEGG gene sets using ssGSEA, imputation=FALSE, metabolism.type=KEGG. The pinned GMT has 85 terms, while the frozen Figure 1C matrix has 84; D-Arginine and D-ornithine metabolism is absent from the frozen matrix and was excluded to preserve the exact 84-pathway universe. Three pathways were prespecified for primary/secondary reporting; see FIG1E_PATHWAY_UNIVERSE_RECONCILIATION.tsv.",
  "- A region contributes to a section-level summary when it has at least 30 finite-scoring in-tissue spots. Region medians and quartiles are calculated within each section.",
  "- Section contrasts are calculated only when both regions occur on the same section and meet the 30-spot minimum. Multiple section contrasts are reduced to one patient-level median contrast.",
  "- Primary: Pyruvate metabolism Tumor minus Stroma, two-sided Wilcoxon signed-rank test on patient-level deltas and percentile bootstrap 95% CI (10,000 patient resamples; seed 20261022). If N<6, P is not interpreted substantively.",
  "- Secondary: Pyruvate Tumor-Interface, Pyruvate Interface-Stroma, Glycolysis/Gluconeogenesis Tumor-Stroma, and TCA Tumor-Stroma; two-sided patient-level signed-rank tests with Holm correction across four tests.",
  "- Technical sensitivity: within-section Spearman rho between pathway score and log(UMI+1) is descriptive only; no spot-level inferential P value. Patient-level UMI contrasts, patient-level coverage association, and fixed leave-one-patient-out primary medians are reported.",
  "- No tumor-only selection, cross-sample absolute-score ranking, spot-level patient inference, CNV rerun, scFEA, or Figure 1F analysis was performed.")
writeLines(enc2utf8(methods),file.path(OUT,"FIG1E_METHODS_AND_STATISTICS.md"),useBytes=TRUE)
qa <- c("# FIG1E QA report","",
  paste0("- Official metadata: ",nrow(geo)," sections, ",length(unique(geo$patient_id))," patients; ",official_pass_samples," official QC-passing sections / ",official_pass_patients," patients."),
  paste0("- Local assets verified: ",nrow(sample_qc),"/16 sections with matrix, coordinates, hires image and pathology annotation."),
  paste0("- Spatial segmentation visual pass: ",sample_region_pass_n,"/16. Failed/low-region-coverage samples remain inventoried and are flagged."),
  paste0("- Official-QC-passing sections with visual region pass: ",primary_region_pass_samples,"/",official_pass_samples,"; readiness gate is a majority."),
  paste0("- All-sample target score checkpoints complete: ",sum(vapply(combined,function(x) isTRUE(x$score$score_qc$target_pathways_complete[[1]]),logical(1))),"/16."),
  "- Region and score spot orders were verified exactly before summaries; frozen GSM8427440 Figure 1C scores were used for the analysis. The one pinned GMT term absent from the frozen 84-row matrix was excluded, not silently scored as a new pathway.",
  "- Main/secondary comparisons are within-section paired and patient-collapsed; no spot-level test was used.",
  paste0("- Primary patient N = ",valid_primary_n,"; actual positive direction count = ",primary$positive_n,"."),
  paste0("- Figure 1E acceptance gate = ",ifelse(fig1e_ready,"PASS","LIMITED_OR_FAIL"),"; see FIG1E_FINAL_DECISION.tsv."),
  "- Human visual review decisions and notes are stored in 04_spatial_qc/FIG1E_VISUAL_REVIEW_DECISIONS.tsv.")
writeLines(enc2utf8(qa),file.path(OUT,"FIG1E_QA_REPORT.md"),useBytes=TRUE)
readme <- c("# KPY-FIG1E multi-patient spatial metabolic region validation","",
  "This directory contains the full derived FIG1E analysis. Raw source matrices and full-resolution TIFFs were not copied.",
  "The original H: source data and frozen FIG1A/FIG1C inputs were read-only; GSM8427440 was scored from frozen Figure 1C values.",
  "Start with FIG1E_SCIENTIFIC_FINDINGS.md, FIG1E_QA_REPORT.md and chatgpt_audit_packet.md.",
  "All target comparisons use section-level medians and one median contrast per patient; region scores are not direct biochemical measurements.")
writeLines(enc2utf8(readme),file.path(OUT,"README.md"),useBytes=TRUE)
packet <- c("# FIG1E audit packet","",
  "Review the official 16-section/14-patient roster, visual decisions, per-section region coverage, patient paired contrasts, primary/secondary statistics, sensitivity table and both Figure 1E plots.",
  paste0("Primary Pyruvate Tumor-Stroma: ",primary_line,"."),
  paste0("Visual region pass: ",sample_region_pass_n,"/16; primary paired patient N=",valid_primary_n,"."),
  "Interpret scores as spatial transcriptional pathway activity only; they do not measure Kpy abundance, pyruvate concentration, or flux.",
  paste0("Decision: Figure 1E ",ifelse(fig1e_ready,"PASS","LIMITED/NOT READY"),"; Figure 1F ",ifelse(fig1e_ready,"may be considered after review","not yet supported by this gate"),"."))
writeLines(enc2utf8(packet),file.path(OUT,"chatgpt_audit_packet.md"),useBytes=TRUE)
cat("PATIENTS_PRIMARY=",valid_primary_n,"; PYRUVATE_POSITIVE=",primary$positive_n,
    "; REGION_VISUAL_PASS=",sample_region_pass_n,"\n",sep="")
cat("FIG1E_PATIENT_ANALYSIS_COMPLETE\nUTC_END=",format(Sys.time(),tz="UTC",usetz=TRUE),"\n",sep="")
sink()
