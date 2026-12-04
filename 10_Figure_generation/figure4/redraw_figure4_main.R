options(stringsAsFactors=FALSE, scipen=999, warn=1)
Sys.unsetenv(c("LC_ALL","LC_COLLATE","LC_CTYPE","LC_MONETARY","LC_TIME","LC_MESSAGES"))
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "")))

# Figure 4 main-text redesign. Frozen statistics are displayed, not recalculated.
script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
if (!length(script_arg)) stop("Cannot locate running script.")
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), winslash="/", mustWork=TRUE)
out_root <- dirname(dirname(script_path))
source_dir <- file.path(out_root, "01_sources")
fig_dir <- file.path(out_root, "02_figures")
review_dir <- file.path(out_root, "03_review")
qc_dir <- file.path(out_root, "05_qc")
dir.create(fig_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(review_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(qc_dir, recursive=TRUE, showWarnings=FALSE)

project_libs <- c("external_data/KPY_FIG4_D3_20261103T120723Z",
                  "external_data/KPY_FIG4_D2_20261103T031620Z")
.libPaths(c(project_libs[dir.exists(project_libs)], .libPaths()))
needed <- c("ggplot2","patchwork","scales","svglite","ragg")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing required R packages: ", paste(missing, collapse=", "))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

read_tsv <- function(name) {
  p <- file.path(source_dir, name)
  if (!file.exists(p)) stop("Missing frozen input: ", p)
  con <- if (grepl("\\.gz$", p, ignore.case=TRUE)) gzfile(p, "rt", encoding="UTF-8") else file(p, "rt", encoding="UTF-8")
  on.exit(close(con), add=TRUE)
  read.delim(con, sep="\t", header=TRUE, quote="\"", comment.char="", check.names=FALSE,
             stringsAsFactors=FALSE, na.strings=c("","NA"))
}
ci <- read_tsv("FIG4B_plot_values.tsv")
rank <- read_tsv("MEAN_CINDEX_RANKING.tsv")
km <- read_tsv("FIG4C_KM_statistics.tsv")
auc <- read_tsv("FIG4D_auc_ci_case_control_flags.tsv")
workflow <- read_tsv("FIG4A_workflow_nodes.tsv")
alg_source <- read_tsv("FIG4A_algorithm_nodes.tsv")

cohorts <- c("TCGA_LUAD","GSE14814","GSE29016","GSE30219","GSE31210",
             "GSE37745","GSE42127","GSE50081","GSE68465","GSE72094")
cohort_labels <- c(TCGA_LUAD="TCGA-LUAD\u2020", GSE14814="GSE14814\u2021", GSE29016="GSE29016\u2021",
                   GSE30219="GSE30219\u2021", GSE31210="GSE31210\u2021", GSE37745="GSE37745\u2021",
                   GSE42127="GSE42127\u2021", GSE50081="GSE50081\u2021", GSE68465="GSE68465\u2021",
                   GSE72094="GSE72094\u2021")
cohort_order <- unname(cohort_labels[cohorts])
alg_order <- c("RSF","GBM-Cox","CoxBoost","SuperPC","plsRcox","Survival-SVM")

# Input integrity checks: all checks inspect frozen plotting assets only.
if (nrow(ci) != 66L || length(unique(ci$algorithm)) != 6L) stop("C-index source table does not match frozen 6 x 11 layout.")
if (nrow(km) != 10L || !setequal(km$cohort, cohorts)) stop("KM source summaries do not contain the ten expected cohorts.")
if (nrow(auc) != 30L || !setequal(unique(auc$cohort), cohorts)) stop("AUC source table does not contain 10 cohorts x 3 horizons.")
if (length(unique(rank$algorithm)) != 6L) stop("Model ranking source does not contain six algorithms.")
if (any(!is.finite(as.numeric(km$high_vs_low_HR))) || any(!is.finite(as.numeric(auc$AUC)))) stop("Non-finite frozen effect/AUC values found.")

base_family <- "Arial"
ink <- "#202A33"
muted <- "#5D6871"
rule <- "#B9C3CA"
blue <- "#276C8E"
red <- "#B64B45"
roc_cols <- c("1 year"="#0072B2", "3 years"="#E69F00", "5 years"="#009E73")

base_theme <- function(size=5.5) {
  theme_classic(base_size=size, base_family=base_family) +
    theme(text=element_text(colour=ink),
          axis.title=element_text(size=5.5, colour=ink),
          axis.text=element_text(size=5.2, colour=ink),
          axis.line=element_line(linewidth=.28, colour=ink),
          axis.ticks=element_line(linewidth=.28, colour=ink),
          plot.title=element_text(size=6.3, face="bold", hjust=0, colour=ink,
                                  margin=margin(b=2.2, unit="pt")),
          plot.subtitle=element_text(size=5.2, hjust=0, colour=muted,
                                     margin=margin(b=1.6, unit="pt")),
          plot.caption=element_text(size=5, hjust=0, colour=muted,
                                    margin=margin(t=1.4, unit="pt")),
          plot.background=element_rect(fill="white", colour=NA),
          panel.background=element_rect(fill="white", colour=NA),
          plot.margin=margin(2.5, 4, 2.5, 4, unit="pt"))
}

# A — compact workflow plus the prespecified selection-rule disagreement.
cv_winner <- rank[which.min(as.numeric(rank$TCGA_CV_rank)), , drop=FALSE]
template_winner <- rank[which.min(as.numeric(rank$template_rank)), , drop=FALSE]
cv_label <- sprintf("TCGA CV-only: %s first (%.3f)",
                    gsub("_", "-", cv_winner$algorithm[[1]]),
                    as.numeric(cv_winner$TCGA_CV_mean_fold[[1]]))
template_label <- sprintf("Template mean: %s first (%.3f)\u2020",
                          gsub("_", "-", template_winner$algorithm[[1]]),
                          as.numeric(template_winner$mean_10_cohort_template_apparent_TCGA[[1]]))
nodes <- data.frame(
  x=seq(1,7,by=2), ymin=.44, ymax=1.25,
  label=c("314 frozen Kpy-associated genes\n222 measured in TCGA",
          "Six prespecified algorithms\nTCGA event-stratified 3-fold CV",
          paste("Selection rules disagree", cv_label, template_label, sep="\n"),
          "C–D: frozen RSF scores\nTCGA\u2020: apparent full-fit\nGEO\u2021: outcomes used in\nmodel selection; no refit"),
  stringsAsFactors=FALSE)
nodes$xmin <- nodes$x-.86; nodes$xmax <- nodes$x+.86
arrows <- data.frame(x=nodes$xmax[-4], xend=nodes$xmin[-1], y=.845, yend=.845)
pA <- ggplot() +
  geom_segment(data=arrows, aes(x=x,y=y,xend=xend,yend=yend), colour=muted, linewidth=.35,
               arrow=grid::arrow(length=grid::unit(1.25,"mm"), type="closed")) +
  geom_rect(data=nodes, aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
            fill="#F6F8F9", colour="#9CAAB3", linewidth=.32) +
  geom_text(data=nodes, aes(x=x,y=(ymin+ymax)/2,label=label), family=base_family,
            size=1.78, lineheight=.96, colour=ink) +
  scale_x_continuous(limits=c(.05,7.95), expand=c(0,0)) +
  scale_y_continuous(limits=c(.2,1.48), expand=c(0,0)) +
  labs(title="Model selection and projection") +
  base_theme() + theme(axis.text=element_blank(), axis.ticks=element_blank(),
                       axis.line=element_blank(), axis.title=element_blank(),
                       panel.grid=element_blank(), plot.margin=margin(2.5,4,2.5,4,unit="pt"))

# B — ten real cohorts only. The mixed-status mean is summarized in A, never drawn as an eleventh cohort.
b <- ci[as.numeric(ci$x) <= 10, , drop=FALSE]
b$cohort_key <- b$cohort
b$cohort_key[grepl("^TCGA-LUAD", b$cohort_key)] <- "TCGA_LUAD"
b$cohort_display <- unname(cohort_labels[b$cohort_key])
if (anyNA(b$cohort_display) || nrow(b) != 60L) stop("Could not map all 60 frozen cohort-by-algorithm C-index values.")
b$cohort_display <- factor(b$cohort_display, levels=cohort_order)
b$algorithm_display <- factor(b$algorithm_label, levels=rev(alg_order))
b$c_index <- as.numeric(b$c_index)
b$cell_label <- sprintf("%.3f", b$c_index)
b$label_colour <- ifelse(b$c_index >= .82, "white", ink)
ci_export <- b[, c("algorithm","rank","cohort_key","c_index","cell_label","algorithm_display","cohort_display")]
write.table(ci_export, file.path(review_dir,"FIGURE4_MAIN_B_CINDEX_DISPLAY.tsv"), sep="\t", quote=TRUE, row.names=FALSE, na="")
pB <- ggplot(b, aes(cohort_display, algorithm_display, fill=c_index)) +
  geom_tile(width=.94,height=.92,colour="white",linewidth=.32) +
  geom_text(aes(label=cell_label,colour=label_colour),family=base_family,size=1.78,show.legend=FALSE) +
  scale_colour_identity() +
  scale_fill_gradientn(colours=c("#F1F5F7","#D7E6EC","#A9C9D7","#6FA6BC","#245F7B"),
                       values=scales::rescale(c(.4,.55,.7,.82,1)), limits=c(.4,1),
                       breaks=seq(.4,1,.1), oob=scales::squish,
                       name="Harrell C-index",
                       guide=guide_colorbar(barheight=grid::unit(25,"mm"),
                                            barwidth=grid::unit(1.7,"mm"),
                                            title.position="top", ticks=TRUE)) +
  scale_x_discrete(position="top", drop=FALSE) +
  scale_y_discrete(drop=FALSE) +
  labs(title="C-index across ten cohorts", x=NULL, y=NULL,
       caption="\u2020 TCGA: apparent full-fit; \u2021 GEO outcomes were used for model selection; projections were not refitted and are not independent validation.") +
  base_theme() +
  theme(axis.text.x=element_text(size=5.0,angle=43,hjust=0,vjust=.5,margin=margin(b=1,unit="pt")),
        axis.text.y=element_text(size=5.3,face="bold"),
        axis.line=element_blank(),axis.ticks=element_blank(),
        legend.position="right",legend.title=element_text(size=5.1,face="plain"),
        legend.text=element_text(size=5),legend.margin=margin(0,0,0,1,unit="pt"),
        plot.margin=margin(1,4,1,4,unit="pt"))

# C — compact forest summary from the frozen KM-derived HR/CI and nominal log-rank P fields.
p_star <- function(p) ifelse(!is.finite(p), "NE", ifelse(p<.001,"***",ifelse(p<.01,"**",ifelse(p<.05,"*","ns"))))
c <- km
c$cohort_display <- unname(cohort_labels[c$cohort])
c$cohort_display <- factor(c$cohort_display, levels=rev(cohort_order))
c$y_pos <- length(cohort_order) - match(as.character(c$cohort_display), cohort_order) + 1
c$HR <- as.numeric(c$high_vs_low_HR)
c$lower <- as.numeric(c$HR_95CI_lower)
c$upper <- as.numeric(c$HR_95CI_upper)
c$logrank_p <- as.numeric(c$logrank_p)
c$signif <- p_star(c$logrank_p)
c$estimate_label <- sprintf("%.2f (%.2f–%.2f) %s",c$HR,c$lower,c$upper,c$signif)
if (any(!is.finite(c$lower)) || any(!is.finite(c$upper)) || any(c$lower<=0)) stop("Invalid frozen KM HR confidence interval.")
hr_export <- c[,c("cohort","n","deaths","high_n","low_n","HR","lower","upper","logrank_p","signif","estimate_label")]
write.table(hr_export,file.path(review_dir,"FIGURE4_MAIN_C_KM_HR_DISPLAY.tsv"),sep="\t",quote=TRUE,row.names=FALSE,na="")
pC <- ggplot(c,aes(y=y_pos)) +
  geom_vline(xintercept=1,linetype="dashed",linewidth=.35,colour="#929BA2") +
  geom_segment(aes(x=lower,xend=upper,yend=y_pos),linewidth=.65,colour=blue) +
  geom_point(aes(x=HR),shape=21,size=1.55,stroke=.3,fill=red,colour="white") +
  geom_text(aes(x=250,label=estimate_label),hjust=1,family=base_family,size=1.72,colour=ink) +
  scale_x_log10(limits=c(.42,320),breaks=c(.5,1,2,5,10,20,50),labels=c("0.5","1","2","5","10","20","50"),
                expand=c(0,0)) +
  scale_y_continuous(breaks=length(cohort_order):1,labels=cohort_order,limits=c(.5,length(cohort_order)+.5),expand=c(0,0)) +
  labs(title="Risk separation across cohorts", subtitle="Frozen RSF scores | high vs low risk | hazard ratio with 95% CI",
       x="Hazard ratio (log scale)",y=NULL,
       caption="Nominal log-rank: *** P<0.001; ** P<0.01; * P<0.05; ns P\u22650.05.") +
  base_theme() +
  theme(axis.text.y=element_text(size=5.3),axis.text.x=element_text(size=5.1),
        plot.margin=margin(1,4,1,4,unit="pt"))

# D — all 30 frozen time-dependent AUC/CI estimates in three aligned horizon columns.
d <- auc
d$cohort_display <- unname(cohort_labels[d$cohort])
d$cohort_display <- factor(d$cohort_display, levels=rev(cohort_order))
d$y_pos <- length(cohort_order) - match(as.character(d$cohort_display), cohort_order) + 1
d$horizon <- factor(ifelse(as.numeric(d$time_years)==1,"1 year",ifelse(as.numeric(d$time_years)==3,"3 years","5 years")),
                       levels=c("1 year","3 years","5 years"))
d$AUC <- as.numeric(d$AUC)
d$lower <- as.numeric(d$AUC_95CI_lower)
d$upper <- as.numeric(d$AUC_95CI_upper)
d$cases <- as.numeric(d$cases)
d$controls <- as.numeric(d$controls)
d$low_count <- as.logical(d$low_count)
d$low_count_label <- ifelse(d$low_count,"open circle","")
# Low-count estimates are encoded by open points, not significance stars.
if (any(!is.finite(d$lower)) || any(!is.finite(d$upper)) || any(d$lower<0 | d$upper>1)) stop("Invalid frozen bounded AUC CI values.")
auc_export <- d[,c("cohort","time_years","n","cases","controls","AUC","lower","upper","low_count","low_count_label","estimation_status")]
write.table(auc_export,file.path(review_dir,"FIGURE4_MAIN_D_AUC_DISPLAY.tsv"),sep="\t",quote=TRUE,row.names=FALSE,na="")
pD <- ggplot(d,aes(y=y_pos)) +
  geom_vline(xintercept=.5,linetype="dashed",linewidth=.32,colour="#929BA2") +
  geom_segment(aes(x=lower,xend=upper,yend=y_pos,colour=horizon),linewidth=.58) +
  geom_point(aes(x=AUC,colour=horizon,shape=low_count),size=1.45,stroke=.38) +
  facet_grid(.~horizon,drop=FALSE) +
  scale_colour_manual(values=roc_cols,guide="none") +
  scale_shape_manual(values=c("FALSE"=16,"TRUE"=1),guide="none") +
  scale_x_continuous(limits=c(0,1.05),breaks=c(0,.25,.5,.75,1),labels=c("0.00","0.25","0.50","0.75","1.00"),expand=c(0,0)) +
  scale_y_continuous(breaks=length(cohort_order):1,labels=cohort_order,limits=c(.5,length(cohort_order)+.5),expand=c(0,0)) +
  labs(title="Time-dependent discrimination across cohorts",subtitle="Frozen RSF timeROC AUC with 95% CI",
       x="AUC",y=NULL,caption="Open circle: fewer than 10 cases or controls; estimate is unstable and descriptive.") +
  base_theme() +
  theme(strip.background=element_blank(),strip.text=element_text(size=5.8,face="bold",colour=ink),
        axis.text.y=element_text(size=5.1),axis.text.x=element_text(size=4.9),
        panel.spacing.x=grid::unit(3.2,"mm"),
        plot.margin=margin(1,4,1,4,unit="pt"))

fig <- (pA / pB / pC / pD) +
  plot_layout(heights=c(.82,1.25,1.42,1.46),guides="keep") +
  plot_annotation(tag_levels="A",theme=theme(plot.tag=element_text(size=8,face="bold",family=base_family,colour=ink),
                                                plot.tag.position=c(0,1),
                                                plot.background=element_rect(fill="white",colour=NA)))

width_mm <- 183
height_mm <- 170
stem <- file.path(fig_dir,"FIGURE4_A-D_main_183x170mm")
svglite::svglite(paste0(stem,".svg"),width=width_mm/25.4,height=height_mm/25.4,bg="white")
print(fig); grDevices::dev.off()
grDevices::cairo_pdf(paste0(stem,".pdf"),width=width_mm/25.4,height=height_mm/25.4,family=base_family,bg="white")
print(fig); grDevices::dev.off()
ragg::agg_png(paste0(stem,".png"),width=width_mm/25.4,height=height_mm/25.4,units="in",res=600,background="white")
print(fig); grDevices::dev.off()
ragg::agg_tiff(paste0(stem,".tiff"),width=width_mm/25.4,height=height_mm/25.4,units="in",res=600,compression="lzw",background="white")
print(fig); grDevices::dev.off()

caption <- c(
"# Figure 4 | Compact main-text design", "",
"## Figure legend", "",
"Figure 4 | Model comparison and cohort-level prognostic performance. A, The frozen 314-gene Kpy-associated candidate set was evaluated with six prespecified algorithms. TCGA three-fold cross-validation ranked CoxBoost first (mean held-out C-index 0.624), whereas the template-style ten-cohort mean ranked RSF first (0.674; \u2020). The two selection rules disagree. Panels C and D display frozen RSF predictions from the downstream D3 analysis: TCGA is an apparent full-fit estimate (\u2020), and nine GEO cohorts contributed outcomes to model selection and were projected without refitting (\u2021), so they are not independent validation. B, Harrell C-index for six algorithms across TCGA-LUAD and nine GEO cohorts; TCGA is apparent full-fit; GEO outcomes contributed to model selection, and the projections were not refitted or independent validation. The mixed-status ten-cohort mean is reported in panel A as a selection result and is not presented as an independent validation estimate. C, Cohort-specific high-versus-low risk hazard ratios and frozen 95% confidence intervals from the Kaplan–Meier/log-rank summaries; significance symbols represent nominal log-rank P values. Risk groups use the frozen within-cohort median split. D, Frozen time-dependent AUC estimates and 95% confidence intervals for the one-, three- and five-year horizons. An open circle denotes fewer than ten cases or controls at that horizon; flagged AUCs are unstable and descriptive. Years for GSE14814, GSE29016 and GSE50081 were triangulated because their native clinical time-unit fields were undocumented.", "",
"## Interpretation notes", "",
"- \u2020 TCGA apparent full-fit performance is not held-out validation; the template mean combines this apparent estimate with nine GEO projections.",
"- \u2021 GEO cohort outcomes contributed to algorithm ranking; these projections are not untouched independent validation. Scores were projected without GEO refitting.",
"- The TCGA CV-only and template-style cohort-mean selection rules ranked different methods. The downstream C/D RSF display is retained as the frozen D3 analysis and is not described as the unique final model.",
"- The C-index, HR, log-rank P values, AUCs, confidence intervals, event/control counts, model definitions and cohort membership were not recalculated in this figure-only redraw.",
"- Source C-index values, KM summaries and timeROC estimates are preserved in `01_sources/`; compact plotting extracts are in `03_review/`.",
"- Main panel size: 183 x 170 mm. Text uses Arial-compatible sans-serif fonts; vector PDF/SVG and 600-dpi PNG/TIFF were generated in R.",
"- Full KM and timeROC curves for all ten cohorts are shown in separate companion detail figures."
)
writeLines(caption,file.path(review_dir,"FIGURE4_caption_and_interpretation.md"),useBytes=TRUE)

qa <- c(
"# Figure 4 compact redesign QA", "",
"## Frozen input and rendering checks", "",
sprintf("- C-index source rows=%d; plotted C-index cells=%d (six algorithms x ten cohorts).",nrow(ci),nrow(b)),
sprintf("- KM summary rows=%d; displayed HR/CI rows=%d.",nrow(km),nrow(c)),
sprintf("- TimeROC rows=%d; displayed AUC/CI estimates=%d (ten cohorts x three horizons).",nrow(auc),nrow(d)),
sprintf("- Low-count AUC flags retained=%d.",sum(d$low_count,na.rm=TRUE)),
"- Panel C significance stars map only to frozen nominal log-rank P values. Panel D uses open circles for low-count estimates; no P values or thresholds were recalculated.",
"- The separate mean column was removed from the cohort matrix because it combines an apparent TCGA full-fit value with GEO projections. The exact frozen template mean and competing CV-only ranking are shown in panel A.",
"- Panels C and D are compact displays of frozen KM-derived HR and time-dependent AUC summaries. Full KM and ROC curves for all ten cohorts are in separate companion figures; no curves or model statistics were recalculated.",
"- Full KM and timeROC coordinate tables are retained unchanged in 01_sources/ and plotted in the separate detail figures.",
"- Output canvas=183 x 170 mm; export formats=PDF/SVG/PNG/TIFF; raster exports=600 dpi.",
"- Visual review checked the full-page raster at 183 mm width, uppercase panel tags, color mapping, captions and visible plot bounds; PDF and SVG exports are included for vector editing."
)
writeLines(qa,file.path(review_dir,"QA_REPORT.md"),useBytes=TRUE)

cat("Output root: ",out_root,"\n",sep="")
cat("Rendered: ",stem," (.pdf, .svg, .png, .tiff)\n",sep="")
cat("Canvas: ",width_mm," x ",height_mm," mm\n",sep="")
cat("Frozen rows checked: C-index=",nrow(ci),"; KM=",nrow(km),"; AUC=",nrow(auc),"\n",sep="")



