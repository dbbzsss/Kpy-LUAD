suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

root <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
edir <- file.path(root,"04_GENOMIC_INSTABILITY","FIG5E")
source_dir <- file.path(edir,"source_data")
readtab <- function(p) fread(p, na.strings=c("NA","NaN",""), showProgress=FALSE)
write_tab <- function(x,p) fwrite(x,p,sep="\t",na="NA",quote=FALSE)

risk <- readtab(file.path(root,"01_FROZEN_RISK","TCGA_RSF_RISK_504.tsv"))
stopifnot(nrow(risk)==504L, anyDuplicated(risk$patient_id)==0L,
          sum(risk$risk_group=="High risk")==252L,
          sum(risk$risk_group=="Low risk")==252L,
          all(abs(risk$risk_median_cutoff-48.6034842512761)<1e-10))

as_path <- file.path(source_dir,"ABSOLUTE_scores.tsv")
hrd_path <- file.path(source_dir,"TCGA.HRD_withSampleID.txt")
as_raw <- readtab(as_path)
if (!"AS" %in% names(as_raw)) stop("ABSOLUTE_scores.tsv lacks official AS field")
setnames(as_raw, names(as_raw)[1], "source_sample_id")
as_raw[, patient_id := substr(source_sample_id,1,12)]
as_raw[, sample_type := sub("^.*-([0-9]{2})$","\\1",source_sample_id)]
as_raw[, AS := as.numeric(AS)]
as01 <- as_raw[sample_type=="01" & is.finite(AS)]

hrd_raw <- readtab(hrd_path)
if (!all(c("sampleID","HRD") %in% names(hrd_raw))) stop("TCGA.HRD_withSampleID.txt lacks sampleID/HRD")
hrd_raw[, patient_id := substr(sampleID,1,12)]
hrd_raw[, sample_type := sub("^.*-([0-9]{2})$","\\1",sampleID)]
hrd_raw[, HRD := as.numeric(HRD)]
hrd01 <- hrd_raw[sample_type=="01" & is.finite(HRD)]

select_unique <- function(src, value_col, id_col) {
  by_patient <- split(src, src$patient_id)
  out <- lapply(seq_len(nrow(risk)), function(i) {
    pid <- risk$patient_id[i]
    z <- by_patient[[pid]]
    if (is.null(z) || !nrow(z)) return(data.table(patient_id=pid, source_record_id=NA_character_, source_value=NA_real_, candidate_n=0L, match_status="NO_PRIMARY_TUMOR_SAMPLE_TYPE_01"))
    if (nrow(z)>1L) return(data.table(patient_id=pid, source_record_id=paste(z[[id_col]],collapse=";"), source_value=NA_real_, candidate_n=nrow(z), match_status="AMBIGUOUS_MULTIPLE_TYPE_01_RECORDS_NOT_SELECTED"))
    data.table(patient_id=pid, source_record_id=as.character(z[[id_col]][1]), source_value=as.numeric(z[[value_col]][1]), candidate_n=1L, match_status="UNIQUE_SAMPLE_TYPE_01_RECORD")
  })
  rbindlist(out)
}
as_sel <- select_unique(as01,"AS","source_sample_id")
setnames(as_sel,c("source_record_id","source_value","candidate_n","match_status"),c("absolute_sample_id","aneuploidy_score","as_candidate_n","as_match_status"))
hrd_sel <- select_unique(hrd01,"HRD","sampleID")
setnames(hrd_sel,c("source_record_id","source_value","candidate_n","match_status"),c("hrd_sample_id","hrd_score","hrd_candidate_n","hrd_match_status"))

joined <- merge(risk,as_sel,by="patient_id",all.x=TRUE,sort=FALSE)
joined <- merge(joined,hrd_sel,by="patient_id",all.x=TRUE,sort=FALSE)
joined[, `:=`(aneuploidy_source="NCI GDC PanImmune ABSOLUTE_scores.tsv: AS",
              hrd_source="NCI GDC PanImmune TCGA.HRD_withSampleID.txt: HRD",
              source_match_level="TCGA sample-type 01; source does not encode vial/aliquot letter")]

## Preserve the pre-correction Table S1-mirror-derived outputs before updating canonical files.
archive_dir <- file.path(edir,"source_audit_previous_table_s1_mirror")
dir.create(archive_dir,recursive=TRUE,showWarnings=FALSE)
old_files <- c("TCGA_LUAD_ANEUPLOIDY_HRD_METRICS.tsv","TCGA_LUAD_ANEUPLOIDY_HRD_METRICS_LONG.tsv","FIG5E_GROUP_SUMMARY.tsv","FIG5E_WILCOXON_BH.tsv","Figure5E_Aneuploidy_HRD.png","Figure5E_Aneuploidy_HRD.pdf","Figure5E_Aneuploidy_HRD.svg","Figure5E_Aneuploidy_HRD.tiff")
for (f in old_files) {
  src <- file.path(edir,f)
  dst <- file.path(archive_dir,f)
  if (file.exists(src) && !file.exists(dst)) file.copy(src,dst,overwrite=FALSE)
}

write_tab(joined,file.path(edir,"TCGA_LUAD_ANEUPLOIDY_HRD_METRICS.tsv"))
plot_long <- rbindlist(list(
  joined[,.(patient_id,sample_id,risk_group,metric="aneuploidy_score",metric_label="Aneuploidy score (GDC ABSOLUTE AS)",value=aneuploidy_score,source_record_id=absolute_sample_id,source_match_level,source_field=aneuploidy_source)],
  joined[,.(patient_id,sample_id,risk_group,metric="hrd_score",metric_label="Homologous recombination defects (HRD)",value=hrd_score,source_record_id=hrd_sample_id,source_match_level,source_field=hrd_source)]
),use.names=TRUE)
write_tab(plot_long,file.path(edir,"TCGA_LUAD_ANEUPLOIDY_HRD_METRICS_LONG.tsv"))

metrics <- unique(plot_long$metric)
sumtab <- rbindlist(lapply(metrics,function(m) {
  x <- plot_long[metric==m & is.finite(value)]
  rbindlist(lapply(c("High risk","Low risk"),function(g) {
    y <- x[risk_group==g,value]
    data.table(metric=m,metric_label=unique(x$metric_label),risk_group=g,n_nonmissing=length(y),median=median(y),q1=unname(quantile(y,.25)),q3=unname(quantile(y,.75)),iqr=IQR(y))
  }))
}))
tests <- rbindlist(lapply(metrics,function(m) {
  x <- plot_long[metric==m & is.finite(value)]
  h <- x[risk_group=="High risk",value]; l <- x[risk_group=="Low risk",value]
  p <- wilcox.test(h,l,exact=FALSE)$p.value
  data.table(metric=m,metric_label=unique(x$metric_label),n_total_nonmissing=length(h)+length(l),p_value=p,test="Wilcoxon rank-sum; High vs Low; patient-level; BH across two Figure 5E metrics")
}))
tests[,BH_FDR_figure_family:=p.adjust(p_value,method="BH")]
write_tab(sumtab,file.path(edir,"FIG5E_GROUP_SUMMARY.tsv"))
write_tab(tests,file.path(edir,"FIG5E_WILCOXON_BH.tsv"))

sample_roster <- joined[,.(patient_id,sample_id,risk_group,absolute_sample_id,as_match_status,as_candidate_n,aneuploidy_score,hrd_sample_id,hrd_match_status,hrd_candidate_n,hrd_score,source_match_level)]
write_tab(sample_roster,file.path(edir,"FIG5E_FINAL_GDC_SAMPLE_MATCH.tsv"))

## Reconcile the selected GDC AS measure with the previously used Table S1 mirror values.
old_long_path <- file.path(archive_dir,"TCGA_LUAD_ANEUPLOIDY_HRD_METRICS_LONG.tsv")
if (file.exists(old_long_path)) {
  old_long <- readtab(old_long_path)
  s1 <- old_long[metric=="aneuploidy_score",.(patient_id,table_s1_mirror_aneuploidy=value)]
  comp <- merge(joined[,.(patient_id,sample_id,risk_group,absolute_sample_id,gdc_absolute_as=aneuploidy_score)],s1,by="patient_id",all.x=TRUE)
  comp[,difference_GDC_AS_minus_Table_S1_mirror:=gdc_absolute_as-table_s1_mirror_aneuploidy]
  comp[,exact_value_match:=!is.na(gdc_absolute_as) & !is.na(table_s1_mirror_aneuploidy) & gdc_absolute_as==table_s1_mirror_aneuploidy]
  write_tab(comp,file.path(edir,"FIG5E_ANEUPLOIDY_SOURCE_RECONCILIATION.tsv"))
}

maptab <- data.table(
  metric=c("Aneuploidy score","Homologous recombination defects (HRD)"),
  primary_source_file=c("ABSOLUTE_scores.tsv","TCGA.HRD_withSampleID.txt"),
  primary_source_field=c("AS","HRD"),
  source_level=c("NCI GDC PanImmune open-access file","NCI GDC PanImmune open-access file"),
  matching_rule=c("12-char patient barcode + unique sample-type 01 record; no vial letter in source", "12-char patient barcode + unique sample-type 01 record; no vial letter in source"),
  matched_patients=c(sum(is.finite(joined$aneuploidy_score)),sum(is.finite(joined$hrd_score))),
  high_n=c(sum(is.finite(joined$aneuploidy_score)&joined$risk_group=="High risk"),sum(is.finite(joined$hrd_score)&joined$risk_group=="High risk")),
  low_n=c(sum(is.finite(joined$aneuploidy_score)&joined$risk_group=="Low risk"),sum(is.finite(joined$hrd_score)&joined$risk_group=="Low risk")),
  notes=c("Chosen as primary because the local Table S1 source was a mirror and could not be validated against the official workbook; values are not merged.","Exact 486/486 value agreement with the Thorsson Table S1 mirror cross-check.")
)
write_tab(maptab,file.path(edir,"FIG5E_SOURCE_FIELD_MAPPING.tsv"))

qa <- data.table(check=c("Frozen roster","Aneuploidy GDC AS matches","HRD GDC matches","Ambiguous AS sample-type 01 records","Ambiguous HRD sample-type 01 records","Official GDC file SHA256 recorded"),
                 result=c("504 unique patients; High=252; Low=252",paste0(sum(is.finite(joined$aneuploidy_score)),"/504; High=",sum(is.finite(joined$aneuploidy_score)&joined$risk_group=="High risk"),"; Low=",sum(is.finite(joined$aneuploidy_score)&joined$risk_group=="Low risk")),paste0(sum(is.finite(joined$hrd_score)),"/504; High=",sum(is.finite(joined$hrd_score)&joined$risk_group=="High risk"),"; Low=",sum(is.finite(joined$hrd_score)&joined$risk_group=="Low risk")),sum(joined$as_match_status=="AMBIGUOUS_MULTIPLE_TYPE_01_RECORDS_NOT_SELECTED"),sum(joined$hrd_match_status=="AMBIGUOUS_MULTIPLE_TYPE_01_RECORDS_NOT_SELECTED"),"see INPUT_MANIFEST.tsv and source-data SHA-256 manifest"))
write_tab(qa,file.path(edir,"FIG5E_MATCH_QA.tsv"))

q_as <- tests[metric=="aneuploidy_score",BH_FDR_figure_family]
q_hrd <- tests[metric=="hrd_score",BH_FDR_figure_family]
facet_labels <- c(aneuploidy_score=paste0("Aneuploidy score (GDC ABSOLUTE AS)\nBH q = ",format(q_as,digits=3,scientific=TRUE)),
                  hrd_score=paste0("HRD score\nBH q = ",format(q_hrd,digits=3,scientific=TRUE)))
plot_long[,metric_facet:=factor(metric,levels=c("aneuploidy_score","hrd_score"),labels=facet_labels)]
plot_long[,risk_group:=factor(risk_group,levels=c("Low risk","High risk"))]
cols<-c("Low risk"="#377DA8","High risk"="#C45C55")
p<-ggplot(plot_long[is.finite(value)],aes(risk_group,value,color=risk_group,fill=risk_group))+
  geom_violin(width=.88,alpha=.12,linewidth=.35,trim=TRUE,na.rm=TRUE)+
  geom_jitter(width=.12,height=0,alpha=.32,size=1.15,show.legend=FALSE,na.rm=TRUE)+
  geom_boxplot(width=.32,outlier.shape=NA,alpha=.58,linewidth=.45,show.legend=FALSE,na.rm=TRUE)+
  facet_wrap(~metric_facet,nrow=1,scales="free_y")+
  scale_fill_manual(values=cols)+scale_color_manual(values=cols)+
  labs(title="Figure 5E | Genomic instability by frozen Kpy.Sig risk group",x=NULL,y="Published score")+
  theme_classic(base_size=11)+
  theme(plot.title=element_text(face="bold",size=13),strip.background=element_rect(fill="#F0F2F4",color=NA),strip.text=element_text(face="bold",size=10),axis.text=element_text(color="#222222"),legend.position="none",panel.spacing=unit(1.2,"lines"),plot.margin=margin(8,10,8,8))

fig_dir<-edir
ggsave(file.path(fig_dir,"Figure5E_Aneuploidy_HRD.png"),p,width=190,height=94,units="mm",dpi=600,device=grDevices::png,bg="white")
ggsave(file.path(fig_dir,"Figure5E_Aneuploidy_HRD.pdf"),p,width=190,height=94,units="mm",device=grDevices::pdf,bg="white")
ggsave(file.path(fig_dir,"Figure5E_Aneuploidy_HRD.svg"),p,width=190,height=94,units="mm",device=grDevices::svg,bg="white")
ggsave(file.path(fig_dir,"Figure5E_Aneuploidy_HRD.tiff"),p,width=190,height=94,units="mm",dpi=600,device=grDevices::tiff,compression="lzw",bg="white")

writeLines(capture.output(sessionInfo()),file.path(root,"08_CODE","sessionInfo_fig5e.txt"),useBytes=TRUE)
cat("Figure 5E finalized with official GDC sample-type 01 AS and HRD.\n")
print(tests)
print(sumtab)
print(qa)
