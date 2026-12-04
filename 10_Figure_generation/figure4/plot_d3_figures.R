options(stringsAsFactors=FALSE, scipen=999, warn=1)
.libPaths(c("external_data/KPY_FIG4_D3_20261103T120723Z",
            "external_data/KPY_FIG4_D2_20261103T031620Z",.libPaths()))
suppressPackageStartupMessages({library(data.table);library(survival);library(ggplot2);library(patchwork);library(cowplot);library(svglite);library(ragg)})
out <- "external_data/KPY_FIG4_D3_TEMPLATE_KM_TIME_ROC_20261103T120723Z"
cohort_order <- c("TCGA_LUAD","GSE14814","GSE29016","GSE30219","GSE31210","GSE37745","GSE42127","GSE50081","GSE68465","GSE72094")
pretty <- c(TCGA_LUAD="TCGA-LUAD",GSE14814="GSE14814",GSE29016="GSE29016",GSE30219="GSE30219",GSE31210="GSE31210",
            GSE37745="GSE37745",GSE42127="GSE42127",GSE50081="GSE50081",GSE68465="GSE68465",GSE72094="GSE72094")
high_col <- "#C94F54"; low_col <- "#3478A8"
roc_cols <- c("1 year"="#C94F54","3 years"="#3478A8","5 years"="#229A9A")
km_curve <- fread(file.path(out,"03_KM","KM_CURVE_SOURCE_DATA.tsv.gz"))
km_risk <- fread(file.path(out,"03_KM","KM_RISK_TABLE.tsv"))
km_stats <- fread(file.path(out,"03_KM","TEN_COHORT_KM_STATISTICS.tsv"))
roc_curve <- fread(file.path(out,"04_TIME_ROC","TIME_ROC_COORDINATES.tsv.gz"))
roc_auc <- fread(file.path(out,"04_TIME_ROC","TEN_COHORT_TIME_ROC_AUC.tsv"))
if (!nrow(km_curve) || !nrow(roc_auc)) stop("Required calculated plot data are absent.")
main <- fread(file.path(out,"02_RISK_GROUPS","TEN_COHORT_RSF_RISK_GROUPS.tsv.gz"))
main[,risk_score:=RSF_risk_score]
main[,OS_time:=OS_time_years] # For the three native-year sources, this is the unconverted raw native value.

theme_compact <- function(base=5.5) theme_classic(base_size=base,base_family="sans")
make_ci_polygon <- function(d, xmax) {
  d <- copy(d); setorder(d,time)
  step_edge <- function(v) {
    xx <- d$time; yy <- d[[v]]
    if (length(xx)==1) return(data.table(x=c(0,xmax),y=c(yy[1],yy[1])))
    xout <- c(xx[1]); yout <- c(yy[1])
    for (i in 2:length(xx)) {
      xout <- c(xout,xx[i],xx[i]); yout <- c(yout,yy[i-1],yy[i])
    }
    if (tail(xout,1)<xmax) {xout<-c(xout,xmax);yout<-c(yout,tail(yy,1))}
    data.table(x=xout,y=yout)
  }
  up <- step_edge("upper"); lo <- step_edge("lower")
  data.table(x=c(up$x,rev(lo$x)),y=c(up$y,rev(lo$y)),risk_group=d$risk_group[1])
}

make_km_plots <- function(cc, composite=FALSE, show_legend=FALSE) {
  st <- km_stats[cohort==cc]
  d <- km_curve[cohort==cc]
  r <- km_risk[cohort==cc]
  xmax <- max(d$time)
  # Figure curve lines and 95% Greenwood confidence bands are direct survfit outputs.
  poly <- rbindlist(lapply(split(d,d$risk_group),make_ci_polygon,xmax=xmax),fill=TRUE)
  curve <- ggplot() +
    geom_polygon(data=poly,aes(x=x,y=y,group=risk_group,fill=risk_group),alpha=.14,color=NA) +
    geom_step(data=d,aes(x=time,y=surv,color=risk_group,group=risk_group),direction="hv",linewidth=.38) +
    scale_color_manual(values=c("High risk"=high_col,"Low risk"=low_col),name="Risk group") +
    scale_fill_manual(values=c("High risk"=high_col,"Low risk"=low_col),guide="none") +
    scale_y_continuous(limits=c(0,1),breaks=c(0,.5,1),expand=expansion(mult=c(0,.02))) +
    scale_x_continuous(limits=c(0,xmax),breaks=sort(unique(r$time_years)),expand=expansion(mult=c(0,.02))) +
    labs(title=sprintf("%s (n=%d)",pretty[[cc]],st$n),x="Time (Years)",y="OS probability") +
    annotate("text",x=xmax*.97,y=.96,label=ifelse(is.na(st$logrank_p),"Log-rank P=NA",
      ifelse(st$logrank_p<.001,"Log-rank P < 0.001",sprintf("Log-rank P = %.3f",st$logrank_p))),
      hjust=1,vjust=1,size=1.55,family="sans") +
    theme_compact(5.4) + theme(legend.position=if(show_legend)"bottom" else "none",
      plot.title=element_text(face="bold",size=6.1,hjust=.5,margin=margin(b=1.2)),
      axis.title=element_text(size=4.8),axis.text=element_text(size=4.2,color="black"),
      axis.ticks=element_line(linewidth=.25),axis.line=element_line(linewidth=.28),
      plot.margin=margin(2,2,0,2,"pt"),legend.text=element_text(size=5),legend.key.width=grid::unit(7,"pt"),
      legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0))
  # True counts at risk at a small, cohort-specific set of positions spanning the full follow-up.
  r[, risk_group := factor(risk_group,levels=c("High risk","Low risk"))]
  r[, y := ifelse(risk_group=="High risk",2,1)]
  r[, label_hjust := ifelse(time_years==0,0,.5)]
  tab <- ggplot(r,aes(x=time_years,y=y,label=n_at_risk,color=risk_group,hjust=label_hjust))+
    geom_text(size=1.48,family="sans")+
    scale_color_manual(values=c("High risk"=high_col,"Low risk"=low_col),guide="none")+
    scale_x_continuous(limits=c(0,xmax),breaks=sort(unique(r$time_years)),expand=expansion(mult=c(0,.02)))+
    scale_y_continuous(limits=c(.45,2.55),breaks=c(2,1),labels=c("",""),expand=c(0,0))+
    labs(x=NULL,y=NULL,title="At risk")+
    theme_compact(4.4)+theme(plot.title=element_text(size=4.4,hjust=0,face="plain",margin=margin(b=0)),
      axis.text.x=element_blank(),axis.ticks.x=element_blank(),axis.title=element_blank(),
      axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.line=element_blank(),
      panel.grid=element_blank(),plot.margin=margin(0,2,1,2,"pt"))
  list(curve=curve,table=tab,panel=curve/tab+plot_layout(heights=c(3.7,1.1)),legend=curve+theme(legend.position="bottom"))
}

make_roc_plot <- function(cc, composite=FALSE) {
  d <- roc_curve[cohort==cc]
  a <- roc_auc[cohort==cc]
  # AUC labels use the exact returned estimates; NA/unstable values remain explicit.
  label_data <- copy(a)
  label_data[,time_label:=factor(paste0(time_years,ifelse(time_years==1," year"," years")),levels=c("1 year","3 years","5 years"))]
  label_data[,auc_label:=ifelse(is.finite(AUC),sprintf("%sy: %.3f",time_years,AUC),sprintf("%sy: NE",time_years))]
  label_data[,x:=.035]; label_data[,y:=.97-.09*match(time_years,c(1,3,5))]
  label_data[,label_color:=unname(roc_cols[as.character(time_label)])]
  p <- ggplot() + geom_abline(intercept=0,slope=1,linetype="dashed",linewidth=.28,color="grey60")
  if (nrow(d)) p <- p+geom_path(data=d,aes(x=FP,y=TP,color=factor(paste0(time_years,ifelse(time_years==1," year"," years")),levels=c("1 year","3 years","5 years"))),linewidth=.48,na.rm=TRUE)
  p <- p+geom_label(data=label_data,aes(x=x,y=y,label=auc_label,color=time_label),
       hjust=0,vjust=1,size=1.25,linewidth=0,fill=scales::alpha("white",.82),label.padding=grid::unit(.15,"mm"),family="sans",show.legend=FALSE)+
    scale_color_manual(values=roc_cols,breaks=c("1 year","3 years","5 years"),name=NULL) +
    scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1),expand=c(0,0))+
    scale_y_continuous(limits=c(0,1),breaks=c(0,.5,1),expand=c(0,0))+
    coord_fixed(ratio=1,clip="off")+
    labs(title=sprintf("%s (n=%d)",pretty[[cc]],unique(a$n)),x="1 - Specificity",y="Sensitivity")+
    theme_compact(5.4)+theme(plot.title=element_text(face="bold",size=6.1,hjust=.5,margin=margin(b=1.2)),
      axis.title=element_text(size=4.8),axis.text=element_text(size=4.2,color="black"),
      axis.ticks=element_line(linewidth=.25),axis.line=element_line(linewidth=.28),
      plot.margin=margin(2,3,2,3,"pt"),legend.position="none")
  p
}

save_four <- function(p,base,w_mm,h_mm) {
  ggsave(paste0(base,".png"),p,width=w_mm,height=h_mm,units="mm",dpi=600,device=grDevices::png,bg="white",limitsize=FALSE)
  ggsave(paste0(base,".pdf"),p,width=w_mm,height=h_mm,units="mm",device=grDevices::cairo_pdf,bg="white",limitsize=FALSE)
  ggsave(paste0(base,".svg"),p,width=w_mm,height=h_mm,units="mm",device=svglite::svglite,bg="white",limitsize=FALSE)
  ggsave(paste0(base,".tiff"),p,width=w_mm,height=h_mm,units="mm",dpi=600,device=grDevices::tiff,bg="white",compression="lzw",limitsize=FALSE)
}
save_individual <- function(p,base,w=75,h=72) {
  ggsave(paste0(base,".png"),p,width=w,height=h,units="mm",dpi=450,device=grDevices::png,bg="white",limitsize=FALSE)
  ggsave(paste0(base,".pdf"),p,width=w,height=h,units="mm",device=grDevices::cairo_pdf,bg="white",limitsize=FALSE)
}

# Individual KM panels and full 2 x 5 Figure 4C.
km_objs <- lapply(cohort_order,make_km_plots)
names(km_objs) <- cohort_order
for (cc in cohort_order) save_individual(km_objs[[cc]]$panel,file.path(out,"03_KM","INDIVIDUAL_KM",paste0(cc,"_KM")),82,75)
km_grid <- wrap_plots(lapply(km_objs,`[[`,"panel"),ncol=5)
km_legend <- cowplot::get_legend(km_objs[[1]]$legend+guides(fill="none")+theme(legend.position="bottom",legend.direction="horizontal"))
km_body <- cowplot::plot_grid(km_grid,km_legend,ncol=1,rel_heights=c(1,.035))
fig4c <- cowplot::ggdraw()+cowplot::draw_plot(km_body,x=.01,y=.005,width=.985,height=.985)+
  cowplot::draw_label("C",x=.004,y=.997,hjust=0,vjust=1,fontface="bold",size=16,fontfamily="sans")
save_four(fig4c,file.path(out,"03_KM","FIGURE4C_KM_10_COHORTS"),190,128)

# Individual time-dependent ROC plots and full 2 x 5 Figure 4D.
roc_objs <- lapply(cohort_order,make_roc_plot); names(roc_objs)<-cohort_order
for (cc in cohort_order) save_individual(roc_objs[[cc]],file.path(out,"04_TIME_ROC","INDIVIDUAL_ROC",paste0(cc,"_timeROC")),72,72)
roc_grid <- wrap_plots(roc_objs,ncol=5)
roc_legend_data <- data.table(x=rep(c(1,2),3),y=1,year=factor(rep(c("1 year","3 years","5 years"),each=2),levels=c("1 year","3 years","5 years")))
roc_legend_plot <- ggplot(roc_legend_data,aes(x,y,color=year,group=year))+geom_line(linewidth=.55)+
  scale_color_manual(values=roc_cols,name=NULL)+theme_void(base_family="sans")
roc_legend <- cowplot::get_legend(roc_legend_plot+theme(legend.position="bottom",legend.direction="horizontal",legend.text=element_text(size=5),legend.key.width=grid::unit(11,"pt")))
roc_body <- cowplot::plot_grid(roc_grid,roc_legend,ncol=1,rel_heights=c(1,.035))
fig4d <- cowplot::ggdraw()+cowplot::draw_plot(roc_body,x=.005,y=.005,width=.99,height=.985)+
  cowplot::draw_label("D",x=.004,y=.997,hjust=0,vjust=1,fontface="bold",size=16,fontfamily="sans")
save_four(fig4d,file.path(out,"04_TIME_ROC","FIGURE4D_TIME_ROC_10_COHORTS"),190,99)

# Native-scale audit KM plots for the three triangulated cohorts, clearly separated from main figures.
for (cc in c("GSE14814","GSE29016","GSE50081")) {
  x <- main[cohort==cc]
  x[,risk_group:=factor(ifelse(risk_score>median(risk_score),"High risk","Low risk"),levels=c("Low risk","High risk"))]
  f <- survfit(survival::Surv(OS_time,OS_event)~risk_group,data=x,conf.type="log-log")
  s <- summary(f,censored=FALSE)
  dd <- data.table(time=as.numeric(s$time),surv=as.numeric(s$surv),lower=as.numeric(s$lower),upper=as.numeric(s$upper),strata=as.character(s$strata))
  dd[,risk_group:=ifelse(grepl("High risk",strata),"High risk","Low risk")]
  xmax <- ceiling(max(x$OS_time))
  g <- ggplot(dd,aes(time,surv,color=risk_group,fill=risk_group))+geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.12,color=NA)+
    geom_step(linewidth=.5,direction="hv")+scale_color_manual(values=c("High risk"=high_col,"Low risk"=low_col))+
    scale_fill_manual(values=c("High risk"=high_col,"Low risk"=low_col),guide="none")+
    scale_y_continuous(limits=c(0,1))+scale_x_continuous(limits=c(0,xmax))+
    labs(title=paste0(pretty[[cc]],": native OS.time scale (unit provenance audit only)"),x="Raw OS.time (unit not explicitly stated in native D1 field)",y="OS probability")+
    theme_compact(10)+theme(legend.position="bottom",plot.title=element_text(face="bold"))
  save_individual(g,file.path(out,"03_KM","RAW_SCALE_AUDIT",paste0(cc,"_KM_RAW_SCALE_AUDIT")),120,90)
}

# TCGA OOF-only sensitivity KM/ROC. This is never merged into the main apparent-score cohort.
sens <- fread(file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_APPARENT_VS_OOF_METRICS.tsv"))
oof_pred <- fread(file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_OOF_PREDICTIONS.tsv.gz"))
oofkm <- km_curve[cohort=="TCGA_LUAD"] # Recompute isolated OOF curve directly from OOF patients.
oof_pred[,risk_group:=factor(ifelse(risk_score>median(risk_score),"High risk","Low risk"),levels=c("Low risk","High risk"))]
oof_fit <- survfit(Surv(OS_time_years,OS_event)~risk_group,data=oof_pred,conf.type="log-log")
oof_sum <- summary(oof_fit,censored=FALSE)
oof_km_data <- data.table(time=as.numeric(oof_sum$time),surv=as.numeric(oof_sum$surv),lower=as.numeric(oof_sum$lower),upper=as.numeric(oof_sum$upper),strata=as.character(oof_sum$strata))
oof_km_data[,risk_group:=ifelse(grepl("High risk",strata),"High risk","Low risk")]
oof_logrank <- 1-pchisq(survdiff(Surv(OS_time_years,OS_event)~risk_group,data=oof_pred)$chisq,df=1)
p_oof_km <- ggplot(oof_km_data,aes(time,surv,color=risk_group,fill=risk_group))+geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.14,color=NA)+
  geom_step(linewidth=.65,direction="hv")+scale_color_manual(values=c("High risk"=high_col,"Low risk"=low_col),name="Risk group")+
  scale_fill_manual(values=c("High risk"=high_col,"Low risk"=low_col),guide="none")+scale_y_continuous(limits=c(0,1))+ 
  labs(title=sprintf("TCGA-LUAD three-fold held-out predictions (n=%d; log-rank P=%s)",nrow(oof_pred),ifelse(oof_logrank<.001,"<0.001",sprintf("%.3f",oof_logrank))),x="Time (Years)",y="OS probability")+
  theme_compact(10)+theme(legend.position="bottom",plot.title=element_text(face="bold"))
save_individual(p_oof_km,file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_OOF_KM"),130,100)
oof_roc_data <- fread(file.path(out,"04_TIME_ROC","TIME_ROC_COORDINATES.tsv.gz"))
oof_roc_data <- tcga_oof_roc_curve <- data.table()
# Recompute only the plotted coordinates from the already-frozen OOF predictions for its supplement.
library(timeROC)
oro <- timeROC(T=oof_pred$OS_time_years,delta=oof_pred$OS_event,marker=oof_pred$risk_score,cause=1,weighting="marginal",times=c(1,3,5),iid=TRUE)
for (j in seq_along(c(1,3,5))) {
  q <- data.table(FP=as.numeric(oro$FP[,j]),TP=as.numeric(oro$TP[,j]))[is.finite(FP)&is.finite(TP)]
  q <- unique(q); setorder(q,FP,TP)
  q[,`:=`(time_years=c(1,3,5)[j],time_label=factor(paste0(c(1,3,5)[j],ifelse(c(1,3,5)[j]==1," year"," years")),levels=names(roc_cols)))]
  tcga_oof_roc_curve <- rbind(tcga_oof_roc_curve,q,fill=TRUE)
}
oof_auc <- sens[score_source=="TCGA_3FOLD_HELDOUT_SELECTED_CONFIGURATION"]
p_oof_roc <- ggplot(tcga_oof_roc_curve,aes(FP,TP,color=time_label))+geom_abline(intercept=0,slope=1,linetype="dashed",color="grey60")+
  geom_path(linewidth=.8)+scale_color_manual(values=roc_cols,name=NULL)+coord_fixed()+scale_x_continuous(limits=c(0,1))+scale_y_continuous(limits=c(0,1))+
  labs(title="TCGA-LUAD three-fold held-out time-dependent ROC",x="1 - Specificity",y="Sensitivity")+
  theme_compact(10)+theme(legend.position="bottom",plot.title=element_text(face="bold"))+
  annotate("text",x=.98,y=.05,label=paste(sprintf("%sy AUC %.3f",oof_auc$time_years,oof_auc$AUC),collapse="\n"),hjust=1,vjust=0,size=3,family="sans")
save_individual(p_oof_roc,file.path(out,"05_TCGA_OOF_SENSITIVITY","TCGA_OOF_TIME_ROC"),100,95)

cat("Plot exports complete: Figure 4C/D in PNG/PDF/SVG/TIFF; 10 individual KM and 10 individual ROC in PNG/PDF.\n")
