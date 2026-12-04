suppressWarnings(try(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.936"),silent=TRUE))
.libPaths(c("external_data/KPY_FIG4_D2_20261103T031620Z",.libPaths()))
out <- "external_data/KPY_FIG4_D2_TEMPLATE_SIX_ALGORITHM_MODEL_20261103T031620Z"
stopifnot(requireNamespace("data.table",quietly=TRUE),requireNamespace("survival",quietly=TRUE))
Surv <- survival::Surv
makediff1 <- survivalsvm::makediff1
read_tab <- function(p) data.table::fread(p,data.table=FALSE,check.names=FALSE,nThread=2)
write_tab <- function(x,p,gz=FALSE) {
  if (gz) { con<-gzfile(p,"wt"); on.exit(close(con),add=TRUE); write.table(x,con,sep="\t",quote=FALSE,row.names=FALSE,na="") }
  else write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="")
}
log_path <- file.path(out,"09_REVIEW","COMPUTATION_LOG.txt")
log_msg <- function(...) { s<-paste0(format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),"\t",paste(...,collapse=" ")); cat(s,"\n",file=log_path,append=TRUE); cat(s,"\n") }
genes_map <- read_tab(file.path(out,"02_FROZEN_DATA","KPY314_TO_COMMON222_MAPPING.tsv"))
genes <- as.character(genes_map$gene_symbol[genes_map$model_input_222])
if(length(genes)!=222L || anyDuplicated(genes)) stop("Model input must be the frozen 222-gene list")
all_data <- read_tab(file.path(out,"02_FROZEN_DATA","TEN_COHORT_MODEL_READY_MATRIX.tsv.gz"))
cohorts <- c("TCGA_LUAD","GSE14814","GSE29016","GSE30219","GSE31210","GSE37745","GSE42127","GSE50081","GSE68465","GSE72094")
if(!all(c("cohort","patient_id","sample_id","OS_time","OS_event","time_unit_used",genes)%in%names(all_data))) stop("Model-ready input schema mismatch")
tcga <- all_data[all_data$cohort=="TCGA_LUAD",,drop=FALSE]
if(nrow(tcga)!=504L || sum(tcga$OS_event==1)!=182L || sum(tcga$OS_event==0)!=322L) stop("TCGA model-ready cohort count/event invariant failed")
if(anyDuplicated(tcga$patient_id) || any(!is.finite(tcga$OS_time)|tcga$OS_time<=0)) stop("TCGA patient/time invariant failed")

# Seeded event-stratified 3-fold split. No validation labels are used for fitting or score orientation.
set.seed(20261103)
fold_id <- integer(nrow(tcga))
for (st in c(0L,1L)) {
  ii <- which(tcga$OS_event==st)
  ii <- sample(ii,length(ii),replace=FALSE)
  fold_id[ii] <- rep(seq_len(3L),length.out=length(ii))
}
if(any(fold_id==0L)) stop("Unassigned CV fold")
fold_assign <- data.frame(cohort=tcga$cohort,patient_id=tcga$patient_id,sample_id=tcga$sample_id,OS_event=tcga$OS_event,fold=fold_id,stringsAsFactors=FALSE)
write_tab(fold_assign,file.path(out,"03_CV","TCGA_THREE_FOLD_ASSIGNMENTS.tsv"))
fold_summary <- do.call(rbind,lapply(1:3,function(k) data.frame(fold=k,n=sum(fold_id==k),deaths=sum(tcga$OS_event[fold_id==k]==1),censored=sum(tcga$OS_event[fold_id==k]==0))))
write_tab(fold_summary,file.path(out,"03_CV","TCGA_THREE_FOLD_COUNTS.tsv"))

feature_names <- paste0("X",sprintf("%03d",seq_along(genes)))
config <- list(
  RSF=list(list(config_id="RSF_NODESIZE10",nodesize=10L,ntree=300L,splitrule="logrank"),list(config_id="RSF_NODESIZE15",nodesize=15L,ntree=300L,splitrule="logrank")),
  GBM=list(list(config_id="GBM_T500_D2",n.trees=500L,interaction.depth=2L,shrinkage=0.001,n.minobsinnode=10L),list(config_id="GBM_T1000_D3",n.trees=1000L,interaction.depth=3L,shrinkage=0.001,n.minobsinnode=10L)),
  SuperPC=list(list(config_id="SuperPC_NTHRESH10",n.threshold=10L,n.fold=3L,s0.perc=0.5),list(config_id="SuperPC_NTHRESH20",n.threshold=20L,n.fold=3L,s0.perc=0.5)),
  CoxBoost=list(list(config_id="CoxBoost_STEP100",stepno=100L,maxstepno=500L),list(config_id="CoxBoost_STEP500",stepno=500L,maxstepno=500L)),
  Survival_SVM=list(list(config_id="SurvivalSVM_GAMMA025",gamma.mu=0.25,type="vanbelle1",diff.meth="makediff1",opt.meth="quadprog",kernel="add_kernel"),list(config_id="SurvivalSVM_GAMMA1",gamma.mu=1.0,type="vanbelle1",diff.meth="makediff1",opt.meth="quadprog",kernel="add_kernel")),
  plsRcox=list(list(config_id="plsRcox_NT5",nt=5L),list(config_id="plsRcox_NT10",nt=10L))
)
contract <- do.call(rbind,lapply(names(config),function(a)do.call(rbind,lapply(config[[a]],function(z){vals<-unlist(z,use.names=TRUE);data.frame(algorithm=a,config_id=z$config_id,parameter_contract=paste(paste(names(vals),vals,sep="="),collapse=";"),parameter_source=if(a=="RSF")"Author standalone code nodesize=15; ntree reduced to 300 cap; second nodesize=10." else if(a=="GBM")"Author standalone code depth=3, min node=10, shrinkage=.001 and 10,000-tree CV; two fixed reduced tree/depth settings under compute cap." else if(a=="SuperPC")"Author code s0.perc=.5, n.threshold=20, 10-fold CV; threshold grid size reduced/retained and inner 3-fold; screening confined to outer training fold." else if(a=="CoxBoost")"Author code optimCoxBoostPenalty and maxstepno=500; use training-only optimized penalty and fixed steps to avoid extra CV." else if(a=="Survival_SVM")"Author standalone gamma.mu=.25, vanbelle1, makediff1, quadprog, add_kernel; second gamma from author combination block." else "Author code CV up to nt=10; fixed 5 and 10 components instead of inner CV selection.",stringsAsFactors=FALSE)}))))
write_tab(contract,file.path(out,"03_CV","SIX_ALGORITHM_PARAMETER_CONTRACT.tsv"))
saveRDS(config,file.path(out,"03_CV","prespecified_parameter_configurations.rds"))

zscore_train <- function(xtr,xother=NULL) {
  mu <- vapply(seq_len(ncol(xtr)),function(j)mean(xtr[,j]),numeric(1))
  ss <- vapply(seq_len(ncol(xtr)),function(j)stats::sd(xtr[,j]),numeric(1))
  zero <- !is.finite(ss) | ss==0
  ss[zero] <- 1
  a <- sweep(sweep(xtr,2,mu,"-"),2,ss,"/")
  b <- if(is.null(xother)) NULL else sweep(sweep(xother,2,mu,"-"),2,ss,"/")
  colnames(a)<-feature_names; if(!is.null(b)) colnames(b)<-feature_names
  list(train=a,other=b,center=mu,scale=ss,zero_sd=zero)
}
zscore_cohort <- function(x) {
  mu<-vapply(seq_len(ncol(x)),function(j)mean(x[,j]),numeric(1)); ss<-vapply(seq_len(ncol(x)),function(j)stats::sd(x[,j]),numeric(1)); zero<-!is.finite(ss)|ss==0;ss[zero]<-1
  z<-sweep(sweep(x,2,mu,"-"),2,ss,"/");colnames(z)<-feature_names
  list(x=z,center=mu,scale=ss,zero_sd=zero)
}
model_df <- function(x,time=NULL,event=NULL,with_outcome=FALSE) {
  d<-as.data.frame(x,check.names=FALSE);names(d)<-feature_names
  if(with_outcome) { d$OS_time<-as.numeric(time); d$OS_event<-as.integer(event); d<-d[,c("OS_time","OS_event",feature_names),drop=FALSE] }
  d
}
cindex <- function(time,event,score) {
  ok<-is.finite(time)&time>0&!is.na(event)&event%in%c(0,1)&is.finite(score)
  if(sum(ok)<2L || sum(event[ok]==1)<1L) return(NA_real_)
  d<-data.frame(time=time[ok],event=event[ok],score=score[ok])
  as.numeric(survival::concordance(survival::Surv(time,event)~score,data=d,reverse=TRUE)$concordance)
}
# Verify the chosen C-index direction: higher score must mean earlier death.
if(abs(cindex(c(1,2,3),c(1,1,1),c(3,2,1))-1)>1e-8) stop("Harrell C-index direction QA failed")

extract_vector <- function(obj,n) {
  v<-obj
  if(is.list(obj) && !is.data.frame(obj)) {
    fields<-c("predicted","v.pred","lp","score","risk","fit","pred")
    hit<-fields[fields%in%names(obj)]
    if(length(hit)) v<-obj[[hit[1]]]
  }
  if(is.matrix(v)||is.data.frame(v)) {
    if(nrow(v)==n) v<-if(ncol(v)==1L) v[,1] else rowMeans(v,na.rm=TRUE)
    else if(ncol(v)==n) v<-if(nrow(v)==1L) v[1,] else colMeans(v,na.rm=TRUE)
  }
  v<-as.numeric(v)
  if(length(v)!=n || any(!is.finite(v))) stop("Prediction output is not a finite n-vector (n=",n,", length=",length(v),")")
  v
}
fit_model <- function(algorithm,cfg,xtr,time,event,xnew,seed) {
  set.seed(seed)
  dtr<-model_df(xtr,time,event,with_outcome=TRUE)
  dfnew<-model_df(xnew)
  aux<-list()
  if(algorithm=="RSF") {
    fit<-randomForestSRC::rfsrc(Surv(OS_time,OS_event)~.,data=dtr,ntree=cfg$ntree,nodesize=cfg$nodesize,splitrule=cfg$splitrule,importance=FALSE,proximity=FALSE,forest=TRUE,seed=seed,nthread=1)
    ptrain<-extract_vector(predict(fit,newdata=model_df(xtr)),nrow(xtr))
    pnew<-extract_vector(predict(fit,newdata=dfnew),nrow(xnew))
  } else if(algorithm=="GBM") {
    fit<-gbm::gbm(survival::Surv(OS_time,OS_event)~.,data=dtr,distribution="coxph",n.trees=cfg$n.trees,interaction.depth=cfg$interaction.depth,n.minobsinnode=cfg$n.minobsinnode,shrinkage=cfg$shrinkage,bag.fraction=0.5,train.fraction=1,cv.folds=0,n.cores=1,verbose=FALSE)
    ptrain<-extract_vector(predict(fit,newdata=model_df(xtr),n.trees=cfg$n.trees,type="link"),nrow(xtr))
    pnew<-extract_vector(predict(fit,newdata=dfnew,n.trees=cfg$n.trees,type="link"),nrow(xnew))
  } else if(algorithm=="SuperPC") {
    dat<-list(x=t(xtr),y=as.numeric(time),censoring.status=as.integer(event),featurenames=genes)
    fit<-superpc::superpc.train(data=dat,type="survival",s0.perc=cfg$s0.perc)
    cv<-superpc::superpc.cv(fit,dat,n.threshold=cfg$n.threshold,n.fold=cfg$n.fold,n.components=3,min.features=5,max.features=nrow(dat$x),compute.fullcv=TRUE,compute.preval=TRUE)
    sc<-as.matrix(cv$scor); if(!length(cv$thresholds)||!length(sc)) stop("SuperPC CV returned empty threshold/score grid")
    ix<-if(nrow(sc)>=1L) which.max(sc[1,]) else which.max(sc)
    threshold<-as.numeric(cv$thresholds[ix]); if(!is.finite(threshold)) stop("SuperPC selected threshold is not finite")
    ptrain<-extract_vector(superpc::superpc.predict(fit,dat,list(x=t(xtr)),threshold=threshold,n.components=1)$v.pred,nrow(xtr))
    pnew<-extract_vector(superpc::superpc.predict(fit,dat,list(x=t(xnew)),threshold=threshold,n.components=1)$v.pred,nrow(xnew))
    aux<-list(threshold=threshold,cv_thresholds=cv$thresholds,cv_scores=cv$scor,train_data=dat)
  } else if(algorithm=="CoxBoost") {
    pen_obj<-CoxBoost::optimCoxBoostPenalty(time,event,xtr,maxstepno=cfg$maxstepno,parallel=FALSE,trace=FALSE)
    penalty<-if(is.list(pen_obj)) as.numeric(pen_obj$penalty) else as.numeric(pen_obj)
    if(length(penalty)!=1L||!is.finite(penalty)||penalty<=0) stop("CoxBoost penalty optimizer returned invalid penalty")
    fit<-CoxBoost::CoxBoost(time,event,xtr,stepno=cfg$stepno,penalty=penalty,trace=FALSE)
    ptrain<-extract_vector(predict(fit,newdata=xtr,type="lp"),nrow(xtr))
    pnew<-extract_vector(predict(fit,newdata=xnew,type="lp"),nrow(xnew))
    aux<-list(penalty=penalty,penalty_method="optimCoxBoostPenalty on training partition")
  } else if(algorithm=="Survival_SVM") {
    fit<-survivalsvm::survivalsvm(survival::Surv(OS_time,OS_event)~.,data=dtr,gamma.mu=cfg$gamma.mu,type=cfg$type,diff.meth=cfg$diff.meth,opt.meth=cfg$opt.meth,kernel=cfg$kernel)
    ptrain<-extract_vector(predict(fit,newdata=model_df(xtr))$predicted,nrow(xtr))
    pnew<-extract_vector(predict(fit,newdata=dfnew)$predicted,nrow(xnew))
  } else if(algorithm=="plsRcox") {
    fit<-plsRcox::plsRcox(as.data.frame(xtr),time=time,event=event,nt=cfg$nt)
    ptrain<-extract_vector(predict(fit,type="lp",newdata=as.data.frame(xtr)),nrow(xtr))
    pnew<-extract_vector(predict(fit,type="lp",newdata=as.data.frame(xnew)),nrow(xnew))
  } else stop("Unknown algorithm: ",algorithm)
  list(model=fit,raw_train=ptrain,raw_new=pnew,aux=aux)
}

cache_dir<-file.path(out,"03_CV","checkpoints");dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
algorithms<-names(config)
for(alg in algorithms) for(cf in config[[alg]]) for(fold in 1:3) {
  key<-paste(alg,cf$config_id,paste0("F",fold),sep="__")
  cache_file<-file.path(cache_dir,paste0(key,".rds"))
  if(file.exists(cache_file)) {
    prev<-tryCatch(readRDS(cache_file),error=function(e)NULL)
    if(!is.null(prev)&&identical(prev$status,"COMPLETE")) { log_msg("CV_REUSE",key); next }
  }
  tr_idx<-which(fold_id!=fold); va_idx<-which(fold_id==fold)
  xtr0<-as.matrix(tcga[tr_idx,genes,drop=FALSE]);xva0<-as.matrix(tcga[va_idx,genes,drop=FALSE])
  zz<-zscore_train(xtr0,xva0)
  run_seed<-20261103L+match(alg,algorithms)*10000L+match(cf$config_id,vapply(config[[alg]],function(z)z$config_id,character(1)))*100L+fold
  start<-Sys.time();log_msg("CV_START",key,"n_train",length(tr_idx),"n_validation",length(va_idx),"events_train",sum(tcga$OS_event[tr_idx]==1),"events_validation",sum(tcga$OS_event[va_idx]==1))
  ans<-tryCatch({
    fitres<-fit_model(alg,cf,zz$train,tcga$OS_time[tr_idx],tcga$OS_event[tr_idx],zz$other,run_seed)
    cp<-cindex(tcga$OS_time[tr_idx],tcga$OS_event[tr_idx],fitres$raw_train)
    cn<-cindex(tcga$OS_time[tr_idx],tcga$OS_event[tr_idx],-fitres$raw_train)
    orient<-if(is.finite(cn)&&is.finite(cp)&&cn>cp) -1 else 1
    val_score<-orient*fitres$raw_new
    row<-data.frame(algorithm=alg,config_id=cf$config_id,fold=fold,status="COMPLETE",n_train=length(tr_idx),n_validation=length(va_idx),train_events=sum(tcga$OS_event[tr_idx]==1),validation_events=sum(tcga$OS_event[va_idx]==1),train_cindex_raw=cp,train_cindex_reversed=cn,risk_orientation_sign=orient,validation_cindex=cindex(tcga$OS_time[va_idx],tcga$OS_event[va_idx],val_score),fit_seconds=as.numeric(difftime(Sys.time(),start,units="secs")),error="",stringsAsFactors=FALSE)
    pp<-data.frame(algorithm=alg,config_id=cf$config_id,fold=fold,cohort="TCGA_LUAD",patient_id=tcga$patient_id[va_idx],sample_id=tcga$sample_id[va_idx],OS_time=tcga$OS_time[va_idx],OS_event=tcga$OS_event[va_idx],raw_score=fitres$raw_new,risk_score=val_score,risk_orientation_sign=orient,stringsAsFactors=FALSE)
    list(status="COMPLETE",row=row,pred=pp,scale_zero_sd=sum(zz$zero_sd),aux=fitres$aux)
  },error=function(e){
    row<-data.frame(algorithm=alg,config_id=cf$config_id,fold=fold,status="FAILED",n_train=length(tr_idx),n_validation=length(va_idx),train_events=sum(tcga$OS_event[tr_idx]==1),validation_events=sum(tcga$OS_event[va_idx]==1),train_cindex_raw=NA_real_,train_cindex_reversed=NA_real_,risk_orientation_sign=NA_real_,validation_cindex=NA_real_,fit_seconds=as.numeric(difftime(Sys.time(),start,units="secs")),error=conditionMessage(e),stringsAsFactors=FALSE)
    list(status="FAILED",row=row,pred=NULL,error=conditionMessage(e))
  })
  saveRDS(ans,cache_file)
  log_msg("CV_END",key,ans$status,"seconds",round(as.numeric(difftime(Sys.time(),start,units="secs")),2),if(!is.null(ans$error)) paste("ERROR",ans$error) else "")
  cache_paths<-list.files(cache_dir,pattern="\\.rds$",full.names=TRUE)
  cached<-lapply(cache_paths,function(p)tryCatch(readRDS(p),error=function(e)NULL));cached<-Filter(Negate(is.null),cached)
  rows<-lapply(cached,function(z)z$row);rows<-Filter(Negate(is.null),rows)
  preds<-lapply(cached,function(z)z$pred);preds<-Filter(Negate(is.null),preds)
  if(length(rows)) write_tab(do.call(rbind,rows),file.path(out,"03_CV","TCGA_CV_FOLD_RESULTS.tsv"))
  if(length(preds)) write_tab(do.call(rbind,preds),file.path(out,"03_CV","TCGA_CV_FOLD_PREDICTIONS.tsv.gz"),gz=TRUE)
}

cache_paths<-list.files(cache_dir,pattern="\\.rds$",full.names=TRUE)
cached<-lapply(cache_paths,function(p)readRDS(p));cvrows<-do.call(rbind,lapply(cached,function(z)z$row));cvpred<-do.call(rbind,Filter(Negate(is.null),lapply(cached,function(z)z$pred)))
write_tab(cvrows,file.path(out,"03_CV","TCGA_CV_FOLD_RESULTS.tsv"))
write_tab(cvpred,file.path(out,"03_CV","TCGA_CV_FOLD_PREDICTIONS.tsv.gz"),gz=TRUE)
cv_config<-do.call(rbind,lapply(algorithms,function(alg){
  do.call(rbind,lapply(config[[alg]],function(cf){z<-cvrows[cvrows$algorithm==alg & cvrows$config_id==cf$config_id,,drop=FALSE];complete<-nrow(z)==3L&&all(z$status=="COMPLETE")&&all(is.finite(z$validation_cindex));pp<-cvpred[cvpred$algorithm==alg&cvpred$config_id==cf$config_id,,drop=FALSE];pp<-pp[match(tcga$patient_id,pp$patient_id),,drop=FALSE];data.frame(algorithm=alg,config_id=cf$config_id,n_folds=nrow(z),n_complete=sum(z$status=="COMPLETE"),mean_fold_cindex=if(complete)mean(z$validation_cindex) else NA_real_,sd_fold_cindex=if(complete)stats::sd(z$validation_cindex) else NA_real_,pooled_oof_cindex=if(complete&&nrow(pp)==nrow(tcga))cindex(tcga$OS_time,tcga$OS_event,pp$risk_score) else NA_real_,sum_fit_seconds=sum(z$fit_seconds,na.rm=TRUE),status=if(complete)"COMPLETE" else "INCOMPLETE_OR_FAILED",stringsAsFactors=FALSE)}))
}))
write_tab(cv_config,file.path(out,"03_CV","TCGA_CV_MODEL_COMPARISON.tsv"))
selected<-do.call(rbind,lapply(algorithms,function(alg){z<-cv_config[cv_config$algorithm==alg&cv_config$status=="COMPLETE",,drop=FALSE];if(!nrow(z)) return(data.frame(algorithm=alg,selected_config=NA_character_,selected_cv_mean=NA_real_,selection_status="NO_COMPLETE_CONFIG"));z<-z[order(-z$mean_fold_cindex,z$config_id),,drop=FALSE];data.frame(algorithm=alg,selected_config=z$config_id[1],selected_cv_mean=z$mean_fold_cindex[1],selection_status="SELECTED_BY_TCGA_3FOLD_MEAN_CINDEX",stringsAsFactors=FALSE)}))
if(any(selected$selection_status!="SELECTED_BY_TCGA_3FOLD_MEAN_CINDEX")) stop("At least one algorithm has no complete CV configuration; no silent omission allowed")
write_tab(selected,file.path(out,"03_CV","SELECTED_CONFIGURATION_BY_ALGORITHM.tsv"))

predict_bundle <- function(bundle,x) {
  alg<-bundle$algorithm;fit<-bundle$model;cf<-bundle$config;dfx<-model_df(x)
  if(alg=="RSF") predict(fit,newdata=dfx)$predicted
  else if(alg=="GBM") gbm::predict.gbm(fit,newdata=dfx,n.trees=cf$n.trees,type="link")
  else if(alg=="SuperPC") superpc::superpc.predict(fit,bundle$aux$train_data,list(x=t(x)),threshold=bundle$aux$threshold,n.components=1)$v.pred
  else if(alg=="CoxBoost") utils::getS3method("predict","CoxBoost",envir=asNamespace("CoxBoost"))(fit,newdata=x,type="lp")
  else if(alg=="Survival_SVM") predict(fit,newdata=dfx)$predicted
  else if(alg=="plsRcox") predict(fit,type="lp",newdata=as.data.frame(x))
  else stop("Unknown model bundle: ",alg)
}

# One final full-TCGA refit per algorithm, selected using TCGA CV only.
final_bundles<-list();final_tcga_fit_pred<-list();final_projected<-list();projection_qc<-list();risk_qc<-list()
for(alg in algorithms) {
  cf_id<-selected$selected_config[selected$algorithm==alg]
  cf<-config[[alg]][[which(vapply(config[[alg]],function(z)identical(z$config_id,cf_id),logical(1)))]]
  xraw<-as.matrix(tcga[,genes,drop=FALSE]); zz<-zscore_train(xraw)
  fpath<-file.path(out,"04_MODELS",if(alg=="Survival_SVM")"Survival_SVM" else alg,paste0(alg,"_selected_final_model.rds"))
  if(file.exists(fpath)) {
    bundle<-readRDS(fpath);log_msg("FINAL_MODEL_REUSE",alg,cf_id)
  } else {
    start<-Sys.time();log_msg("FINAL_MODEL_START",alg,cf_id)
    fitres<-fit_model(alg,cf,zz$train,tcga$OS_time,tcga$OS_event,zz$train,20261103L+match(alg,algorithms)*100000L)
    cp<-cindex(tcga$OS_time,tcga$OS_event,fitres$raw_train);cn<-cindex(tcga$OS_time,tcga$OS_event,-fitres$raw_train);orient<-if(is.finite(cn)&&is.finite(cp)&&cn>cp)-1 else 1
    bundle<-list(algorithm=alg,config=cf,model=fitres$model,aux=fitres$aux,genes=genes,feature_names=feature_names,center=zz$center,scale=zz$scale,zero_sd=zz$zero_sd,risk_orientation_sign=orient,train_cindex_raw=cp,train_cindex_reversed=cn,training_patient_ids=tcga$patient_id,cohortwise_geo_zscore=TRUE,seed=20261103)
    saveRDS(bundle,fpath)
    log_msg("FINAL_MODEL_END",alg,"seconds",round(as.numeric(difftime(Sys.time(),start,units="secs")),2),"orient",orient)
  }
  final_bundles[[alg]]<-bundle
  fullrisk<-bundle$risk_orientation_sign*extract_vector(predict_bundle(bundle,zz$train),nrow(tcga))
  final_tcga_fit_pred[[alg]]<-data.frame(cohort="TCGA_LUAD",patient_id=tcga$patient_id,sample_id=tcga$sample_id,algorithm=alg,config_id=cf_id,OS_time=tcga$OS_time,OS_event=tcga$OS_event,time_unit_used=tcga$time_unit_used,risk_score=fullrisk,score_source="FINAL_FULL_TCGA_FIT_APPARENT",stringsAsFactors=FALSE)
  for(co in setdiff(cohorts,"TCGA_LUAD")) {
    dd<-all_data[all_data$cohort==co,,drop=FALSE]; x0<-as.matrix(dd[,genes,drop=FALSE]);sc<-zscore_cohort(x0)
    scpred<-tryCatch(bundle$risk_orientation_sign*extract_vector(predict_bundle(bundle,sc$x),nrow(dd)),error=function(e)e)
    if(inherits(scpred,"error")) { log_msg("GEO_PROJECTION_FAILED",alg,co,conditionMessage(scpred)); final_projected[[paste(alg,co)]]<-data.frame() ; next }
    final_projected[[paste(alg,co)]]<-data.frame(cohort=co,patient_id=dd$patient_id,sample_id=dd$sample_id,algorithm=alg,config_id=cf_id,OS_time=dd$OS_time,OS_event=dd$OS_event,time_unit_used=dd$time_unit_used,risk_score=scpred,score_source="TCGA_FINAL_MODEL_GEO_COHORTWISE_UNSUPERVISED_ZSCORE",stringsAsFactors=FALSE)
    projection_qc[[paste(alg,co)]]<-data.frame(algorithm=alg,cohort=co,n=nrow(dd),n_unique_scores=length(unique(signif(scpred,12))),score_mean=mean(scpred),score_sd=stats::sd(scpred),score_min=min(scpred),score_max=max(scpred),score_iqr=IQR(scpred),pct_identical=mean(duplicated(signif(scpred,12))),zero_sd_genes=sum(sc$zero_sd),risk_orientation_sign=bundle$risk_orientation_sign,mean_to_tcga_full_sd_ratio=stats::sd(scpred)/stats::sd(fullrisk),external_cindex=cindex(dd$OS_time,dd$OS_event,scpred),stringsAsFactors=FALSE)
  }
  risk_qc[[alg]]<-data.frame(algorithm=alg,cohort="TCGA_LUAD",n=nrow(tcga),n_unique_scores=length(unique(signif(fullrisk,12))),score_mean=mean(fullrisk),score_sd=stats::sd(fullrisk),score_min=min(fullrisk),score_max=max(fullrisk),score_iqr=IQR(fullrisk),pct_identical=mean(duplicated(signif(fullrisk,12))),zero_sd_genes=sum(zz$zero_sd),risk_orientation_sign=bundle$risk_orientation_sign,mean_to_tcga_full_sd_ratio=1,external_cindex=cindex(tcga$OS_time,tcga$OS_event,fullrisk),stringsAsFactors=FALSE)
}

# Re-predict with full-fit models; each external cohort is scaled only using its unlabeled expression values.
all_pred<-list();cindex_records<-list();tcga_cv_records<-list()
selected_cv_pred<-list()
for(alg in algorithms) {
  cf_id<-selected$selected_config[selected$algorithm==alg]
  selected_cv_pred[[alg]]<-cvpred[cvpred$algorithm==alg&cvpred$config_id==cf_id,,drop=FALSE]
  selected_cv_pred[[alg]]<-selected_cv_pred[[alg]][match(tcga$patient_id,selected_cv_pred[[alg]]$patient_id),,drop=FALSE]
  tcga_cv_records[[alg]]<-data.frame(algorithm=alg,TCGA_CV_mean_fold_cindex=selected$selected_cv_mean[selected$algorithm==alg],TCGA_CV_pooled_oof_cindex=cindex(tcga$OS_time,tcga$OS_event,selected_cv_pred[[alg]]$risk_score),selected_config=cf_id,stringsAsFactors=FALSE)
  z<-selected_cv_pred[[alg]]; cindex_records[[paste(alg,"TCGA_CV")]]<-data.frame(algorithm=alg,cohort="TCGA_LUAD",cindex_type="3FOLD_HELDOUT",n=nrow(z),events=sum(z$OS_event==1),C_index=cindex(z$OS_time,z$OS_event,z$risk_score),stringsAsFactors=FALSE)
  p0<-final_tcga_fit_pred[[alg]]; cindex_records[[paste(alg,"TCGA_APP")]]<-data.frame(algorithm=alg,cohort="TCGA_LUAD_APPARENT",cindex_type="FULL_FIT_APPARENT_TEMPLATE",n=nrow(p0),events=sum(p0$OS_event==1),C_index=cindex(p0$OS_time,p0$OS_event,p0$risk_score),stringsAsFactors=FALSE)
  all_pred[[paste(alg,"TCGA")]]<-transform(z,score_source="TCGA_3FOLD_HELDOUT_SELECTED_CONFIGURATION",selected_config=cf_id)
  all_pred[[paste(alg,"TCGA_FULL")]]<-transform(p0,score_source="TCGA_FULL_FIT_APPARENT_FOR_TEMPLATE_CINDEX",selected_config=cf_id)
  for(co in setdiff(cohorts,"TCGA_LUAD")) {
    pr<-final_projected[[paste(alg,co)]]
    if(!is.null(pr)&&nrow(pr)) { all_pred[[paste(alg,co)]]<-transform(pr,selected_config=cf_id); cindex_records[[paste(alg,co)]]<-data.frame(algorithm=alg,cohort=co,cindex_type="EXTERNAL_FIXED_TCGA_MODEL",n=nrow(pr),events=sum(pr$OS_event==1),C_index=cindex(pr$OS_time,pr$OS_event,pr$risk_score),stringsAsFactors=FALSE) }
  }
}
pred_out<-do.call(rbind,lapply(all_pred,function(d){
  cfgcol<-if("selected_config"%in%names(d))as.character(d$selected_config) else as.character(d$config_id)
  data.frame(cohort=as.character(d$cohort),patient_id=as.character(d$patient_id),sample_id=as.character(d$sample_id),algorithm=as.character(d$algorithm),config_id=cfgcol,OS_time=as.numeric(d$OS_time),OS_event=as.integer(d$OS_event),time_unit_used=if("time_unit_used"%in%names(d))as.character(d$time_unit_used) else NA_character_,risk_score=as.numeric(d$risk_score),score_source=as.character(d$score_source),stringsAsFactors=FALSE)
}));write_tab(pred_out,file.path(out,"05_COHORT_PREDICTIONS","TEN_COHORT_PATIENT_PREDICTIONS.tsv.gz"),gz=TRUE)
write_tab(do.call(rbind,risk_qc),file.path(out,"05_COHORT_PREDICTIONS","RISK_SCORE_DISTRIBUTION_QC.tsv"))
write_tab(do.call(rbind,projection_qc),file.path(out,"05_COHORT_PREDICTIONS","EXTERNAL_PROJECTION_QC.tsv"))
cindex_long<-do.call(rbind,cindex_records);write_tab(cindex_long,file.path(out,"06_PERFORMANCE","CINDEX_LONG.tsv"))

# Cohort-level table preserves the template's apparent TCGA C-index and also reports an OOF-corrected comparator.
wide_rows<-lapply(algorithms,function(alg){z<-cindex_long[cindex_long$algorithm==alg,,drop=FALSE];getv<-function(co,type=NULL){w<-if(is.null(type))z[z$cohort==co,,drop=FALSE] else z[z$cohort==co&z$cindex_type==type,,drop=FALSE];if(nrow(w))w$C_index[1] else NA_real_};row<-data.frame(algorithm=alg,stringsAsFactors=FALSE);row$TCGA_LUAD<-getv("TCGA_LUAD","3FOLD_HELDOUT");row$TCGA_LUAD_APPARENT<-getv("TCGA_LUAD_APPARENT","FULL_FIT_APPARENT_TEMPLATE");for(co in setdiff(cohorts,"TCGA_LUAD"))row[[co]]<-getv(co);geo<-as.numeric(unlist(row[1,setdiff(cohorts,"TCGA_LUAD")],use.names=FALSE));six<-as.numeric(unlist(row[1,c("GSE30219","GSE31210","GSE37745","GSE42127","GSE68465","GSE72094")],use.names=FALSE));template10<-c(row$TCGA_LUAD_APPARENT,geo);cv10<-c(row$TCGA_LUAD,geo);row$mean_10_cohort_template_apparent_TCGA<-if(all(is.finite(template10)))mean(template10) else NA_real_;row$n_template_cohorts_scored<-sum(is.finite(template10));row$mean_10_cohort_CV_adjusted_TCGA<-if(all(is.finite(cv10)))mean(cv10) else NA_real_;row$n_CV_adjusted_cohorts_scored<-sum(is.finite(cv10));row$mean_6_confirmed_unit_GEO<-if(all(is.finite(six)))mean(six) else NA_real_;row$n_confirmed_GEO_scored<-sum(is.finite(six));row$TCGA_CV_mean_fold<-selected$selected_cv_mean[selected$algorithm==alg];row})
cindex_wide<-do.call(rbind,wide_rows);write_tab(cindex_wide,file.path(out,"06_PERFORMANCE","TEN_COHORT_CINDEX_MATRIX.tsv"))
template_rank<-cindex_wide[order(-cindex_wide$mean_10_cohort_template_apparent_TCGA),,drop=FALSE];template_rank$template_rank<-seq_len(nrow(template_rank))
cv_rank<-cindex_wide[order(-cindex_wide$TCGA_CV_mean_fold),,drop=FALSE];cv_rank$TCGA_CV_rank<-seq_len(nrow(cv_rank))
ranking<-merge(template_rank[,c("algorithm","template_rank","mean_10_cohort_template_apparent_TCGA","n_template_cohorts_scored","mean_10_cohort_CV_adjusted_TCGA","mean_6_confirmed_unit_GEO")],cv_rank[,c("algorithm","TCGA_CV_rank","TCGA_CV_mean_fold")],by="algorithm",sort=FALSE)
ranking<-ranking[order(ranking$template_rank),,drop=FALSE]
write_tab(ranking,file.path(out,"06_PERFORMANCE","MEAN_CINDEX_RANKING.tsv"))
write_tab(ranking,file.path(out,"06_PERFORMANCE","TCGA_CV_VS_TEMPLATE_RANKING.tsv"))
geo_confirmed<-c("GSE30219","GSE31210","GSE37745","GSE42127","GSE68465","GSE72094")
write_tab(cindex_wide[,c("algorithm",geo_confirmed,"mean_6_confirmed_unit_GEO","n_confirmed_GEO_scored")],file.path(out,"06_PERFORMANCE","SIX_GEO_CONFIRMED_CINDEX.tsv"))
write_tab(do.call(rbind,tcga_cv_records),file.path(out,"06_PERFORMANCE","TCGA_CV_ONLY_ALGORITHM_RANKING.tsv"))

# Horizon support counts only; no time-dependent AUC is fitted in this stage.
auc_rows<-list(); horizons<-c(365,1095,1825)
for(co in cohorts) {
  d<-all_data[all_data$cohort==co,,drop=FALSE];known<-all(d$time_unit_used=="DAYS")
  for(h in horizons) {
    cases<-if(known)sum(d$OS_event==1&d$OS_time<=h) else NA_integer_
    controls<-if(known)sum(d$OS_time>h) else NA_integer_
    cens_early<-if(known)sum(d$OS_event==0&d$OS_time<=h) else NA_integer_
    auc_rows[[length(auc_rows)+1L]]<-data.frame(cohort=co,horizon_days=h,horizon_years=h/365,time_unit_confirmed=known,n_patients=nrow(d),cases_by_horizon=cases,event_free_past_horizon_controls=controls,censored_before_horizon_excluded=cens_early,evaluable_case_control_n=if(known)cases+controls else NA_integer_,feasibility_status=if(known)"COUNTS_ONLY_NOT_AUC" else "NOT_EVALUATED_TIME_UNIT_UNRESOLVED",stringsAsFactors=FALSE)
  }
}
write_tab(do.call(rbind,auc_rows),file.path(out,"06_PERFORMANCE","TIME_DEPENDENT_AUC_FEASIBILITY.tsv"))
write_tab(cv_config,file.path(out,"03_CV","TCGA_CV_MODEL_COMPARISON.tsv"))
cat("Completed selected algorithm fits:",paste(algorithms,collapse=", "),"\n")
print(cindex_wide,row.names=FALSE)
print(ranking,row.names=FALSE)
log_msg("ALL_MODEL_RUNS_COMPLETED","cv_fit_attempts",nrow(cvrows),"completed",sum(cvrows$status=="COMPLETE"),"failed",sum(cvrows$status!="COMPLETE"))
