options(stringsAsFactors=FALSE)
options(Seurat.object.assay.version="v3",scipen=100)
try(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8"),silent=TRUE)
root <- "external_data/KPY_FIG1B_ALL_PATIENT_CNV_PYINFERCNV_20261113T064943Z"
task_lib <- "external_data/KPY_FIG1B_COTTRAZM_CNV_20261021T135230Z"
fig1a_lib <- "external_data/KPY_FIG1A_20261021T114059Z"
.libPaths(c(task_lib,fig1a_lib,.libPaths()))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Cottrazm))
Sys.setenv(RETICULATE_CONDA="external_data/ANACONDA/Scripts/conda.exe")

# Cottrazm STPreProcess also emits QC plots that are not inputs to STModiCluster.
# For an isolated sample where only those plotting calls fail on missing QC
# values, rebuild the exact Seurat count/image object and Mito.percent metadata,
# then continue with the unchanged official STModiCluster method.
preprocess_core_no_qc_plots <- function(InDir, Sample) {
  x <- try(Seurat::Read10X(data.dir=paste0(InDir,"filtered_feature_bc_matrix")),silent=TRUE)
  if(inherits(x,"try-error")) x <- Seurat::Read10X_h5(filename=paste0(InDir,"filtered_feature_bc_matrix.h5"))
  obj <- Seurat::CreateSeuratObject(counts=x,project=Sample,min.spots=0,assay="Spatial")
  img <- Seurat::Read10X_Image(image.dir=paste0(InDir,"spatial"))
  Seurat::DefaultAssay(img) <- "Spatial"
  img <- img[colnames(obj)]
  obj[["image"]] <- img
  obj[["Mito.percent"]] <- Seurat::PercentageFeatureSet(obj,pattern="^MT-")
  obj
}
manifest <- read.delim(file.path(root,"01_INPUTS/FROZEN/eligible_sample_manifest.tsv"),check.names=FALSE,colClasses="character")
manifest$n_raw_spots <- as.integer(manifest$n_raw_spots)
manifest$n_region_eligible_spots <- as.integer(manifest$n_region_eligible_spots)
prev_root <- "external_data/KPY_FIG1B_COTTRAZM_CNV_20261021T135230Z"
r4_root <- "external_data/KPY_FIG1_NATURE_R4_20261111T133204Z"
existing <- c(
 GSM8427440=file.path(prev_root,"03_objects/GSM8427440_TumorST_CNV_scored.rds"),
 GSM8427430=file.path(r4_root,"07_CNV_RUNS/GSM8427430/03_objects/GSM8427430_TumorST_CNV_scored.rds"),
 GSM8427434=file.path(r4_root,"07_CNV_RUNS/GSM8427434/03_objects/GSM8427434_TumorST_CNV_scored.rds")
)
log_path <- file.path(root,"06_LOGS/reference_cluster_preparation_retry4.log")
sink(log_path,split=TRUE)
cat("UTC_START=",format(Sys.time(),tz="UTC",usetz=TRUE),"\n",sep="")
cat("R=",R.version.string,"; Cottrazm=",as.character(utils::packageVersion("Cottrazm")),"; Seurat=",as.character(utils::packageVersion("Seurat")),"\n",sep="")
cat("Cottrazm NormalScore reference only; no R STCNV/HMM is run for missing samples.\n")
regions <- read.delim(gzfile(file.path(root,"01_INPUTS/FROZEN/FIG1E_ALL_SPOT_REGIONS.tsv.gz"),"rt"),check.names=FALSE,stringsAsFactors=FALSE)
sample_target <- Sys.getenv("FIG1B_SAMPLE_ID", "")
if(nzchar(sample_target)) manifest <- manifest[manifest$sample_id==sample_target,,drop=FALSE]
status_rows <- list()
for(i in seq_len(nrow(manifest))){
 sid <- manifest$sample_id[i]
 patient <- manifest$patient_id[i]
 expected_n <- manifest$n_raw_spots[i]
 expected_region_n <- manifest$n_region_eligible_spots[i]
 out_ref <- file.path(root,"02_REFERENCE_CLUSTERS",paste0(sid,"_reference.tsv.gz"))
 out_sum <- file.path(root,"02_REFERENCE_CLUSTERS",paste0(sid,"_cluster_summary.tsv"))
 cat("\nSAMPLE_START=",sid," patient=",patient," raw_spots=",expected_n," region_eligible=",expected_region_n," UTC=",format(Sys.time(),tz="UTC",usetz=TRUE),"\n",sep="")
 if(file.exists(out_ref) && file.exists(out_sum)){
   old <- read.delim(gzfile(out_ref,"rt"),check.names=FALSE,stringsAsFactors=FALSE)
   ref_cluster <- unique(old$selected_reference_cluster)
   ref_n <- sum(old$reference_group=="reference")
   status_rows[[length(status_rows)+1]] <- data.frame(sample_id=sid,patient_id=patient,n_raw_spots=expected_n,n_region_eligible_spots=expected_region_n,status="REUSED_EXISTING_TASK_CHECKPOINT",reference_cluster=ref_cluster,reference_spots=ref_n,source="task_checkpoint",elapsed_sec=NA_real_,error=NA_character_,stringsAsFactors=FALSE)
   cat("STATUS=REUSED_EXISTING_TASK_CHECKPOINT reference_cluster=",ref_cluster," reference_spots=",ref_n,"\n",sep="")
   next
 }
 t0 <- Sys.time()
 tryCatch({
   source <- NA_character_
   preprocess_fallback <- FALSE
   if(sid %in% names(existing) && file.exists(existing[[sid]])){
     obj <- readRDS(existing[[sid]])
     meta <- obj@meta.data
     source <- paste0("frozen_Cottrazm_scored_RDS:",existing[[sid]])
   } else {
     stage <- file.path(root,"01_INPUTS/RAW_STAGING",sid)
     in_dir <- paste0(normalizePath(stage,winslash="/",mustWork=TRUE),"/")
     out_dir0 <- file.path(root,"02_REFERENCE_CLUSTERS",sid)
     dir.create(out_dir0,recursive=TRUE,showWarnings=FALSE)
     out_dir <- paste0(normalizePath(out_dir0,winslash="/",mustWork=TRUE),"/")
     obj <- tryCatch(Cottrazm::STPreProcess(InDir=in_dir,Sample=sid,OutDir=out_dir),error=function(e){
       preprocess_fallback <<- TRUE
       cat("STPreProcess_failed; retrying count/image object creation without unused QC plots. Original error: ",conditionMessage(e),"\n",sep="")
       preprocess_core_no_qc_plots(InDir=in_dir,Sample=sid)
     })
     if(ncol(obj@assays$Spatial@counts)!=expected_n) stop("Cottrazm preprocessing spot count differs from raw 10x roster")
     obj <- Cottrazm::STModiCluster(InDir=in_dir,Sample=sid,OutDir=out_dir,TumorST=obj,res=1.5)
     meta <- obj@meta.data
     source <- if(preprocess_fallback) "Cottrazm_STPreProcess_core_fallback_skipping_failed_unused_QC_plots_plus_official_STModiCluster_res1.5; STCNV/HMM not run" else "Cottrazm_STPreProcess_plus_STModiCluster_res1.5; STCNV/HMM not run"
   }
   if(!all(c("NormalScore","seurat_clusters") %in% colnames(meta))) stop("NormalScore or seurat_clusters missing")
   if(nrow(meta)!=expected_n || anyDuplicated(rownames(meta))) stop("reference metadata row count/IDs invalid")
   cluster <- as.character(meta$seurat_clusters)
   cluster_levels <- if(is.factor(meta$seurat_clusters)) levels(meta$seurat_clusters) else unique(cluster)
   means <- vapply(cluster_levels,function(z)mean(as.numeric(meta$NormalScore[cluster==z]),na.rm=TRUE),numeric(1))
   if(any(!is.finite(means))) stop("non-finite cluster mean NormalScore")
   ref_cluster <- cluster_levels[order(means,decreasing=TRUE)[1]]
   barcodes_path <- file.path(root,"01_INPUTS/RAW_STAGING",sid,"filtered_feature_bc_matrix","barcodes.tsv.gz")
   raw_barcodes <- read.delim(gzfile(barcodes_path),header=FALSE,stringsAsFactors=FALSE)[[1]]
   if(anyDuplicated(raw_barcodes)||!setequal(raw_barcodes,rownames(meta))) stop("Cottrazm object barcodes do not exactly match raw 10x barcodes")
   meta <- meta[raw_barcodes,,drop=FALSE]
   reg <- regions[regions$sample_id==sid & toupper(as.character(regions$region_eligible))=="TRUE",,drop=FALSE]
   if(nrow(reg)!=expected_region_n||anyDuplicated(reg$spot_barcode)||!all(reg$spot_barcode %in% raw_barcodes)) stop("frozen eligible region roster does not match raw 10x barcodes")
   out <- data.frame(sample_id=sid,patient_id=patient,spot_barcode=raw_barcodes,seurat_cluster=as.character(meta$seurat_clusters),NormalScore=as.numeric(meta$NormalScore),reference_group=ifelse(as.character(meta$seurat_clusters)==ref_cluster,"reference","observation"),selected_reference_cluster=ref_cluster,stringsAsFactors=FALSE)
   gz <- gzfile(out_ref,"wt")
   write.table(out,gz,sep="\t",quote=FALSE,row.names=FALSE,col.names=TRUE)
   close(gz)
   sm <- data.frame(sample_id=sid,patient_id=patient,cluster=cluster_levels,n_spots=as.integer(vapply(cluster_levels,function(z)sum(cluster==z),integer(1))),mean_NormalScore=as.numeric(means),median_NormalScore=as.numeric(vapply(cluster_levels,function(z)median(as.numeric(meta$NormalScore[cluster==z]),na.rm=TRUE),numeric(1))),selected_reference=cluster_levels==ref_cluster,stringsAsFactors=FALSE)
   write.table(sm,out_sum,sep="\t",quote=FALSE,row.names=FALSE)
   ref_n <- sum(cluster==ref_cluster)
   rm(obj,meta,out,sm)
   gc(verbose=FALSE)
   elapsed <- as.numeric(difftime(Sys.time(),t0,units="secs"))
   cat("STATUS=SUCCESS reference_cluster=",ref_cluster," reference_spots=",ref_n," source=",source," elapsed_sec=",elapsed,"\n",sep="")
   status_rows[[length(status_rows)+1]] <- data.frame(sample_id=sid,patient_id=patient,n_raw_spots=expected_n,n_region_eligible_spots=expected_region_n,status="SUCCESS",reference_cluster=ref_cluster,reference_spots=ref_n,source=source,elapsed_sec=elapsed,error=NA_character_,stringsAsFactors=FALSE)
 },error=function(e){
   err <- conditionMessage(e)
   cat("STATUS=FAILED error=",err,"\n",sep="")
   call_stack <- vapply(sys.calls(),function(x)paste(deparse(x),collapse=" "),character(1))
   cat("ERROR_CALL_STACK_BEGIN\n",paste(call_stack,collapse="\n"),"\nERROR_CALL_STACK_END\n",sep="")
   status_rows[[length(status_rows)+1]] <<- data.frame(sample_id=sid,patient_id=patient,n_raw_spots=expected_n,n_region_eligible_spots=expected_region_n,status="FAILED",reference_cluster=NA_character_,reference_spots=NA_integer_,source=NA_character_,elapsed_sec=as.numeric(difftime(Sys.time(),t0,units="secs")),error=err,stringsAsFactors=FALSE)
   try(rm(obj,meta),silent=TRUE)
   gc(verbose=FALSE)
 })
}
status <- do.call(rbind,status_rows)
status_suffix <- if(nzchar(sample_target)) paste0("_",sample_target,"_retry4") else "_retry4"
write.table(status,file.path(root,paste0("02_REFERENCE_CLUSTERS/REFERENCE_CLUSTER_STATUS",status_suffix,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
cat("\nUTC_END=",format(Sys.time(),tz="UTC",usetz=TRUE),"\n",sep="")
print(status)
sink()

