# KPY FIG5-D1 TIDE/TIL module: frozen-risk cohort immune landscape.
# Writes are restricted to 02_TIDE_TIL plus this script; no refit, risk rethresholding, or outcome use.

options(stringsAsFactors = FALSE, scipen = 999)
task_r_lib <- "external_data/KPY_FIG5_D1_20261103T154953Z"
if (dir.exists(task_r_lib)) .libPaths(c(task_r_lib, .libPaths()))
project_root <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
out_root <- file.path(project_root, "02_TIDE_TIL")
roster_path <- file.path(project_root, "01_FROZEN_RISK", "TCGA_RSF_RISK_504.tsv")
mapping_path <- file.path(project_root, "01_FROZEN_RISK", "EXPRESSION_SAMPLE_MAPPING.tsv")
expression_path <- "external_data/KPY_FIG5_D1_SCRATCH_20261103T154953Z/PATIENT_DETERMINISTIC_LOG2TPM.parquet"
til_source_path <- "external_data/KPY_FIG5_D1_SCRATCH_20261103T154953Z/TILMap_TableS1.xlsx"

qa_dir <- file.path(out_root, "QA")
input_dir <- file.path(out_root, "INPUT_AUDIT")
tide_dir <- file.path(out_root, "TIDE")
tide_ref_dir <- file.path(tide_dir, "reference")
tide_pkg_dir <- file.path(tide_ref_dir, "tidepy")
tide_data_dir <- file.path(tide_pkg_dir, "data")
til_dir <- file.path(out_root, "TIL")
fig_dir <- file.path(out_root, "FIG5A")
for (d in c(out_root, qa_dir, input_dir, tide_dir, tide_ref_dir, tide_pkg_dir, tide_data_dir, til_dir, fig_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

sink(file.path(qa_dir, "RUN_LOG.txt"), split = TRUE)
cat("KPY FIG5-D1 TIDE/TIL\nStarted:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
required_pkgs <- c("reticulate", "readxl", "ggplot2", "patchwork")
pkg_ok <- vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
write.table(data.frame(package = required_pkgs, installed = pkg_ok),
            file.path(qa_dir, "R_PACKAGE_AVAILABILITY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (any(!pkg_ok)) stop("Required R package missing: ", paste(required_pkgs[!pkg_ok], collapse = ", "))
if (!all(file.exists(c(roster_path, mapping_path, expression_path, til_source_path))))
  stop("Frozen roster, exact-sample mapping, parquet expression, or GDC Table S1 is missing.")

roster <- read.delim(roster_path, check.names = FALSE)
mapping <- read.delim(mapping_path, check.names = FALSE)
stopifnot(all(c("patient_id", "sample_id", "risk_group") %in% names(roster)))
stopifnot(all(c("patient_id", "sample_id", "sample_barcode", "aliquot_barcode", "file_uuid",
                "exact_frozen_sample_match") %in% names(mapping)))
if (nrow(roster) != 504L || anyDuplicated(roster$patient_id) || anyDuplicated(roster$sample_id) ||
    any(!roster$risk_group %in% c("High risk", "Low risk"))) stop("Frozen roster integrity check failed.")
if (nrow(mapping) != 504L || anyDuplicated(mapping$patient_id) || anyDuplicated(mapping$sample_id) ||
    !all(as.logical(mapping$exact_frozen_sample_match))) stop("Mapping is not 504/504 exact and unique.")
pair_key <- paste(roster$patient_id, roster$sample_id, sep = "\r")
map_key <- paste(mapping$patient_id, mapping$sample_id, sep = "\r")
if (!setequal(pair_key, map_key)) stop("Mapping patient_id/sample_id pairs differ from frozen roster.")
cat("Frozen patients=", nrow(roster), "; High=", sum(roster$risk_group == "High risk"),
    "; Low=", sum(roster$risk_group == "Low risk"), "; exact mapping=504/504\n", sep = "")

read_parquet_r <- function(path) {
  Sys.setenv(RETICULATE_PYTHON = "external_data/ANACONDA/python.exe")
  if (requireNamespace("arrow", quietly = TRUE))
    return(as.data.frame(arrow::read_parquet(path, as_data_frame = TRUE), check.names = FALSE))
  if (!reticulate::py_module_available("pandas") || !reticulate::py_module_available("pyarrow"))
    stop("Parquet read requires R arrow or Python pandas+pyarrow.")
  pd <- reticulate::import("pandas", convert = FALSE)
  as.data.frame(reticulate::py_to_r(pd$read_parquet(path)), check.names = FALSE)
}
expr_df <- read_parquet_r(expression_path)
if (!"patient_id" %in% names(expr_df) || nrow(expr_df) != 517L ||
    anyDuplicated(expr_df$patient_id)) stop("Expected 517 unique patient rows with patient_id.")
gene_cols <- setdiff(names(expr_df), "patient_id")
if (length(gene_cols) != 19936L || anyDuplicated(toupper(gene_cols)) ||
    !all(vapply(expr_df[gene_cols], is.numeric, logical(1)))) stop("Expected 19,936 unique numeric gene-symbol columns.")
row_index <- match(roster$patient_id, expr_df$patient_id)
if (anyNA(row_index)) stop("One or more frozen patients absent from exact-sample parquet.")
expr_subset <- expr_df[row_index, , drop = FALSE]
if (!identical(as.character(expr_subset$patient_id), as.character(roster$patient_id)))
  stop("Expression order does not match frozen roster.")
log2_tpm <- as.matrix(expr_subset[, gene_cols, drop = FALSE])
storage.mode(log2_tpm) <- "double"
if (any(!is.finite(log2_tpm)) || any(log2_tpm < 0)) stop("Invalid source log2(TPM+1).")
tpm <- t(2^log2_tpm - 1)
if (any(!is.finite(tpm)) || any(tpm < 0)) stop("Invalid restored TPM.")
rownames(tpm) <- gene_cols
colnames(tpm) <- roster$patient_id

sample_audit <- merge(roster[, c("patient_id", "sample_id", "risk_group")],
  mapping[, c("patient_id", "sample_id", "sample_barcode", "aliquot_barcode", "file_uuid",
              "exact_frozen_sample_match")], by = c("patient_id", "sample_id"), all.x = TRUE, sort = FALSE)
sample_audit <- sample_audit[match(roster$patient_id, sample_audit$patient_id), ]
sample_audit$expression_row_present <- TRUE
sample_audit$expression_source <- expression_path
sample_audit$gene_columns <- length(gene_cols)
write.table(sample_audit, file.path(input_dir, "EXACT_SAMPLE_EXPRESSION_MAPPING_AUDIT.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
input_qa <- data.frame(
  check = c("Frozen roster patients", "Exact patient_id+sample_id mappings", "Parquet source patient rows",
            "Frozen patients used", "Protein-coding gene-symbol columns", "Extra parquet rows excluded"),
  n = c(nrow(roster), sum(!is.na(sample_audit$file_uuid)), nrow(expr_df), nrow(roster),
        length(gene_cols), nrow(expr_df) - nrow(roster)),
  detail = c("Frozen; unchanged", "Exact pair, not patient-only", "Before roster subset",
             "504 only", "Full transcriptome; no reduced model matrix", "Not in frozen roster"),
  stringsAsFactors = FALSE)
write.table(input_qa, file.path(input_dir, "EXACT_SAMPLE_INPUT_QA.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Parquet rows=", nrow(expr_df), "; genes=", length(gene_cols), "; selected=504; extras excluded=",
    nrow(expr_df)-nrow(roster), "\n", sep = "")
rm(expr_df, expr_subset, log2_tpm); gc()

blockers <- character()
tide_ok <- FALSE
til_ok <- FALSE
figure_ok <- FALSE
source_records <- data.frame(source=character(), commit_or_id=character(), url=character(),
                             local_file=character(), bytes=numeric(), md5=character(), stringsAsFactors=FALSE)
fetch_file <- function(url, dest) {
  if (!file.exists(dest) || is.na(file.info(dest)$size) || file.info(dest)$size == 0) {
    tmp <- paste0(dest, ".partial")
    if (file.exists(tmp)) unlink(tmp)
    status <- tryCatch(utils::download.file(url, tmp, mode="wb", quiet=TRUE, method="libcurl"),
                       error=function(e) structure(1L, error=conditionMessage(e)))
    if (!is.numeric(status) || as.integer(status) != 0L || !file.exists(tmp) || file.info(tmp)$size == 0) {
      msg <- if (!is.null(attr(status,"error"))) attr(status,"error") else paste("download status",status)
      if (file.exists(tmp)) unlink(tmp)
      stop("Pinned official file fetch failed: ", msg, " [", url, "]")
    }
    if (!file.rename(tmp,dest)) stop("Could not finalize source file: ",dest)
  }
  data.frame(bytes=unname(file.info(dest)$size),md5=unname(tools::md5sum(dest)),stringsAsFactors=FALSE)
}

# Pinned author-maintained TIDEpy package source plus its official bundled model/reference data.
tide_commit <- "594d483cc847fc17975c1bf2224fdf175f906f87"
src_names <- c("__init__.py","utils.py","model.py","pred.py")
tide_paths <- c(file.path(tide_pkg_dir,src_names), file.path(tide_data_dir,c("model.pkl","Gene_Ref.pkl")))
tide_urls <- c(paste0("https://raw.githubusercontent.com/jingxinfu/TIDEpy/",tide_commit,"/tidepy/",src_names),
               paste0("https://raw.githubusercontent.com/jingxinfu/TIDEpy/",tide_commit,"/tidepy/data/",c("model.pkl","Gene_Ref.pkl")))
tide_sources_ok <- TRUE
tryCatch({
  for (i in seq_along(tide_paths)) {
    m <- fetch_file(tide_urls[i],tide_paths[i])
    source_records <- rbind(source_records,data.frame(
      source=if(i<=length(src_names)) "Official TIDEpy source" else "Official TIDEpy bundled reference",
      commit_or_id=tide_commit,url=tide_urls[i],local_file=tide_paths[i],bytes=m$bytes,md5=m$md5,
      stringsAsFactors=FALSE))
  }
},error=function(e) {
  tide_sources_ok <<- FALSE
  blockers <<- c(blockers,paste0("TIDE_SOURCE_BLOCKED: ",conditionMessage(e)))
  cat("TIDE_SOURCE_BLOCKED:",conditionMessage(e),"\n")
})

if (tide_sources_ok) tryCatch({
  Sys.setenv(RETICULATE_PYTHON="external_data/ANACONDA/python.exe")
  sys <- reticulate::import("sys",convert=FALSE)
  sys$path$insert(0L,tide_ref_dir)
  tide_pred <- reticulate::import("tidepy.pred",convert=FALSE)
  tide_utils <- reticulate::import("tidepy.utils",convert=FALSE)
  pd <- reticulate::import("pandas",convert=FALSE)
  np <- reticulate::import("numpy",convert=FALSE)
  py_df_to_r <- function(x) {
    idx <- as.character(reticulate::py_to_r(x$index))
    z <- as.data.frame(reticulate::py_to_r(x),check.names=FALSE)
    if(length(idx)==nrow(z)) rownames(z)<-idx
    z
  }
  py_expression <- pd$DataFrame(np$array(tpm,dtype="float64"),index=rownames(tpm),columns=colnames(tpm))
  py_check <- py_expression$copy(deep=TRUE)
  py_mapped <- tide_utils$toEntrez(py_check)
  mapped_expr <- py_df_to_r(py_mapped)
  mapped_ids <- rownames(mapped_expr)
  if(length(mapped_ids)<1000L) stop("TIDEpy official Symbol->Entrez mapping returned <1,000 genes.")

  model_pickle <- pd$read_pickle(file.path(tide_data_dir,"model.pkl"))
  tide_model <- reticulate::py_get_item(model_pickle,"tide")
  sd_tbl <- py_df_to_r(reticulate::py_get_item(tide_model,"SD"))
  dys_tbl <- py_df_to_r(reticulate::py_get_item(tide_model,"Dysfunction"))
  exc_tbl <- py_df_to_r(reticulate::py_get_item(tide_model,"Exclusion"))
  if(!"MDSC" %in% names(exc_tbl))
    stop("Pinned official TIDEpy tide['Exclusion'] matrix has no MDSC signature column.")
  mdsc_all_weights <- as.numeric(exc_tbl[["MDSC"]])
  mdsc_mask <- is.finite(mdsc_all_weights) & mdsc_all_weights != 0
  mdsc_gene_ids <- rownames(exc_tbl)[mdsc_mask]
  mdsc_weights <- mdsc_all_weights[mdsc_mask]
  if(length(mdsc_gene_ids)==0L || length(mdsc_gene_ids)!=length(mdsc_weights) ||
     anyDuplicated(mdsc_gene_ids) || any(!is.finite(mdsc_weights)))
    stop("Could not verify the official TIDEpy MDSC signature index and weights.")
  mdsc_sig_table <- data.frame(Entrez_gene_id=mdsc_gene_ids,official_weight=mdsc_weights,
                               present_after_official_mapping=mdsc_gene_ids%in%mapped_ids,
                               stringsAsFactors=FALSE)
  write.table(mdsc_sig_table,file.path(tide_dir,"TIDE_MDSC_OFFICIAL_SIGNATURE.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  exclusion_sig_inventory <- data.frame(
    official_signature=names(exc_tbl),
    nonzero_weight_rows=vapply(names(exc_tbl),function(k) {
      w <- as.numeric(exc_tbl[[k]])
      sum(is.finite(w) & w != 0)
    },integer(1)),
    nonzero_rows_mapped=vapply(names(exc_tbl),function(k) {
      w <- as.numeric(exc_tbl[[k]])
      sum(is.finite(w) & w != 0 & rownames(exc_tbl)%in%mapped_ids)
    },integer(1)),stringsAsFactors=FALSE)
  write.table(exclusion_sig_inventory,file.path(tide_dir,"TIDE_OFFICIAL_EXCLUSION_SIGNATURES.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  model_audit <- data.frame(
    object=c("SD","Dysfunction","Exclusion","Exclusion:MDSC_signature_column"),
    rows=c(nrow(sd_tbl),nrow(dys_tbl),nrow(exc_tbl),length(mdsc_gene_ids)),
    columns=c(ncol(sd_tbl),ncol(dys_tbl),ncol(exc_tbl),1L),
    row_examples=c(paste(head(rownames(sd_tbl),4),collapse=";"),
                   paste(head(rownames(dys_tbl),4),collapse=";"),
                   paste(head(rownames(exc_tbl)[mdsc_mask],4),collapse=";"),
                   paste(head(mdsc_gene_ids,4),collapse=";")),
    column_names=c(paste(names(sd_tbl),collapse=";"),paste(names(dys_tbl),collapse=";"),
                   paste(names(exc_tbl),collapse=";"),"official nonzero MDSC signature weights"),stringsAsFactors=FALSE)
  write.table(model_audit,file.path(tide_dir,"TIDE_OFFICIAL_MODEL_STRUCTURE.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  nsclc_sd <- c("LUSC.RNASeq.norm_subtract","LUAD.RNASeq.norm_subtract")
  if(!all(nsclc_sd %in% rownames(sd_tbl))) stop("TIDEpy model lacks LUAD/LUSC NSCLC SD signatures.")
  ctl_ids <- c("925","926","3001","3002","5551")
  coverage <- data.frame(
    signature=c("Mapped full transcriptome","Dysfunction signature rows","Exclusion signature rows",
                "MDSC official Exclusion-family signature rows (nonzero weights)","NSCLC SD normalization rows","CTL flag genes"),
    available=c(length(mapped_ids),sum(rownames(dys_tbl)%in%mapped_ids),
                sum(rownames(exc_tbl)%in%mapped_ids),sum(mdsc_gene_ids%in%mapped_ids),
                sum(nsclc_sd%in%rownames(sd_tbl)),sum(ctl_ids%in%mapped_ids)),
    expected=c(length(gene_cols),nrow(dys_tbl),nrow(exc_tbl),length(mdsc_gene_ids),length(nsclc_sd),length(ctl_ids)),
    stringsAsFactors=FALSE)
  write.table(coverage,file.path(tide_dir,"TIDE_GENE_COVERAGE.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

  # Reuse a just-computed official TIDEpy result after downstream-only repairs, if roster-pair and score checks pass.
  tide_score_path <- file.path(tide_dir,"TIDE_PATIENT_SCORES.tsv.gz")
  tide_cache_used <- FALSE
  tide_raw <- NULL
  if(file.exists(tide_score_path)) {
    cached <- tryCatch(read.delim(gzfile(tide_score_path),check.names=FALSE),error=function(e)NULL)
    cache_fields <- c("patient_id","sample_id","risk_group","TIDE","Exclusion","MDSC","Dysfunction",
                      "CTL_flag","CTL","Responder_prediction_vthres0")
    if(!is.null(cached) && nrow(cached)==504L && all(cache_fields%in%names(cached)) &&
       !anyDuplicated(cached$patient_id) && setequal(cached$patient_id,roster$patient_id)) {
      cached <- cached[match(roster$patient_id,cached$patient_id),]
      if(identical(as.character(cached$sample_id),as.character(roster$sample_id)) &&
         identical(as.character(cached$risk_group),as.character(roster$risk_group)) &&
         all(vapply(cached[c("TIDE","Exclusion","MDSC","Dysfunction","CTL")],
                    function(x)all(is.finite(as.numeric(x))),logical(1)))) {
        tide_raw <- cached[,c("patient_id","TIDE","Exclusion","MDSC","Dysfunction",
                              "CTL_flag","CTL","Responder_prediction_vthres0"),drop=FALSE]
        tide_cache_used <- TRUE
      }
    }
  }
  if(!tide_cache_used) {
    # Original TIDEpy NSCLC entry point; force its native raw-expression normalization.
    tide_result_py <- tide_pred$TIDE(py_expression,cancer="NSCLC",pretreat=FALSE,vthres=0,force_normalize=TRUE)
    tide_result <- py_df_to_r(tide_result_py)
    needed <- c("TIDE","Dysfunction","Exclusion","MDSC","CTL.flag","CTL","Responder")
    if(!all(needed %in% names(tide_result))) stop("Unexpected official TIDEpy result columns: ",paste(names(tide_result),collapse=","))
    tide_raw <- data.frame(
      patient_id=rownames(tide_result),
      TIDE=as.numeric(tide_result[["TIDE"]]),
      Exclusion=as.numeric(tide_result[["Exclusion"]]),
      MDSC=as.numeric(tide_result[["MDSC"]]),
      Dysfunction=as.numeric(tide_result[["Dysfunction"]]),
      CTL_flag=as.logical(tide_result[["CTL.flag"]]),
      CTL=as.numeric(tide_result[["CTL"]]),
      Responder_prediction_vthres0=as.logical(tide_result[["Responder"]]),
      stringsAsFactors=FALSE)
  }
  if(nrow(tide_raw)!=504L || anyDuplicated(tide_raw$patient_id) ||
     !setequal(tide_raw$patient_id,roster$patient_id) ||
     any(!is.finite(as.numeric(tide_raw$TIDE))) || any(!is.finite(as.numeric(tide_raw$Dysfunction))) ||
     any(!is.finite(as.numeric(tide_raw$Exclusion))) || any(!is.finite(as.numeric(tide_raw$MDSC))))
    stop("TIDEpy scores (including official MDSC) are not 504 complete finite patient rows.")
  tide_raw <- tide_raw[match(roster$patient_id,tide_raw$patient_id),]
  tide_scores <- merge(roster,tide_raw,by="patient_id",all.x=TRUE,sort=FALSE)
  tide_scores <- tide_scores[match(roster$patient_id,tide_scores$patient_id),]
  write.table(tide_scores,gzfile(tide_score_path),
              sep="\t",quote=FALSE,row.names=FALSE)
  method <- data.frame(
    step=c("Input","Patient selection","TPM restoration","Official gene mapping",
           "Official normalization","Cancer path","TIDE score","T-cell exclusion output",
           "MDSC output","Dysfunction output","pretreat","vthres"),
    detail=c(expression_path,"Exact 504 frozen patient_id+sample_id profiles; deterministic primary-tumor selection",
             "TPM=2^(source log2(TPM+1))-1",
             "TIDEpy Gene_Ref.pkl; Symbol->Entrez; duplicate Entrez rows averaged by official toEntrez",
             "force_normalize=TRUE: log2(TPM+1), then gene-wise mean subtraction across the 504 cohort",
             "NSCLC SD = mean of LUSC.RNASeq.norm_subtract and LUAD.RNASeq.norm_subtract",
             "Official TIDEpy TIDE output; not substituted with a standalone biomarker score",
             "Official TIDEpy Exclusion field; label is T-cell exclusion; distinct from MDSC",
              "Official TIDEpy MDSC output from tide_pred's MDSC column; this is the MDSC-specific signature correlation from tide['Exclusion'], distinct from the aggregate Exclusion field",
             "Additional official TIDEpy output; excluded from the prespecified primary four-metric family",
             "FALSE; no prior ICB","0; response flag follows official TIDE<0 rule"),
    stringsAsFactors=FALSE)
  write.table(method,file.path(tide_dir,"TIDE_NORMALIZATION_AND_METHOD.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  mdsc_provenance <- data.frame(
    output_field="MDSC",
    official_source="TIDEpy pred.py TIDE() returns tide_pred MDSC; model.py tide_pred computes MDSC from the MDSC column of tide['Exclusion'] signature matrix",
    official_source_url=paste0("https://github.com/jingxinfu/TIDEpy/blob/",tide_commit,"/tidepy/pred.py"),
    signature_function_url=paste0("https://github.com/jingxinfu/TIDEpy/blob/",tide_commit,"/tidepy/model.py"),
    official_commit=tide_commit,
    model_file=file.path(tide_data_dir,"model.pkl"),
    model_file_md5=unname(tools::md5sum(file.path(tide_data_dir,"model.pkl"))),
    signature_rows=length(mdsc_gene_ids),signature_rows_mapped=sum(mdsc_gene_ids%in%mapped_ids),
    output_nonmissing=sum(is.finite(tide_scores$MDSC)),output_n=nrow(tide_scores),
    exclusion_distinction="Exclusion is the official T-cell exclusion output; MDSC is a separately reported MDSC-specific signature correlation. Both are returned by tide_pred and are not interchangeable.",
    stringsAsFactors=FALSE)
  write.table(mdsc_provenance,file.path(tide_dir,"TIDE_MDSC_OFFICIAL_SIGNATURE_PROVENANCE.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  tide_ok <- TRUE
  cat(if(tide_cache_used)"Reused verified prior official TIDEpy output; patients=" else "Official TIDEpy NSCLC run completed; patients=",
      nrow(tide_scores),"; mapped transcriptome genes=",length(mapped_ids),"\n",sep="")
},error=function(e) {
  blockers <<- c(blockers,paste0("TIDE_EXECUTION_BLOCKED: ",conditionMessage(e)))
  cat("TIDE_EXECUTION_BLOCKED:",conditionMessage(e),"\n")
})

# Read official GDC supplementary Table S1, retaining its image-derived metric and no outcomes.
tryCatch({
  sheets <- readxl::excel_sheets(til_source_path)
  tables <- list()
  col_rows <- list()
  for(sh in sheets) {
    x <- as.data.frame(readxl::read_excel(til_source_path,sheet=sh),check.names=FALSE)
    tables[[sh]] <- x
    for(j in seq_along(names(x))) col_rows[[length(col_rows)+1L]] <- data.frame(
      sheet=sh,column_order=j,column_name=names(x)[j],class=paste(class(x[[j]]),collapse=";"),
      non_missing_n=sum(!is.na(x[[j]])),
      examples=ifelse(names(x)[j]%in%c("OS","OS_time"),"NOT_USED_OUTCOME_FIELD",
        paste(head(na.omit(as.character(x[[j]])),3),collapse=" | ")),stringsAsFactors=FALSE)
  }
  col_inventory <- do.call(rbind,col_rows)
  write.table(col_inventory,file.path(til_dir,"TILMAP_TABLES1_COLUMN_INVENTORY.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  if(length(tables)!=1L) stop("Expected the single GDC Table S1 worksheet.")
  tab <- tables[[1]]
  needed_cols <- c("ParticipantBarcode","Study","til_percentage","Number of TIL Patches","Slide",
                   "Global_Pattern","TIL_on_ink_artifact")
  if(!all(needed_cols%in%names(tab))) stop("Table S1 schema did not match the verified required columns.")
  luad <- tab[toupper(trimws(as.character(tab$Study)))=="LUAD",needed_cols,drop=FALSE]
  luad$patient_id <- substr(trimws(as.character(luad$ParticipantBarcode)),1,12)
  luad$til_percentage <- as.numeric(luad$til_percentage)
  luad$number_of_til_patches <- as.numeric(luad[["Number of TIL Patches"]])
  luad$slide_suffix <- sub(".*-","",as.character(luad$Slide))
  if(anyDuplicated(luad$patient_id)||any(!is.finite(luad$til_percentage))||
     any(!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$",luad$patient_id)))
    stop("LUAD table has duplicate/invalid participant IDs or missing TIL values.")
  if(any(luad$slide_suffix!="DX1")) stop("Non-DX1 LUAD rows present; no implicit slide selection allowed.")
  if(any(luad$til_percentage<0|luad$til_percentage>100)) stop("TIL percentage outside [0,100].")
  til_join <- merge(roster,luad,by="patient_id",all.x=TRUE,sort=FALSE)
  til_join <- til_join[match(roster$patient_id,til_join$patient_id),]
  til_join$tilmap_match <- is.finite(til_join$til_percentage)
  til_values <- til_join[,c("cohort","patient_id","sample_id","risk_group","til_percentage",
                            "number_of_til_patches","Slide","Global_Pattern","TIL_on_ink_artifact","tilmap_match")]
  names(til_values)[names(til_values)=="til_percentage"] <- "Saltz_TIL_positive_patch_percent"
  write.table(til_values,gzfile(file.path(til_dir,"SALTZ_TILMAP_LUAD_FROZEN_PATIENTS.tsv.gz")),
              sep="\t",quote=FALSE,row.names=FALSE)
  match_n <- sum(til_join$tilmap_match)
  match_table <- data.frame(
    item=c("GDC Table S1 all rows","GDC Table S1 LUAD rows","Unique LUAD participants",
           "LUAD with til_percentage","Frozen risk patients","Matched frozen patients",
           "Matched with metric","Unmatched frozen patients"),
    n=c(nrow(tab),nrow(luad),length(unique(luad$patient_id)),sum(is.finite(luad$til_percentage)),
        nrow(roster),sum(roster$patient_id%in%luad$patient_id),match_n,sum(!til_join$tilmap_match)),
    stringsAsFactors=FALSE)
  write.table(match_table,file.path(til_dir,"TILMAP_MATCH_COUNTS.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  til_summary <- data.frame(
    source_luad_n=nrow(luad),matched_risk_n=match_n,
    median_percent=median(luad$til_percentage),q1_percent=unname(quantile(luad$til_percentage,.25)),
    q3_percent=unname(quantile(luad$til_percentage,.75)),mean_percent=mean(luad$til_percentage),
    min_percent=min(luad$til_percentage),max_percent=max(luad$til_percentage),
    zero_percent_n=sum(luad$til_percentage==0),stringsAsFactors=FALSE)
  write.table(til_summary,file.path(til_dir,"TILMAP_LUAD_SOURCE_SUMMARY.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  til_meta <- data.frame(
    source="GDC official Manuscript Table S1; image TIL maps from Saltz et al.",
    gdc_file_uuid="08096f8f-7b56-495a-be45-62d5a56f2ee8",
    local_read_only_copy=til_source_path,
    gdc_publication_page="https://gdc.cancer.gov/about-data/publications/tilmap",
    paper_doi="10.1016/j.celrep.2018.03.086",
    bytes=file.info(til_source_path)$size,md5=unname(tools::md5sum(til_source_path)),
    sheet=sheets[1],metric_field="til_percentage",
    metric_definition="TIL-positive patches divided by all patches containing tissue, in percent",
    stringsAsFactors=FALSE)
  write.table(til_meta,file.path(til_dir,"TILMAP_SOURCE_PROVENANCE.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  source_records <- rbind(source_records,data.frame(
    source=til_meta$source,commit_or_id=til_meta$gdc_file_uuid,url=til_meta$gdc_publication_page,
    local_file=til_source_path,bytes=til_meta$bytes,md5=til_meta$md5,stringsAsFactors=FALSE))
  til_ok <- TRUE
  cat("TIL Table S1: all rows=",nrow(tab),"; LUAD=",nrow(luad),
      "; matched frozen patients=",match_n,"/504; metric=til_percentage (%).\n",sep="")
},error=function(e) {
  blockers <<- c(blockers,paste0("TIL_EXECUTION_BLOCKED: ",conditionMessage(e)))
  cat("TIL_EXECUTION_BLOCKED:",conditionMessage(e),"\n")
})

# Patient-level High/Low risk-group comparisons. The primary multiplicity family is exactly four metrics.
wilcox_log10_p <- function(x,y,w) {
  p <- as.numeric(w$p.value)
  if(is.finite(p) && p>0) return(log10(p))
  nx <- length(x); ny <- length(y); n <- nx+ny
  rr <- rank(c(x,y),ties.method="average")
  W <- as.numeric(w$statistic)
  z <- W - nx*ny/2
  z <- z - sign(z)*0.5
  tie_n <- as.numeric(table(rr))
  variance <- (nx*ny/12)*((n+1)-sum(tie_n^3-tie_n)/(n*(n-1)))
  if(!is.finite(variance) || variance<=0) return(0)
  (log(2)+stats::pnorm(-abs(z)/sqrt(variance),log.p=TRUE))/log(10)
}
bh_log10 <- function(log10p) {
  m <- length(log10p)
  ord <- order(log10p)
  sorted <- log10p[ord] + log(m/seq_len(m),base=10)
  adj_sorted <- rev(cummin(rev(sorted)))
  out <- numeric(m)
  out[ord] <- pmin(adj_sorted,0)
  out
}
format_log10_probability <- function(log10p) {
  if(!is.finite(log10p)) return(NA_character_)
  if(log10p < -308) return("<1e-308; numeric probability underflow, see log10 field")
  format(10^log10p,scientific=TRUE,digits=4,trim=TRUE)
}
long_list <- list()
if(tide_ok) for(m in c("TIDE","Exclusion","MDSC","Dysfunction"))
  long_list[[m]] <- data.frame(patient_id=roster$patient_id,risk_group=roster$risk_group,
                               metric_id=m,value=as.numeric(tide_scores[[m]]),stringsAsFactors=FALSE)
if(til_ok) long_list[["Saltz TIL"]] <- data.frame(
  patient_id=til_join$patient_id,risk_group=til_join$risk_group,
  metric_id="TIL_PERCENT",value=as.numeric(til_join$til_percentage),
  stringsAsFactors=FALSE)
if(length(long_list)) {
  plot_data <- do.call(rbind,long_list)
  plot_data <- plot_data[is.finite(plot_data$value),]
  levels_group <- c("Low risk","High risk")
  primary_metrics <- c("TIDE","Exclusion","MDSC","TIL_PERCENT")
  additional_metrics <- "Dysfunction"
  metric_order <- c(primary_metrics,additional_metrics)
  metric_order <- metric_order[metric_order%in%unique(plot_data$metric_id)]
  metric_labels <- c(TIDE="TIDE",Exclusion="T-cell exclusion (official TIDE Exclusion)",
    MDSC="MDSC (official TIDE signature)",TIL_PERCENT="Saltz image-derived TIL-positive patch percentage",
    Dysfunction="Dysfunction (additional official TIDE output)")
  plot_data$metric <- unname(metric_labels[plot_data$metric_id])
  plot_data$analysis_family <- ifelse(plot_data$metric_id%in%primary_metrics,"PRIMARY_FOUR","ADDITIONAL_ONLY")
  plot_data$risk_group <- factor(plot_data$risk_group,levels=levels_group)
  plot_data$metric_id <- factor(plot_data$metric_id,levels=metric_order)
  plot_data$metric <- factor(plot_data$metric,levels=unname(metric_labels[metric_order]))
  stat_list <- list(); summary_list <- list()
  for(mid in metric_order) {
    m <- unname(metric_labels[mid])
    d <- plot_data[plot_data$metric_id==mid,]
    h <- d$value[d$risk_group=="High risk"]; l <- d$value[d$risk_group=="Low risk"]
    w <- if(length(h)&&length(l)) stats::wilcox.test(h,l,alternative="two.sided",exact=FALSE) else NULL
    p_log10 <- if(!is.null(w))wilcox_log10_p(h,l,w)else NA_real_
    p_native <- if(!is.null(w))as.numeric(w$p.value)else NA_real_
    p_method <- if(is.null(w))NA_character_ else if(p_native>0)
      "stats::wilcox.test; two-sided; asymptotic" else
      "stats::wilcox.test; asymptotic log-tail recovery after numeric underflow"
    p_underflow_status <- if(!is.null(w) && p_native==0)"UNDERFLOW_RAW_STATS_WILCOX_TEST"else"FINITE_RAW_STATS_WILCOX_TEST"
    p_report <- if(!is.null(w) && p_native==0)
      paste0("UNDERFLOW_RAW; stable asymptotic log10P=",formatC(p_log10,format="f",digits=3)) else
      format_log10_probability(p_log10)
    stat_list[[mid]] <- data.frame(metric_id=mid,metric=m,
      source_field=if(mid%in%c("TIDE","Exclusion","MDSC","Dysfunction"))mid else "til_percentage",
      analysis_family=if(mid%in%primary_metrics)"PRIMARY_FOUR"else"ADDITIONAL_ONLY",
      high_n=length(h),high_median=if(length(h))median(h)else NA_real_,
      high_q1=if(length(h))unname(quantile(h,.25))else NA_real_,high_q3=if(length(h))unname(quantile(h,.75))else NA_real_,
      low_n=length(l),low_median=if(length(l))median(l)else NA_real_,
      low_q1=if(length(l))unname(quantile(l,.25))else NA_real_,low_q3=if(length(l))unname(quantile(l,.75))else NA_real_,
      wilcoxon_W=if(!is.null(w))unname(w$statistic)else NA_real_,
      p_two_sided=p_native,p_numeric_status=p_underflow_status,p_value_method=p_method,
      p_log10_stable=p_log10,p_report=p_report,stringsAsFactors=FALSE)
    for(g in levels_group) {
      z <- d$value[d$risk_group==g]
      summary_list[[paste(mid,g,sep="__")]] <- data.frame(metric_id=mid,metric=m,risk_group=g,n=length(z),
        median=if(length(z))median(z)else NA_real_,q1=if(length(z))unname(quantile(z,.25))else NA_real_,
        q3=if(length(z))unname(quantile(z,.75))else NA_real_,stringsAsFactors=FALSE)
    }
  }
  stats_out <- do.call(rbind,stat_list)
  stats_out$BH_q_primary4 <- NA_real_
  stats_out$BH_q_primary4_log10_stable <- NA_real_
  stats_out$BH_q_primary4_report <- NA_character_
  primary_idx <- stats_out$metric_id%in%primary_metrics
  primary_log10_q <- bh_log10(stats_out$p_log10_stable[primary_idx])
  stats_out$BH_q_primary4_log10_stable[primary_idx] <- primary_log10_q
  stats_out$BH_q_primary4[primary_idx] <- 10^primary_log10_q
  stats_out$BH_q_primary4_report[primary_idx] <- vapply(primary_log10_q,format_log10_probability,character(1))
  stats_out$inference_unit <- "patient; independent High/Low risk groups; two-sided Wilcoxon rank-sum"
  summary_out <- do.call(rbind,summary_list)
  write.table(stats_out,file.path(out_root,"RISK_GROUP_TIDE_TIL_PATIENT_LEVEL_STATISTICS.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  write.table(summary_out,file.path(out_root,"RISK_GROUP_TIDE_TIL_SUMMARY_N_MEDIAN_IQR.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  write.table(plot_data,gzfile(file.path(fig_dir,"FIG5A_PATIENT_LEVEL_PLOTTING_DATA.tsv.gz")),
              sep="\t",quote=FALSE,row.names=FALSE)

  primary_display <- c(TIDE="TIDE",Exclusion="T-cell exclusion",MDSC="MDSC score",
    TIL_PERCENT="TIL-positive patches (%)")
  ylabels <- c(TIDE="TIDE score",Exclusion="T-cell exclusion score",MDSC="MDSC signature score",
    TIL_PERCENT="TIL-positive patches (%)")
  pal <- c("Low risk"="#3B6F9C","High risk"="#C64E52")
  panels <- list()
  plot_metrics <- primary_metrics[primary_metrics%in%unique(plot_data$metric_id)]
  if(length(plot_metrics)==4L && setequal(plot_metrics,primary_metrics)) {
  for(k in seq_along(plot_metrics)) {
    mid <- plot_metrics[k]; m <- unname(metric_labels[mid])
    d <- plot_data[plot_data$metric_id==mid,]; st <- stats_out[stats_out$metric_id==mid,]
    if(!is.finite(st$BH_q_primary4)) {
      q <- "BH q not available"
    } else if(st$BH_q_primary4<1e-4) {
      q <- "4-metric BH q < 0.0001"
    } else {
      q <- paste0("4-metric BH q = ",format.pval(st$BH_q_primary4,digits=3))
    }
    subt <- paste0("High n=",st$high_n," | Low n=",st$low_n," | ",q)
    p <- ggplot2::ggplot(d,ggplot2::aes(x=risk_group,y=value,fill=risk_group,color=risk_group))+
      ggplot2::geom_boxplot(width=.56,outlier.shape=NA,linewidth=.45,alpha=.72,show.legend=FALSE)+
      ggplot2::geom_point(position=ggplot2::position_jitter(width=.13,height=0,seed=20261103),
                          size=.75,alpha=.35,show.legend=FALSE)+
      ggplot2::scale_fill_manual(values=pal,guide="none")+
      ggplot2::scale_color_manual(values=pal,guide="none")+
      ggplot2::labs(title=unname(primary_display[mid]),subtitle=subt,x=NULL,y=unname(ylabels[mid]),tag=LETTERS[k])+
      ggplot2::theme_classic(base_size=10)+
      ggplot2::theme(plot.title=ggplot2::element_text(face="bold",size=10),
        plot.subtitle=ggplot2::element_text(size=7.5,color="#4B5563"),
        plot.tag=ggplot2::element_text(face="bold",size=12),
        axis.text.x=ggplot2::element_text(size=8,color="#202833"),
        axis.text.y=ggplot2::element_text(size=8,color="#202833"),
        plot.margin=ggplot2::margin(5,7,5,6))
    panels[[k]] <- p
  }
  fig <- patchwork::wrap_plots(panels,ncol=2,guides="collect")&ggplot2::theme(legend.position="none")
  png_device <- function(filename,width,height,bg,res=600,...) {
    grDevices::png(filename,width=width*res,height=height*res,res=res,type="cairo",bg=bg,...)
  }
  tiff_device <- function(filename,width,height,bg,res=600,compression="lzw",...) {
    grDevices::tiff(filename,width=width*res,height=height*res,res=res,compression=compression,bg=bg,...)
  }
  ggplot2::ggsave(file.path(fig_dir,"Figure5A_TIDE_TIL.png"),fig,width=180,height=125,units="mm",dpi=600,bg="white",device=png_device)
  ggplot2::ggsave(file.path(fig_dir,"Figure5A_TIDE_TIL.pdf"),fig,width=180,height=125,units="mm",device=grDevices::cairo_pdf,bg="white")
  ggplot2::ggsave(file.path(fig_dir,"Figure5A_TIDE_TIL.svg"),fig,width=180,height=125,units="mm",bg="white")
  ggplot2::ggsave(file.path(fig_dir,"Figure5A_TIDE_TIL.tiff"),fig,width=180,height=125,units="mm",dpi=600,compression="lzw",bg="white",device=tiff_device)
  figure_ok <- TRUE
  } else {
    cat("FIG5A_BLOCKED: all four prespecified primary metrics are not available; no incomplete primary figure exported.\n")
  }
}

til_match_n <- if(til_ok) sum(til_join$tilmap_match) else NA_integer_
requested_metrics_ok <- tide_ok && all(c("TIDE","Exclusion","MDSC")%in%names(tide_scores)) &&
  all(vapply(tide_scores[c("TIDE","Exclusion","MDSC")],function(x)all(is.finite(x)),logical(1))) && til_ok
if(requested_metrics_ok && figure_ok) {
  status <- "FIG5A_TIDE_TIL_SUPPORTED"
} else if(tide_ok || til_ok) {
  status <- "PARTIAL_SUPPORTED_WITH_EXPLICIT_BLOCKER"
} else {
  status <- "SOURCE_OR_INPUT_BLOCKED_NO_SCORES"
}
writeLines(c(
  paste0("STATUS = ",status),
  paste0("Frozen cohort=504; High=",sum(roster$risk_group=="High risk"),"; Low=",sum(roster$risk_group=="Low risk")),
  "Full transcriptome: exact frozen 504/504 profiles; 19,936 gene symbols; 13 extra parquet patients excluded.",
  paste0("Official TIDEpy NSCLC completed=",tide_ok),
  paste0("Primary TIDE metrics: TIDE=",tide_ok,"; T-cell exclusion (official Exclusion)=",tide_ok,
         "; MDSC (official signature output)=",if(tide_ok && "MDSC"%in%names(tide_scores))all(is.finite(tide_scores$MDSC))else FALSE),
  "MDSC is the official MDSC-specific signature correlation from the TIDE exclusion-signature matrix; it is distinct from TIDEpy Exclusion, labelled T-cell exclusion. Dysfunction is additional only and excluded from the primary four-metric family.",
  "Primary BH family is exactly TIDE, official T-cell exclusion (Exclusion), official MDSC, and Saltz image-derived TIL percentage.",
  paste0("Saltz/GDC TILMap Table S1 linked=",til_ok,if(til_ok)paste0("; matched=",til_match_n,"/504")else""),
  paste0("FIG5A created=",figure_ok),
  if(length(blockers))paste0("BLOCKER: ",paste(blockers,collapse=" | "))else"BLOCKERS = NONE"),
  file.path(qa_dir,"STATUS.md"),useBytes=TRUE)

if(til_ok) {
  til_note <- paste0("GDC Table S1 LUAD participants=",nrow(luad),"; exact patient barcode matches=",til_match_n,
    "/504; metric=til_percentage (%), TIL-positive patches divided by all tissue-containing patches; all LUAD rows are DX1 and metric-complete.")
} else {
  til_note <- "TIL matching did not complete; see the exact blocker in RUN_LOG and STATUS."
}
writeLines(c("# FIG5-D1 TIDE/TIL QA","",
  paste0("Run time: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z")),
  paste0("Frozen risk roster: 504 patients; High=",sum(roster$risk_group=="High risk"),
         "; Low=",sum(roster$risk_group=="Low risk"),"."),
  "Expression: deterministic one-profile-per-patient full transcriptome; exact patient_id/sample_id pairs validated. Used only the frozen 504 rows; source log2(TPM+1) was inverted as 2^x-1.",
  "TIDE: pinned official TIDEpy NSCLC entry point; force_normalize=TRUE; official mapping, duplicate Entrez averaging, log2(TPM+1), and gene-wise cohort-mean subtraction. No response model refit and no risk cutoff change.",
  "Primary TIDE outputs are TIDE, official Exclusion labelled T-cell exclusion, and official MDSC signature output. In pinned TIDEpy, tide_pred returns separate Exclusion and MDSC fields; MDSC is the MDSC-specific signature correlation and is not interchangeable with the Exclusion field.",
  "Primary Figure 5A family is exactly TIDE, T-cell exclusion, MDSC, and Saltz image-derived TIL-positive patch percentage. BH adjustment is performed across these four primary tests only. Dysfunction, when available, is retained as an additional official TIDE output and excluded from the primary family and Figure 5A.",
  til_note,
  "Primary TIL field is til_percentage, not the separate molecular Leukocyte Fraction estimate. It is image-derived, in percent, and is not RNA deconvolution.",
  "Patient-level independent High/Low comparisons used two-sided Wilcoxon rank-sum tests. Primary BH adjustment is across exactly four prespecified measures only; Dysfunction is an additional TIDEpy output, kept outside that primary family. No survival outcomes were analyzed.",
  "No expression matrix uploaded externally; no WSI or TIL map image files downloaded.",
  paste0("FIG5A created=",figure_ok,"."),
  if(length(blockers))paste0("Exact blocker(s): ",paste(blockers,collapse=" | "))else"Exact blockers: none."),
  file.path(qa_dir,"QA_REPORT.md"),useBytes=TRUE)
write.table(source_records,file.path(input_dir,"PUBLIC_SOURCE_PROVENANCE.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Stable module-root integration outputs: 504 frozen patients, no outcome fields.
if(tide_ok || til_ok) {
  if(tide_ok) write.table(tide_scores,gzfile(file.path(out_root,"TIDE_PATIENT_SCORES.tsv.gz")),
                           sep="\t",quote=FALSE,row.names=FALSE)
  til_root <- data.frame(patient_id=roster$patient_id,sample_id=roster$sample_id,
                         risk_group=roster$risk_group,TIL_positive_patch_percentage=NA_real_,
                         tilmap_match=FALSE,stringsAsFactors=FALSE)
  if(til_ok) {
    ix <- match(til_join$patient_id,til_root$patient_id)
    til_root$TIL_positive_patch_percentage[ix] <- til_join$til_percentage
    til_root$tilmap_match[ix] <- til_join$tilmap_match
    til_root$number_of_til_patches <- til_join$number_of_til_patches
    til_root$Slide <- as.character(til_join$Slide)
  }
  write.table(til_root,gzfile(file.path(out_root,"TIL_PATIENT_SCORES.tsv.gz")),
              sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  combined <- merge(roster,til_root[,setdiff(names(til_root),c("sample_id","risk_group")),drop=FALSE],
                    by="patient_id",all.x=TRUE,sort=FALSE)
  if(tide_ok) combined <- merge(combined,tide_scores[,c("patient_id","TIDE","Exclusion","MDSC","Dysfunction",
      "CTL_flag","CTL","Responder_prediction_vthres0"),drop=FALSE],by="patient_id",all.x=TRUE,sort=FALSE)
  combined <- combined[match(roster$patient_id,combined$patient_id),]
  write.table(combined,gzfile(file.path(out_root,"TIDE_TIL_PATIENT_SCORES.tsv.gz")),
              sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  if(exists("stats_out")) {
    primary_stats <- stats_out[stats_out$metric_id%in%c("TIDE","Exclusion","MDSC","TIL_PERCENT"),,drop=FALSE]
    extra_stats <- stats_out[stats_out$analysis_family=="ADDITIONAL_ONLY",,drop=FALSE]
    write.table(primary_stats,file.path(out_root,"TIDE_TIL_GROUP_STATISTICS.tsv"),
                sep="\t",quote=FALSE,row.names=FALSE,na="NA")
    if(nrow(extra_stats)) write.table(extra_stats,file.path(out_root,"TIDE_TIL_ADDITIONAL_DYSFUNCTION_STATISTICS.tsv"),
                sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  }
  metric_dictionary <- data.frame(
    metric_id=c("TIDE","Exclusion","MDSC","TIL_PERCENT","Dysfunction"),
    display_label=c("TIDE","T-cell exclusion","MDSC","Saltz image-derived TIL-positive patch percentage",
                    "Dysfunction (additional official TIDE output)"),
    source_field=c("TIDEpy TIDE","TIDEpy Exclusion","TIDEpy tide['Exclusion']['MDSC']","GDC Table S1 til_percentage",
                    "TIDEpy Dysfunction"),
    primary_four=c(TRUE,TRUE,TRUE,TRUE,FALSE),
    interpretation=c("Official TIDE composite response score","Official Exclusion output; exclusion-signature correlation",
      "Official MDSC-specific signature correlation; distinct from Exclusion",
      "Image-derived TIL-positive tissue-patch percentage (%)","Additional TIDEpy dysfunction output; not a primary endpoint"),
    stringsAsFactors=FALSE)
  write.table(metric_dictionary,file.path(out_root,"TIDE_TIL_METRIC_DICTIONARY.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
  if(figure_ok) for(ext in c("png","pdf","svg","tiff"))
    file.copy(file.path(fig_dir,paste0("Figure5A_TIDE_TIL.",ext)),
              file.path(out_root,paste0("FIG5A_TIDE_TIL.",ext)),overwrite=TRUE)
  status_table <- data.frame(
    item=c("Overall module status","TIDE official output","T-cell exclusion official output",
           "MDSC official signature output","Saltz TIL percentage","MDSC versus Exclusion distinction",
           "Dysfunction role","Primary BH family","Figure5A primary panels"),
    status=c(status,if(tide_ok)"AVAILABLE_504_FINITE"else"BLOCKED",
      if(tide_ok)"AVAILABLE_504_FINITE"else"BLOCKED",
      if(tide_ok && "MDSC"%in%names(tide_scores) && all(is.finite(tide_scores$MDSC)))"AVAILABLE_OFFICIAL_TIDEPY_OUTPUT"else"UNAVAILABLE",
      if(til_ok)paste0("AVAILABLE_MATCHED_",til_match_n,"_OF_504")else"BLOCKED",
      "DISTINCT_OFFICIAL_OUTPUTS", "ADDITIONAL_ONLY_NOT_IN_PRIMARY_FAMILY",
      "EXACTLY_FOUR_METRICS_TIDE_EXCLUSION_MDSC_TIL_PERCENTAGE",
      if(figure_ok)"FOUR_PRESPECIFIED_METRICS"else"NOT_CREATED"),
    stringsAsFactors=FALSE)
  write.table(status_table,file.path(out_root,"TIDE_TIL_STATUS.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  qa_lines <- c("# TIDE/TIL integration QA","",paste0("Overall status: ",status),
    "Primary family: TIDE; official TIDEpy Exclusion labelled T-cell exclusion; official TIDEpy MDSC; Saltz image-derived TIL-positive patch percentage.",
    "BH correction family: exactly these four prespecified primary metrics; additional Dysfunction is excluded.",
    "Exclusion and MDSC are distinct outputs: official tide_pred returns the T-cell-exclusion field and a separately named MDSC-specific signature correlation; do not substitute one for the other.",
    paste0("Frozen roster rows: ",nrow(roster),"; exact expression sample mappings: 504/504; matched TIL rows: ",if(til_ok)til_match_n else 0,"/504."),
    paste0("Official MDSC signature rows: ",if(tide_ok)length(mdsc_gene_ids) else "not available",
           "; mapped rows: ",if(tide_ok)sum(mdsc_gene_ids%in%mapped_ids) else "not available",
           "; finite scores: ",if(tide_ok)sum(is.finite(tide_scores$MDSC)) else 0,"/504."),
    "No expression data were uploaded; no outcomes were used; no risk model was refit or rethresholded.")
  writeLines(qa_lines,file.path(out_root,"TIDE_TIL_QA.md"),useBytes=TRUE)
}
cat("\nSTATUS:",status,"\n")
if(length(blockers))cat("BLOCKERS:\n",paste(blockers,collapse="\n"),"\n")
cat("Finished:",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"),"\n")
sink()

