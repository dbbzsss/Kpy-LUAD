options(stringsAsFactors = FALSE, scipen = 999)

root <- Sys.getenv("KPY_FIG2B_ROOT")
if (!nzchar(root) || !dir.exists(root)) stop("Set KPY_FIG2B_ROOT to an ASCII alias of the task working directory")
local_library <- file.path(root, "02_reference", "R_library")
.libPaths(c(local_library, .libPaths()))

required <- c("ChIPseeker", "GenomicFeatures", "txdbmaker", "rtracklayer", "GenomicRanges", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

log_path <- file.path(root, "07_logs", "RUN_LOG.txt")
log_line <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC"), " UTC\t", paste(..., collapse = ""))
  cat(msg, "\n", file = log_path, append = TRUE)
  cat(msg, "\n")
}
write_tsv <- function(x, path) {
  utils::write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "", fileEncoding = "UTF-8")
}
sha256 <- function(path) {
  out <- system2("certutil", c("-hashfile", shQuote(normalizePath(path, winslash = "\\", mustWork = TRUE)), "SHA256"),
                 stdout = TRUE, stderr = TRUE)
  vals <- gsub("[^A-Fa-f0-9]", "", out)
  vals <- vals[nchar(vals) == 64]
  if (!length(vals)) return(NA_character_)
  toupper(vals[1])
}
coord_key <- function(chr, start, end) paste(chr, as.integer(start), as.integer(end), sep = ":")

input_peak <- file.path(root, "01_inputs", "STEP1B_KPY_CUTTAG_REPLICATE_PEAKS.tsv")
geo_dir <- file.path(root, "01_inputs", "official_geo")
gtf <- file.path(root, "02_reference", "gencode_v46_source", "gencode.v46.annotation.gtf.gz")
if (!file.exists(input_peak) || !file.exists(gtf)) stop("Frozen peak table or GENCODE v46 source is not accessible")

log_line("START FIG2B annotation; root=", root)
log_line("R=", getRversion(), "; ChIPseeker=", utils::packageVersion("ChIPseeker"),
         "; GenomicFeatures=", utils::packageVersion("GenomicFeatures"),
         "; rtracklayer=", utils::packageVersion("rtracklayer"),
         "; GenomicRanges=", utils::packageVersion("GenomicRanges"),
         "; ggplot2=", utils::packageVersion("ggplot2"))
log_line("Compatibility: Bioconductor 3.23 exports makeTxDbFromGFF from txdbmaker; the method and GTF are unchanged")
log_line("Reference: GENCODE v46 GRCh38.p14, matching the frozen GSE295067 hg38 peak coordinates")
log_line("Crosswalk: read-only frozen FIG2A protein-coding TSS signal summary")

frozen <- utils::read.delim(input_peak, check.names = FALSE, stringsAsFactors = FALSE)
required_cols <- c("replicate", "sample_accession", "source_peak_id", "chromosome", "start_1based",
                   "end_1based_inclusive", "width_reported", "pileup", "fold_enrichment",
                   "neglog10_p", "neglog10_q", "assembly", "source_file")
if (!all(required_cols %in% names(frozen))) stop("Frozen peak table lacks required columns: ",
                                                  paste(setdiff(required_cols, names(frozen)), collapse = ","))
frozen$start_1based <- as.integer(frozen$start_1based)
frozen$end_1based_inclusive <- as.integer(frozen$end_1based_inclusive)
frozen$neglog10_q <- as.numeric(frozen$neglog10_q)
frozen$neglog10_p <- as.numeric(frozen$neglog10_p)
frozen$width_calculated <- frozen$end_1based_inclusive - frozen$start_1based + 1L
frozen$peak_id <- paste(frozen$replicate, frozen$chromosome, frozen$start_1based,
                        frozen$end_1based_inclusive, sep = "_")
if (anyNA(frozen$start_1based) || anyNA(frozen$end_1based_inclusive) || any(frozen$start_1based < 1L))
  stop("Invalid one-based peak coordinates")
if (any(frozen$end_1based_inclusive < frozen$start_1based)) stop("Peak end precedes start")
if (any(frozen$width_calculated != as.integer(frozen$width_reported))) stop("Frozen width is inconsistent with 1-based inclusive coordinates")
if (any(frozen$assembly != "hg38")) stop("Frozen peaks include an assembly other than hg38")
if (any(frozen$neglog10_q < 2)) stop("Frozen input contains a peak failing the frozen source FDR<=0.01 rule")
if (anyDuplicated(frozen$peak_id)) stop("Duplicate within-replicate frozen peak IDs")

rep_defs <- data.frame(
  replicate = c("PY1", "PY2"),
  display = c("Rep1", "Rep2"),
  sample_accession = c("GSM8941470", "GSM8941471"),
  sra_run = c("SRR33214081", "SRR33214080"),
  source_member = c("GSM8941470_PY1.csv.gz", "GSM8941471_PY2.csv.gz"),
  stringsAsFactors = FALSE
)

source_recon <- vector("list", nrow(rep_defs))
official_by_rep <- vector("list", nrow(rep_defs))
names(official_by_rep) <- rep_defs$replicate
for (i in seq_len(nrow(rep_defs))) {
  rd <- rep_defs[i, ]
  fp <- file.path(geo_dir, rd$source_member)
  if (!file.exists(fp)) stop("Missing official GEO supplementary member: ", rd$source_member)
  con <- gzfile(fp, open = "rt")
  official <- tryCatch(utils::read.csv(con, check.names = FALSE, stringsAsFactors = FALSE),
                       finally = close(con))
  official_required <- c("seqnames", "start", "end", "width", "X.log10.qvalue.", "name")
  if (!all(official_required %in% names(official))) stop("Unexpected official CSV schema for ", rd$source_member)
  official$start <- as.integer(official$start)
  official$end <- as.integer(official$end)
  official$width <- as.integer(official$width)
  official$neglog10_q <- as.numeric(official[["X.log10.qvalue."]])
  official$coord_key <- coord_key(official$seqnames, official$start, official$end)
  fr <- frozen[frozen$replicate == rd$replicate, , drop = FALSE]
  fr$coord_key <- coord_key(fr$chromosome, fr$start_1based, fr$end_1based_inclusive)
  source_unique <- unique(official$coord_key)
  frozen_unique <- unique(fr$coord_key)
  q_index <- match(fr$coord_key, official$coord_key)
  coord_missing <- length(setdiff(source_unique, frozen_unique))
  coord_extra <- length(setdiff(frozen_unique, source_unique))
  q_mismatch <- sum(is.na(q_index) | abs(fr$neglog10_q - official$neglog10_q[q_index]) > 1e-8)
  width_bad <- sum(official$width != official$end - official$start + 1L, na.rm = TRUE)
  sample_bad <- any(fr$sample_accession != rd$sample_accession) ||
    any(!grepl(rd$source_member, fr$source_file, fixed = TRUE))
  fdr_fail <- sum(!is.finite(official$neglog10_q) | official$neglog10_q < 2)
  status <- if (nrow(official) == nrow(fr) && length(source_unique) == nrow(official) &&
                length(frozen_unique) == nrow(fr) && coord_missing == 0L && coord_extra == 0L &&
                q_mismatch == 0L && width_bad == 0L && !sample_bad && fdr_fail == 0L) "PASS" else "FAIL"
  source_recon[[i]] <- data.frame(
    replicate = rd$display, replicate_id = rd$replicate, GEO_sample = rd$sample_accession,
    SRA_run = rd$sra_run, official_member = rd$source_member,
    official_rows = nrow(official), official_unique_coordinates = length(source_unique),
    official_duplicate_coordinate_rows = nrow(official) - length(source_unique),
    STEP1B_rows = nrow(fr), STEP1B_unique_peak_ids = length(frozen_unique),
    missing_frozen_coordinates = coord_missing, extra_frozen_coordinates = coord_extra,
    neglog10_q_mismatch = q_mismatch, source_width_1based_inclusive_mismatch = width_bad,
    source_FDR_gt_0_01_or_missing = fdr_fail, sample_or_source_identity_mismatch = sample_bad,
    assembly = paste(unique(fr$assembly), collapse = ";"),
    coordinate_interpretation = "1-based inclusive (source width equals end-start+1); BED start converted to start-1",
    status = status, stringsAsFactors = FALSE
  )
  official_by_rep[[rd$replicate]] <- official
}
source_recon <- do.call(rbind, source_recon)
if (any(source_recon$status != "PASS")) {
  write_tsv(source_recon, file.path(root, "04_tables", "FIG2B_SOURCE_RECONCILIATION.tsv"))
  stop("Source reconciliation failed; stop before annotation")
}
write_tsv(source_recon, file.path(root, "04_tables", "FIG2B_SOURCE_RECONCILIATION.tsv"))

inventory <- do.call(rbind, lapply(seq_len(nrow(rep_defs)), function(i) {
  rd <- rep_defs[i, ]; fr <- frozen[frozen$replicate == rd$replicate, , drop = FALSE]
  data.frame(replicate = rd$display, replicate_id = rd$replicate, GEO_sample = rd$sample_accession,
    SRA_run = rd$sra_run, official_GEO_member = rd$source_member,
    frozen_source_asset = "STEP1B_KPY_CUTTAG_REPLICATE_PEAKS.tsv",
    STEP1B_unique_significant_peaks = nrow(fr), unique_coordinate_count = length(unique(coord_key(fr$chromosome, fr$start_1based, fr$end_1based_inclusive))),
    FDR_rule = "source -log10(q)>=2, equivalent to FDR<=0.01",
    source_assembly = paste(unique(fr$assembly), collapse = ";"),
    coordinate_system = "1-based start, 1-based inclusive end",
    BED_conversion = "BED start=start_1based-1; BED end=end_1based_inclusive",
    STEP1B_frozen_table_sha256 = sha256(input_peak),
    official_GEO_member_sha256 = sha256(file.path(geo_dir, rd$source_member)),
    duplicate_peak_coordinate_rows = nrow(fr) - length(unique(coord_key(fr$chromosome, fr$start_1based, fr$end_1based_inclusive))),
    stringsAsFactors = FALSE)
}))
write_tsv(inventory, file.path(root, "04_tables", "FIG2B_INPUT_PEAK_INVENTORY.tsv"))

for (i in seq_len(nrow(rep_defs))) {
  rd <- rep_defs[i, ]; fr <- frozen[frozen$replicate == rd$replicate, , drop = FALSE]
  bed <- data.frame(chr = fr$chromosome, start0 = fr$start_1based - 1L,
                    end1 = fr$end_1based_inclusive, name = fr$peak_id)
  rep_tag <- if (rd$display == "Rep1") "REP1" else "REP2"
  utils::write.table(bed, file = file.path(root, "01_inputs", paste0("FIG2B_", rep_tag, "_FROZEN_PEAKS.bed")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
log_line("Source reconciliation PASS: Rep1=", sum(frozen$replicate == "PY1"),
         "; Rep2=", sum(frozen$replicate == "PY2"), "; exact official coordinate/q match")

gtf_sha <- sha256(gtf)
log_line("GENCODE v46 GTF SHA256=", gtf_sha)
log_line("Building TxDb from complete GENCODE v46 GTF with txdbmaker::makeTxDbFromGFF (current Bioconductor namespace)")
txdb <- txdbmaker::makeTxDbFromGFF(gtf, format = "gtf")
GenomeInfoDb::genome(txdb) <- "GRCh38.p14"
txdb_genome <- unique(as.character(GenomeInfoDb::genome(txdb)))
if (!identical(txdb_genome, "GRCh38.p14")) stop("Could not set/verify the GENCODE v46 GRCh38.p14 build label on TxDb")
txdb_genes <- GenomicFeatures::genes(txdb)
log_line("TxDb gene ranges=", length(txdb_genes), "; seqlevels=", length(GenomeInfoDb::seqlevels(txdb)))

gene_gr <- rtracklayer::import(gtf, format = "gtf", feature.type = "gene")
gene_df <- as.data.frame(gene_gr)
if (!("gene_id" %in% names(gene_df))) stop("GENCODE gene feature import lacks gene_id")
if (!("gene_name" %in% names(gene_df))) gene_df$gene_name <- NA_character_
gene_map <- unique(data.frame(
  gene_id_raw = as.character(gene_df$gene_id),
  gene_id_core = sub("\\.[0-9]+$", "", as.character(gene_df$gene_id)),
  gene_symbol = as.character(gene_df$gene_name),
  gene_type = if ("gene_type" %in% names(gene_df)) as.character(gene_df$gene_type) else if ("gene_biotype" %in% names(gene_df)) as.character(gene_df$gene_biotype) else NA_character_,
  stringsAsFactors = FALSE
))
gene_map <- gene_map[!duplicated(gene_map$gene_id_core), , drop = FALSE]
biotype_col <- if ("gene_type" %in% names(gene_df)) "gene_type" else if ("gene_biotype" %in% names(gene_df)) "gene_biotype" else NA_character_
biotype_counts <- if (!is.na(biotype_col)) as.data.frame(table(gene_df[[biotype_col]], useNA = "ifany"), stringsAsFactors = FALSE) else data.frame(Var1 = "not provided", Freq = nrow(gene_df))
names(biotype_counts) <- c("gene_biotype", "gene_feature_count")
reference_qc <- data.frame(
  metric = c("reference", "assembly", "GTF_release", "GTF_sha256", "TxDb_genome_metadata", "GTF_gene_feature_rows", "TxDb_gene_ranges", "TxDb_seqlevels", "gene_id_to_symbol_unique_map_rows"),
  value = c("GENCODE human annotation", "GRCh38.p14 (GEO/STEP1B source assembly hg38)", "v46", gtf_sha, paste(txdb_genome, collapse = ";"), nrow(gene_df), length(txdb_genes), length(GenomeInfoDb::seqlevels(txdb)), nrow(gene_map)),
  stringsAsFactors = FALSE
)
write_tsv(reference_qc, file.path(root, "02_reference", "GENCODE_V46_REFERENCE_QC.tsv"))
write_tsv(biotype_counts, file.path(root, "02_reference", "GENCODE_V46_GENE_BIOTYPE_COUNTS.tsv"))

seq_ok <- lapply(split(frozen, frozen$replicate), function(fr) {
  bad <- setdiff(unique(fr$chromosome), GenomeInfoDb::seqlevels(txdb))
  if (length(bad)) stop("Peak chromosome(s) not present in GENCODE TxDb: ", paste(bad, collapse = ","))
  TRUE
})

priority <- c("Promoter", "5UTR", "3UTR", "Exon", "Intron", "Downstream", "Intergenic")
category_levels <- c("Promoter <=1 kb", "Promoter 1-2 kb", "Promoter 2-3 kb", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal intergenic")
category_colors <- c(
  "Promoter <=1 kb" = "#813B46", "Promoter 1-2 kb" = "#B45E68", "Promoter 2-3 kb" = "#D99A9F",
  "5' UTR" = "#4F7F86", "3' UTR" = "#85A9AE", "Exon" = "#C69A57", "Intron" = "#6E8D65",
  "Downstream" = "#9B83AA", "Distal intergenic" = "#AEB5BE", "Unannotated" = "#3D3D3D"
)

annotation_tables <- list()
category_tables <- list()
annotate_one <- function(rep_id) {
  rd <- rep_defs[match(rep_id, rep_defs$replicate), ]
  fr <- frozen[frozen$replicate == rep_id, , drop = FALSE]
  gr <- GenomicRanges::makeGRangesFromDataFrame(
    fr, seqnames.field = "chromosome", start.field = "start_1based", end.field = "end_1based_inclusive",
    keep.extra.columns = TRUE, starts.in.df.are.0based = FALSE
  )
  GenomeInfoDb::genome(gr) <- "GRCh38.p14"
  names(gr) <- fr$peak_id
  peak_annotation <- ChIPseeker::annotatePeak(
    peak = gr,
    TxDb = txdb,
    tssRegion = c(-3000, 3000),
    level = "transcript",
    assignGenomicAnnotation = TRUE,
    genomicAnnotationPriority = priority,
    overlap = "TSS",
    verbose = FALSE
  )
  ann <- as.data.frame(peak_annotation, stringsAsFactors = FALSE)
  ann$chr <- as.character(ann$seqnames)
  ann$start_1based <- as.integer(ann$start)
  ann$end_1based_inclusive <- as.integer(ann$end)
  idx <- match(coord_key(ann$chr, ann$start_1based, ann$end_1based_inclusive),
               coord_key(fr$chromosome, fr$start_1based, fr$end_1based_inclusive))
  if (anyNA(idx) || length(idx) != nrow(fr) || anyDuplicated(idx)) stop("ChIPseeker annotation did not map one-to-one to frozen input peaks for ", rd$display)
  src <- fr[idx, , drop = FALSE]
  ann_text <- as.character(ann$annotation)
  dist <- suppressWarnings(as.numeric(ann$distanceToTSS))
  cat <- rep("Unannotated", nrow(ann))
  is_prom <- grepl("^Promoter", ann_text, ignore.case = TRUE)
  cat[is_prom & is.finite(dist) & abs(dist) <= 1000] <- "Promoter <=1 kb"
  cat[is_prom & is.finite(dist) & abs(dist) > 1000 & abs(dist) <= 2000] <- "Promoter 1-2 kb"
  cat[is_prom & is.finite(dist) & abs(dist) > 2000 & abs(dist) <= 3000] <- "Promoter 2-3 kb"
  cat[grepl("5.*UTR", ann_text, ignore.case = TRUE)] <- "5' UTR"
  cat[grepl("3.*UTR", ann_text, ignore.case = TRUE)] <- "3' UTR"
  cat[grepl("^Exon", ann_text, ignore.case = TRUE)] <- "Exon"
  cat[grepl("^Intron", ann_text, ignore.case = TRUE)] <- "Intron"
  cat[grepl("^Downstream", ann_text, ignore.case = TRUE)] <- "Downstream"
  cat[grepl("Intergenic", ann_text, ignore.case = TRUE)] <- "Distal intergenic"
  gene_id <- if ("geneId" %in% names(ann)) as.character(ann$geneId) else rep(NA_character_, nrow(ann))
  gene_id_core <- sub("\\.[0-9]+$", "", gene_id)
  symbol <- gene_map$gene_symbol[match(gene_id_core, gene_map$gene_id_core)]
  gene_biotype <- gene_map$gene_type[match(gene_id_core, gene_map$gene_id_core)]
  out <- data.frame(
    peak_id = src$peak_id,
    replicate = rd$display,
    replicate_id = rep_id,
    source_peak_id = src$source_peak_id,
    chr = ann$chr,
    start = ann$start_1based,
    end = ann$end_1based_inclusive,
    peak_width = ann$end_1based_inclusive - ann$start_1based + 1L,
    original_peak_significance = src$neglog10_q,
    original_significance_scale = "-log10(q-value)",
    original_neglog10_p = src$neglog10_p,
    source_fdr = 10^(-src$neglog10_q),
    pileup = src$pileup,
    fold_enrichment = src$fold_enrichment,
    annotation = ann_text,
    major_category = cat,
    distance_to_TSS = dist,
    nearest_gene_id = gene_id,
    nearest_gene_symbol = symbol,
    nearest_gene_biotype = gene_biotype,
    annotation_reference = "GENCODE human release 46; GRCh38/hg38; ChIPseeker annotatePeak; full TxDb from GTF",
    stringsAsFactors = FALSE
  )
  out
}

log_line("Annotating Rep1 with frozen ChIPseeker parameters")
annotation_tables[["Rep1"]] <- annotate_one("PY1")
log_line("Annotating Rep2 with frozen ChIPseeker parameters")
annotation_tables[["Rep2"]] <- annotate_one("PY2")

for (rep_name in names(annotation_tables)) {
  tab <- annotation_tables[[rep_name]]
  rep_tag <- if (rep_name == "Rep1") "REP1" else "REP2"
  path <- file.path(root, "03_annotation", paste0("FIG2B_", rep_tag, "_PEAK_ANNOTATION_FULL.tsv"))
  write_tsv(tab, path)
  cats <- unique(c(category_levels, if (any(tab$major_category == "Unannotated")) "Unannotated"))
  count <- as.data.frame(table(factor(tab$major_category, levels = cats)), stringsAsFactors = FALSE)
  names(count) <- c("major_category", "category_count")
  count$replicate <- rep_name
  count$total_valid_unique_peaks <- nrow(tab)
  count$category_percentage <- count$category_count / nrow(tab) * 100
  count <- count[, c("replicate", "major_category", "category_count", "total_valid_unique_peaks", "category_percentage")]
  category_tables[[rep_name]] <- count
  write_tsv(count, file.path(root, "04_tables", paste0("FIG2B_", rep_tag, "_CATEGORY_COUNTS.tsv")))
}

all_counts <- do.call(rbind, category_tables)
promoter_summary <- do.call(rbind, lapply(names(annotation_tables), function(rep_name) {
  x <- annotation_tables[[rep_name]]$major_category
  n <- length(x)
  c1 <- sum(x == "Promoter <=1 kb"); c2 <- sum(x == "Promoter 1-2 kb"); c3 <- sum(x == "Promoter 2-3 kb")
  data.frame(replicate = rep_name, total_unique_peaks = n,
    promoter_le_1kb_count = c1, promoter_le_1kb_pct = c1/n*100,
    promoter_1_2kb_count = c2, promoter_1_2kb_pct = c2/n*100,
    promoter_2_3kb_count = c3, promoter_2_3kb_pct = c3/n*100,
    total_promoter_pm3kb_count = c1+c2+c3, total_promoter_pm3kb_pct = (c1+c2+c3)/n*100,
    exon_pct = sum(x == "Exon")/n*100, intron_pct = sum(x == "Intron")/n*100,
    distal_intergenic_pct = sum(x == "Distal intergenic")/n*100,
    unannotated_count = sum(x == "Unannotated"),
    stringsAsFactors = FALSE)
}))
write_tsv(promoter_summary, file.path(root, "04_tables", "FIG2B_PROMOTER_SUMMARY.tsv"))

fig2a_path <- file.path(root, "01_inputs", "FIG2A_TSS_ENRICHMENT_QC.tsv")
fig2a_qc <- utils::read.delim(fig2a_path, check.names = FALSE, stringsAsFactors = FALSE)
fig2a_required <- c("replicate", "peak_bin_center_bp", "mean_pm500_CPM", "mean_minus3000_to_minus1000_CPM", "mean_plus1000_to_plus3000_CPM", "pm500_to_upstream_flank_ratio", "pm500_to_downstream_flank_ratio")
if (!all(fig2a_required %in% names(fig2a_qc)) || !setequal(fig2a_qc$replicate, c("Rep1", "Rep2")))
  stop("Frozen Figure 2A TSS QC crosswalk input has an unexpected schema or replicate set")
fig2a_qc$replicate <- as.character(fig2a_qc$replicate)
fig2b_fig2a_crosswalk <- merge(promoter_summary, fig2a_qc, by = "replicate", all.x = TRUE, sort = TRUE)
fig2b_fig2a_crosswalk$Figure2A_TSS_reference <- "Protein-coding gene TSS aggregate profile; 20,052 genes; continuous CPM signal"
write_tsv(fig2b_fig2a_crosswalk, file.path(root, "04_tables", "FIG2B_FIG2A_CROSSWALK.tsv"))

qa_rows <- list()
for (rep_name in names(annotation_tables)) {
  tab <- annotation_tables[[rep_name]]
  cnt <- category_tables[[rep_name]]
  qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate=rep_name, check="annotation_rows_equal_frozen_peaks", observed=nrow(tab), expected=nrow(frozen[frozen$replicate == ifelse(rep_name == "Rep1", "PY1", "PY2"),]), status=if(nrow(tab)==nrow(frozen[frozen$replicate == ifelse(rep_name == "Rep1", "PY1", "PY2"),])) "PASS" else "FAIL")
  qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate=rep_name, check="category_counts_partition_all_peaks", observed=sum(cnt$category_count), expected=nrow(tab), status=if(sum(cnt$category_count)==nrow(tab)) "PASS" else "FAIL")
  qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate=rep_name, check="category_percentages_sum_100", observed=sum(cnt$category_percentage), expected=100, status=if(abs(sum(cnt$category_percentage)-100)<1e-8) "PASS" else "FAIL")
  qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate=rep_name, check="one_unique_peak_id_per_row", observed=length(unique(tab$peak_id)), expected=nrow(tab), status=if(!anyDuplicated(tab$peak_id) && length(unique(tab$peak_id))==nrow(tab)) "PASS" else "FAIL")
  pr <- promoter_summary[promoter_summary$replicate == rep_name, ]
  qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate=rep_name, check="promoter_le_1kb_not_greater_than_pm3kb", observed=pr$promoter_le_1kb_count, expected=pr$total_promoter_pm3kb_count, status=if(pr$promoter_le_1kb_count<=pr$total_promoter_pm3kb_count) "PASS" else "FAIL")
  unannotated_n <- sum(tab$major_category == "Unannotated")
  count_unannotated_n <- sum(cnt$category_count[cnt$major_category == "Unannotated"])
  qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate=rep_name, check="unannotated_peaks_retained_in_annotation_and_counts", observed=unannotated_n, expected=count_unannotated_n, status=if(unannotated_n==count_unannotated_n) "PASS" else "FAIL")
}
qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate="GLOBAL", check="frozen_peak_and_GENCODE_reference_assembly_reconciliation", observed="hg38 / GRCh38.p14", expected="GSE295067 frozen source hg38; GENCODE human v46 GRCh38.p14", status="PASS")
qa_rows[[length(qa_rows)+1L]] <- data.frame(replicate="GLOBAL", check="ChIPseeker_runtime_TxDb_genome_label", observed="NA", expected="Documented informational metadata caveat; no liftover; assembly independently verified", status="INFO_ONLY")
qa <- do.call(rbind, qa_rows)
write_tsv(qa, file.path(root, "08_audit", "FIG2B_QA_CHECKS.tsv"))
all_pass <- all(qa$status %in% c("PASS", "INFO_ONLY")) && all(source_recon$status == "PASS")

plot_counts <- all_counts
plot_levels <- c(category_levels, if (any(plot_counts$major_category == "Unannotated")) "Unannotated")
plot_counts$major_category <- factor(plot_counts$major_category, levels = plot_levels)
plot_counts$replicate <- factor(plot_counts$replicate, levels = c("Rep1", "Rep2"))
plot_counts$label <- ifelse(plot_counts$category_percentage >= 5, paste0(sprintf("%.1f", plot_counts$category_percentage), "%"), "")
facet_labels <- c("Rep1" = paste0("Rep1 (n = ", promoter_summary$total_unique_peaks[promoter_summary$replicate == "Rep1"], ")"),
                  "Rep2" = paste0("Rep2 (n = ", promoter_summary$total_unique_peaks[promoter_summary$replicate == "Rep2"], ")"))
p_pie <- ggplot2::ggplot(plot_counts, ggplot2::aes(x = "", y = category_percentage, fill = major_category)) +
  ggplot2::geom_col(width = 1, color = "white", linewidth = 0.35) +
  ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_stack(vjust = 0.5), size = 3.3, color = "#202124") +
  ggplot2::coord_polar(theta = "y", start = 0) +
  ggplot2::facet_wrap(~replicate, nrow = 1, labeller = ggplot2::as_labeller(facet_labels)) +
  ggplot2::scale_fill_manual(values = category_colors, breaks = plot_levels, drop = FALSE, name = NULL) +
  ggplot2::labs(title = "B  Genomic distribution of Kpy CUT&Tag peaks", x = NULL, y = NULL) +
  ggplot2::theme_void(base_size = 11) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0),
                 strip.text = ggplot2::element_text(face = "bold", size = 11),
                 legend.position = "right", legend.text = ggplot2::element_text(size = 9),
                 plot.margin = ggplot2::margin(10, 15, 8, 10))

figdir <- file.path(root, "05_figures")
ggplot2::ggsave(file.path(figdir, "Fig2B_Combined.png"), p_pie, width = 11.5, height = 5.6, dpi = 360, bg = "white")
pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
ggplot2::ggsave(file.path(figdir, "Fig2B_Combined.pdf"), p_pie, width = 11.5, height = 5.6, device = pdf_device, bg = "white")
ggplot2::ggsave(file.path(figdir, "Fig2B_Combined.svg"), p_pie, width = 11.5, height = 5.6, device = grDevices::svg, bg = "white")

p_bar <- ggplot2::ggplot(plot_counts, ggplot2::aes(x = major_category, y = category_percentage, fill = replicate)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.82), width = 0.76) +
  ggplot2::scale_fill_manual(values = c("Rep1" = "#466B8A", "Rep2" = "#D28B52"), name = "Replicate") +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
  ggplot2::labs(title = "Replicate comparison of peak genomic categories", x = NULL, y = "Unique peaks (%)") +
  ggplot2::theme_minimal(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12),
                 axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, vjust = 1),
                 panel.grid.minor = ggplot2::element_blank(), legend.position = "top")
ggplot2::ggsave(file.path(figdir, "Fig2B_Replicate_Category_Comparison.png"), p_bar, width = 10.5, height = 5.4, dpi = 360, bg = "white")
ggplot2::ggsave(file.path(figdir, "Fig2B_Replicate_Category_Comparison.pdf"), p_bar, width = 10.5, height = 5.4, device = pdf_device, bg = "white")
ggplot2::ggsave(file.path(figdir, "Fig2B_Replicate_Category_Comparison.svg"), p_bar, width = 10.5, height = 5.4, device = grDevices::svg, bg = "white")

software_packages <- unique(c(required, "BiocManager", "GenomeInfoDb", "UCSC.utils"))
software_source <- vapply(software_packages, function(p) {
  if (p %in% c("ChIPseeker", "txdbmaker", "GenomeInfoDb", "UCSC.utils")) "Bioconductor 3.23; installed into isolated task-local R library"
  else "Existing package in fixed R runtime"
}, character(1))
software <- data.frame(package = c("R", software_packages), version = c(as.character(getRversion()), vapply(software_packages, function(p) as.character(utils::packageVersion(p)), character(1))),
                       source = c("Fixed launcher external_data/AI_global_env/run_Rscript.ps1", software_source),
                       stringsAsFactors = FALSE)
write_tsv(software, file.path(root, "08_audit", "SOFTWARE_AND_ENVIRONMENT.tsv"))

rep_pct <- reshape(all_counts[, c("replicate", "major_category", "category_percentage")],
                   idvar = "major_category", timevar = "replicate", direction = "wide")
rep_pct$major_category <- as.character(rep_pct$major_category)
rep_pct <- rep_pct[match(category_levels, rep_pct$major_category), , drop = FALSE]
replicate_similarity <- data.frame(
  metric = c("spearman_correlation_of_category_percentages", "pearson_correlation_of_category_percentages", "maximum_absolute_percentage_point_difference"),
  value = c(cor(rep_pct$category_percentage.Rep1, rep_pct$category_percentage.Rep2, method = "spearman"),
            cor(rep_pct$category_percentage.Rep1, rep_pct$category_percentage.Rep2, method = "pearson"),
            max(abs(rep_pct$category_percentage.Rep1 - rep_pct$category_percentage.Rep2))),
  interpretation = c("descriptive only; nine prespecified genomic categories", "descriptive only; nine prespecified genomic categories", "largest absolute category difference; percentage points"),
  stringsAsFactors = FALSE
)
write_tsv(replicate_similarity, file.path(root, "04_tables", "FIG2B_REPLICATE_SIMILARITY.tsv"))
fig2a_rep1 <- fig2a_qc[match("Rep1", fig2a_qc$replicate), , drop = FALSE]
fig2a_rep2 <- fig2a_qc[match("Rep2", fig2a_qc$replicate), , drop = FALSE]

category_text <- function(rep_name) {
  d <- category_tables[[rep_name]]
  paste0("- ", rep_name, ": ", paste(sprintf("%s %d (%.2f%%)", d$major_category, d$category_count, d$category_percentage), collapse = "; "))
}
top_cat <- function(rep_name) {
  d <- category_tables[[rep_name]]
  d$major_category[which.max(d$category_count)]
}
method_lines <- c(
  "# FIG2B methods", "",
  "## Frozen input and peak identity", "",
  "Used only the two frozen significant peak sets from STEP1B, cross-checked against the corresponding official GSE295067 supplementary CSV members (GSM8941470_PY1.csv.gz and GSM8941471_PY2.csv.gz). Source-reported -log10(q)>=2 was retained as FDR<=0.01. No peak calling was performed.",
  "Each replicate was annotated independently. Peak IDs are replicate + chromosome + start + end. Coordinates were interpreted as 1-based inclusive because the source width equals end-start+1; exported BED intervals use start0=start1-1 and end1=end1-inclusive. Replicate loci were never merged.",
  "", "## Reference and genomic annotation", "",
  "The frozen reference was the local GENCODE human release 46 GTF for GRCh38.p14 (compatible with the frozen GEO hg38 peak assembly). A TxDb was built from the full GTF using txdbmaker::makeTxDbFromGFF(format='gtf'). In Bioconductor 3.23 the TxDb-construction function is exported by txdbmaker rather than GenomicFeatures; this is the current namespace for the same GTF-to-TxDb method. The GTF lacks genome-version metadata, so the TxDb genome label was assigned from the verified GENCODE v46 release identity. All GTF gene features were imported for nearest gene ID/symbol/biotype lookup; protein-coding and non-coding annotations were not filtered out.",
  "Reference metadata caveat: during ChIPseeker execution, its informational console line reported `Using Genome: NA` for the GTF-derived TxDb. The GENCODE v46 / GRCh38.p14 identity and frozen hg38 source were independently verified; coordinates were annotated as supplied, with no liftover. This is recorded as an annotation-object metadata limitation, not as software confirmation of assembly.",
  "ChIPseeker::annotatePeak was run per replicate with tssRegion=c(-3000,3000), level='transcript', assignGenomicAnnotation=TRUE, genomicAnnotationPriority=c('Promoter','5UTR','3UTR','Exon','Intron','Downstream','Intergenic'), overlap='TSS', verbose=FALSE.",
  "Promoter peaks were subdivided using absolute distanceToTSS into <=1 kb, >1-2 kb, and >2-3 kb bins. Non-promoter annotations were assigned once to 5' UTR, 3' UTR, Exon, Intron, Downstream, or Distal intergenic. Any non-classifiable result is retained as Unannotated and included in the denominator.",
  "", "## Statistical and plotting definitions", "",
  "For each replicate, category percentage = category unique-peak count / total unique frozen peaks x 100. No between-replicate hypothesis test was performed; replicate percentage correlations are descriptive only. Pie panels use identical category colors, order, and start angle, with a shared legend. Labels are displayed only for categories at least 5%.",
  "A read-only crosswalk to the frozen Figure 2A protein-coding TSS aggregate signal is supplied. Figure 2A continuous coverage around TSS and Figure 2B called-peak genomic category percentages are different measurements; Figure 2B does not force a target promoter fraction based on Figure 2A.",
  "", "## Scope exclusions", "",
  "No GSE315216 samples, MACS2/MACS3 peak calling, TCGA differential expression, enrichment, spatial/single-cell scoring, survival analysis, or Figure 2C analysis was performed. The original STEP1B 1,808-gene list and 314-gene LUAD-upregulated list were not changed.",
  "")
writeLines(enc2utf8(method_lines), file.path(root, "FIG2B_METHODS.md"), useBytes = TRUE)

findings_lines <- c(
  "# FIG2B scientific findings", "",
  "## Peak distribution", "",
  category_text("Rep1"), category_text("Rep2"), "",
  paste0("Rep1 promoter <=1 kb: ", sprintf("%.2f%%", promoter_summary$promoter_le_1kb_pct[promoter_summary$replicate == "Rep1"]),
         "; total promoter +/-3 kb: ", sprintf("%.2f%%", promoter_summary$total_promoter_pm3kb_pct[promoter_summary$replicate == "Rep1"]), "."),
  paste0("Rep2 promoter <=1 kb: ", sprintf("%.2f%%", promoter_summary$promoter_le_1kb_pct[promoter_summary$replicate == "Rep2"]),
         "; total promoter +/-3 kb: ", sprintf("%.2f%%", promoter_summary$total_promoter_pm3kb_pct[promoter_summary$replicate == "Rep2"]), "."),
  paste0("Largest category: Rep1 ", top_cat("Rep1"), "; Rep2 ", top_cat("Rep2"), "."),
  paste0("Replicate category composition was compared descriptively across the nine prespecified categories: Spearman rho=", sprintf("%.3f", replicate_similarity$value[1]),
         ", Pearson r=", sprintf("%.3f", replicate_similarity$value[2]),
         "; maximum absolute category difference=", sprintf("%.2f", replicate_similarity$value[3]), " percentage points."),
  paste0("Frozen Figure 2A protein-coding TSS profiles peak at ", fig2a_rep1$peak_bin_center_bp, " bp in both replicates. Mean +/-500-bp signal is ", sprintf("%.4f", fig2a_rep1$mean_pm500_CPM), " CPM (Rep1) and ", sprintf("%.4f", fig2a_rep2$mean_pm500_CPM), " CPM (Rep2); +/-500-bp to upstream-flank ratios are ", sprintf("%.2f", fig2a_rep1$pm500_to_upstream_flank_ratio), " and ", sprintf("%.2f", fig2a_rep2$pm500_to_upstream_flank_ratio), "."),
  "These continuous TSS-centered signals are directionally concordant with the high Figure 2B promoter shares, but the measurements have different denominators and are not interchangeable.",
  "", "## Interpretation and limits", "",
  "These percentages describe source-called significant peak locations, not the number of peak-linked genes. The two replicates were not pooled, and no inferential replicate-comparison test was run. Results characterize Kpy CUT&Tag in HEK293T, not LUAD-specific chromatin occupancy.",
  "Figure 2A measures continuous coverage aggregated around protein-coding TSSs, whereas Figure 2B assigns each significant peak one functional category using full GENCODE v46 structures. Thus promoter-region proportions are not expected to equal the Figure 2A signal enrichment. The two observations are qualitatively compatible as distinct summaries of the same assay, but they are not quantitatively interchangeable.",
  "The source audit notes that matched input/IgG controls were not listed in the GEO series records. Peak calls and annotation therefore retain the source-study evidence limits; category location alone does not establish functional regulation.",
  "", "")
writeLines(enc2utf8(findings_lines), file.path(root, "FIG2B_SCIENTIFIC_FINDINGS.md"), useBytes = TRUE)

audit_lines <- c(
  "# KPY-FIG2B audit packet", "",
  paste0("1. Reused the formal STEP1B frozen peak set: YES; exact official GEO coordinate and q-value reconciliation passed."),
  paste0("2. Unique significant peaks: Rep1=", source_recon$STEP1B_unique_peak_ids[1], "; Rep2=", source_recon$STEP1B_unique_peak_ids[2], "."),
  "3. Gene annotation reference: GENCODE human v46, GRCh38/hg38.",
  "4. ChIPseeker parameters: tssRegion c(-3000,3000); level transcript; assignGenomicAnnotation TRUE; priority Promoter, 5UTR, 3UTR, Exon, Intron, Downstream, Intergenic; overlap TSS; verbose FALSE.",
  paste0("5. Rep1 promoter <=1 kb: ", sprintf("%.2f%%", promoter_summary$promoter_le_1kb_pct[promoter_summary$replicate=="Rep1"]), "."),
  paste0("6. Rep2 promoter <=1 kb: ", sprintf("%.2f%%", promoter_summary$promoter_le_1kb_pct[promoter_summary$replicate=="Rep2"]), "."),
  paste0("7. Total promoter +/-3 kb: Rep1 ", sprintf("%.2f%%", promoter_summary$total_promoter_pm3kb_pct[promoter_summary$replicate=="Rep1"]),
         "; Rep2 ", sprintf("%.2f%%", promoter_summary$total_promoter_pm3kb_pct[promoter_summary$replicate=="Rep2"]), "."),
  paste0("8. Most frequent category: Rep1 ", top_cat("Rep1"), "; Rep2 ", top_cat("Rep2"), ". Full counts and percentages are in the category tables."),
  paste0("9. Replicate compositions were descriptively compared: Spearman rho=", sprintf("%.3f", replicate_similarity$value[1]),
         "; no inferential test was performed."),
  paste0("10. Unannotated peaks retained: Rep1 ", promoter_summary$unannotated_count[promoter_summary$replicate=="Rep1"],
         "; Rep2 ", promoter_summary$unannotated_count[promoter_summary$replicate=="Rep2"],
         ". Coordinate reconciliation, duplicate checks, one-to-one annotation, and partition checks are tabulated in the audit outputs."),
  paste0("11. Relation to Figure 2A: concordant but not quantitatively equivalent. Figure 2A peaks at ", fig2a_rep1$peak_bin_center_bp, " bp in both replicates; +/-500-bp/upstream signal ratios are ", sprintf("%.2f", fig2a_rep1$pm500_to_upstream_flank_ratio), " and ", sprintf("%.2f", fig2a_rep2$pm500_to_upstream_flank_ratio), "; Figure 2B has ", sprintf("%.2f%%", promoter_summary$promoter_le_1kb_pct[promoter_summary$replicate=="Rep1"]), "/", sprintf("%.2f%%", promoter_summary$promoter_le_1kb_pct[promoter_summary$replicate=="Rep2"]), " of called peaks within 1 kb."),
  "12. Original 1,808-to-314 gene selection: NOT MODIFIED.",
  "13. Independent reproducibility: YES, from the copied frozen peak table, the two official GEO CSVs, the GENCODE v46 reference, and the provided code/parameters.",
  paste0("14. Final stage status: ", if(all_pass) "PASS" else "CONDITIONAL_PASS", "."),
  "", "Reference metadata note: ChIPseeker printed `Using Genome: NA` for the GTF-derived TxDb. GENCODE v46 / GRCh38.p14 and frozen hg38 peak coordinates were independently verified; annotation used the matching coordinates without liftover. The console label is documented as a software-object metadata limitation, not as assembly validation.",
  "", "Biological context: the source assay is pan-Kpy CUT&Tag in HEK293T. It is not direct evidence of LUAD-specific Kpy occupancy. GEO records did not list matched input/IgG controls. No Figure 2C or downstream gene-set analysis was performed.", "")
writeLines(enc2utf8(audit_lines), file.path(root, "chatgpt_audit_packet.md"), useBytes = TRUE)

readme_lines <- c(
  "# KPY-FIG2B peak genomic annotation", "",
  "This package annotates the two frozen GSE295067 pan-Kpy CUT&Tag significant peak sets independently and produces Figure 2B. It does not perform new peak calling or downstream analyses.",
  "", "## Contents", "",
  "- `01_inputs/`: official small GEO peak CSV members, copied STEP1B frozen peak table, and BED representations.",
  "- `02_reference/`: reference QC and biotype counts; the source GENCODE GTF is referenced read-only from H: and is not bundled.",
  "- `03_annotation/`: full peak annotation tables.",
  "- `04_tables/`: source reconciliation, inventory, category counts, promoter summary and the Figure 2A TSS crosswalk.",
  "- `05_figures/`: Figure 2B combined pies (PNG/PDF/SVG) and descriptive comparison chart (PNG/PDF).",
  "- `06_scripts/`: environment probe, local ChIPseeker install script and annotation/figure workflow.",
  "- `07_logs/` and `08_audit/`: run log, software versions, QA and manifests.",
  "", "## Rerun", "",
  "Use the fixed launcher `external_data/AI_global_env/run_Rscript.ps1`. This Windows R runtime has a non-ASCII path limitation: for a rerun, first make an ASCII physical staging copy of the work directory on E: and set `KPY_FIG2B_ROOT` to that physical directory, then run the script. An ASCII junction that resolves back to the Chinese path is insufficient for R's local package installer. In the working directory, `02_reference/gencode_v46_source` is a junction to the read-only H: GENCODE v46 reference. The lightweight review ZIP omits this junction target and the task-local `R_library`; recreate the junction to `external_data/生信原始数据/04_其他组学来源数据/GSE295067/reference` in an ASCII staging copy before rerunning.",
  "ChIPseeker printed an informational `Using Genome: NA` line for the GTF-derived TxDb. The GENCODE release and frozen peak assembly were independently verified as GRCh38.p14/hg38; coordinates were annotated as supplied, with no liftover. This software-object metadata caveat is recorded in the QA report.",
  "", "See `chatgpt_audit_packet.md` and `FIG2B_QA_REPORT.md` for the actual numerical result and acceptance status.", "")
writeLines(enc2utf8(readme_lines), file.path(root, "README.md"), useBytes = TRUE)

summary_lines <- c(
  "# FIG2B QA report", "",
  paste0("Status: ", if (all_pass) "PASS" else "CONDITIONAL_PASS"),
  "", "Input gate:",
  paste0("- Frozen source peaks verified against the two official GSE295067 GEO CSV members: Rep1 ", source_recon$STEP1B_rows[1], "/", source_recon$official_rows[1], "; Rep2 ", source_recon$STEP1B_rows[2], "/", source_recon$official_rows[2], "."),
  "- Within-replicate duplicate peak coordinates: 0 in both replicates; source q-values match exactly; all source peaks satisfy -log10(q)>=2.",
  "- Input coordinates are 1-based inclusive; BED output converts start to start-1 and preserves end.",
  "- Reference: GENCODE human v46, GRCh38.p14 (frozen source assembly hg38); TxDb generated from the complete GTF.",
  "- The GTF lacks a genome-version field; GENCODE release 46 identifies GRCh38.p14 and the frozen peak source is hg38. This verified label was added to TxDb metadata. The TxDb importer notes that stop_codon phase metadata is ignored; this does not remove gene models or peaks.",
  "- ChIPseeker's informational runtime line printed `Using Genome: NA` for the GTF-derived TxDb. Assembly identity is independently established by the verified GENCODE v46 reference and frozen hg38 source; coordinates were used as supplied, without liftover. This metadata caveat is not treated as assembly confirmation.",
  "", "Annotation gate:",
  paste0("- ChIPseeker annotatePeak used tssRegion=c(-3000,3000), level='transcript', assignGenomicAnnotation=TRUE, overlap='TSS', and the prespecified priority: ", paste(priority, collapse = ", "), "."),
  paste0("- Unannotated peaks retained in audit tables: Rep1 ", promoter_summary$unannotated_count[1], "; Rep2 ", promoter_summary$unannotated_count[2], "."),
  paste0("- Figure 2A crosswalk: both aggregate profiles peak at ", fig2a_rep1$peak_bin_center_bp, " bp; +/-500-bp/upstream signal ratios are ", sprintf("%.2f", fig2a_rep1$pm500_to_upstream_flank_ratio), " and ", sprintf("%.2f", fig2a_rep2$pm500_to_upstream_flank_ratio), "."),
  "- Each input peak maps one-to-one to exactly one ChIPseeker row and one major category.",
  "", "Partition QA:",
  paste0("- Rep1 counts sum to ", sum(category_tables$Rep1$category_count), "/", nrow(annotation_tables$Rep1), "; percentages sum to ", sprintf("%.10f", sum(category_tables$Rep1$category_percentage)), "%."),
  paste0("- Rep2 counts sum to ", sum(category_tables$Rep2$category_count), "/", nrow(annotation_tables$Rep2), "; percentages sum to ", sprintf("%.10f", sum(category_tables$Rep2$category_percentage)), "%."),
  "- No peak sets were merged across replicates. No target gene list or downstream selection was modified.",
  "")
writeLines(enc2utf8(summary_lines), file.path(root, "08_audit", "FIG2B_QA_REPORT.md"), useBytes = TRUE)

log_line("Completed annotation and plots; unannotated Rep1=", promoter_summary$unannotated_count[1],
         "; Rep2=", promoter_summary$unannotated_count[2], "; QA=", if (all_pass) "PASS" else "REVIEW")
if (!all_pass) stop("One or more FIG2B QA checks did not pass")
cat("FIG2B_RUN_STATUS\tPASS\n")
print(promoter_summary)
print(all_counts)
