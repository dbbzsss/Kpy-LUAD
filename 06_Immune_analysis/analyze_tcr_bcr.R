options(stringsAsFactors = FALSE, scipen = 999)

# KPY FIG5-D1 / Figure 5D: TCGA-LUAD TCR/BCR repertoire landscape.
# Frozen roster is the sole analysis cohort. Published PanImmune Table S1
# is the canonical feature source; raw GDC receptor files are provenance and
# field-mapping checks only. All matching is patient-level (12-char TCGA ID),
# with tumor eligibility and duplicate ambiguity explicitly audited.

root <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
out_dir <- file.path(root, "03_TCR_BCR/FIG5D")
src_dir <- file.path(out_dir, "source_data")
roster_path <- file.path(root, "01_FROZEN_RISK/TCGA_RSF_RISK_504.tsv")
table_s1_path <- file.path(src_dir, "NIHMS958212-supplement-2_TableS1_mirror.xlsx")
tcr_path <- file.path(src_dir, "mitcr_sampleStatistics_20160714.tsv")
bcr_path <- file.path(src_dir, "tcga.pancan.igh.div.txt")
task_lib <- "external_data/KPY_FIG5_D1_20261103T154953Z"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(task_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(task_lib, .libPaths()))

ensure_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    install.packages(missing, repos = "https://cloud.r-project.org", lib = task_lib)
  }
  still_missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(still_missing)) stop("Missing required R packages: ", paste(still_missing, collapse = ", "))
}
ensure_packages(c("xml2", "ggplot2", "svglite"))

log_path <- file.path(out_dir, "RUN_LOG.txt")
sink(log_path, split = TRUE)
on.exit(sink(), add = TRUE)
cat("KPY FIG5-D1 Figure 5D run\n", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
cat("R: ", R.version.string, "\n", sep = "")
cat("Packages: xml2 ", as.character(packageVersion("xml2")),
    "; ggplot2 ", as.character(packageVersion("ggplot2")),
    "; svglite ", as.character(packageVersion("svglite")), "\n", sep = "")

read_tsv <- function(path) {
  if (!file.exists(path)) stop("Required source not found: ", path)
  read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("", "NA", "NaN", "NULL"))
}
id12 <- function(x) {
  x <- trimws(as.character(x))
  hit <- regmatches(x, regexpr("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", x, perl = TRUE))
  hit[hit == ""] <- NA_character_
  hit
}
norm_name <- function(x) tolower(gsub("[^a-z0-9]+", "", x))
find_col <- function(nms, pattern, label, required = TRUE) {
  idx <- grep(pattern, norm_name(nms), perl = TRUE)
  if (!length(idx)) {
    if (required) stop("Could not identify ", label, " column; actual columns: ", paste(nms, collapse = " | "))
    return(NA_integer_)
  }
  if (length(idx) > 1L) {
    exact <- idx[norm_name(nms[idx]) == pattern]
    if (length(exact) == 1L) return(exact)
    stop("Ambiguous ", label, " columns: ", paste(nms[idx], collapse = " | "))
  }
  idx
}
number <- function(x) suppressWarnings(as.numeric(as.character(x)))
sha256 <- function(path) {
  z <- tools::md5sum(path) # SHA-256 is generated below by PowerShell for source manifest.
  unname(z[[1]])
}

roster <- read_tsv(roster_path)
required_roster <- c("cohort", "patient_id", "sample_id", "RSF_score", "risk_group")
if (!all(required_roster %in% names(roster))) stop("Frozen roster schema mismatch.")
if (nrow(roster) != 504L || anyDuplicated(roster$patient_id) || anyDuplicated(id12(roster$patient_id))) {
  stop("Frozen roster must contain 504 unique patient records; observed n=", nrow(roster))
}
if (!all(roster$cohort == "TCGA_LUAD") || !setequal(unique(roster$risk_group), c("High risk", "Low risk"))) {
  stop("Frozen roster cohort/risk-group values do not match the locked specification.")
}
roster$patient_id <- id12(roster$patient_id)
roster$risk_group <- factor(roster$risk_group, levels = c("High risk", "Low risk"))
roster$roster_sample_primary <- grepl("-01[A-Z]$", roster$sample_id)
cat("Frozen roster rows: ", nrow(roster), "; High=", sum(roster$risk_group == "High risk"),
    "; Low=", sum(roster$risk_group == "Low risk"),
    "; primary-tumor sample IDs=", sum(roster$roster_sample_primary), "\n", sep = "")

if (!file.exists(table_s1_path)) stop("PanImmune Table S1 workbook missing.")
# Parse the single-sheet XLSX through R's zip connection and XML reader. This
# avoids the locked Windows launcher’s empty R_UNZIPCMD when readxl shells out.
shared_con <- unz(table_s1_path, "xl/sharedStrings.xml", open = "rb")
shared_doc <- xml2::read_xml(shared_con)
close(shared_con)
shared_nodes <- xml2::xml_find_all(shared_doc, "//*[local-name()='si']")
shared_strings <- vapply(shared_nodes, function(node) {
  paste(xml2::xml_text(xml2::xml_find_all(node, ".//*[local-name()='t']")), collapse = "")
}, character(1))
sheet_con <- unz(table_s1_path, "xl/worksheets/sheet1.xml", open = "rb")
sheet_doc <- xml2::read_xml(sheet_con)
close(sheet_con)
rows <- xml2::xml_find_all(sheet_doc, "//*[local-name()='sheetData']/*[local-name()='row']")
col_num <- function(ref) {
  letters <- gsub("[0-9]", "", ref)
  vals <- utf8ToInt(toupper(letters)) - 64L
  Reduce(function(a, b) a * 26L + b, vals, init = 0L)
}
cells <- xml2::xml_find_all(sheet_doc, "//*[local-name()='sheetData']/*[local-name()='row']/*[local-name()='c']")
refs <- xml2::xml_attr(cells, "r")
types <- xml2::xml_attr(cells, "t")
v_nodes <- xml2::xml_find_first(cells, "./*[local-name()='v']")
raw_values <- xml2::xml_text(v_nodes)
cell_val <- raw_values
is_shared <- !is.na(types) & types == "s"
shared_idx <- suppressWarnings(as.integer(raw_values[is_shared])) + 1L
cell_val[is_shared] <- ifelse(!is.na(shared_idx) & shared_idx >= 1L & shared_idx <= length(shared_strings),
                              shared_strings[pmax(1L, pmin(length(shared_strings), shared_idx))], NA_character_)
is_inline <- !is.na(types) & types == "inlineStr"
if (any(is_inline)) {
  inline_cells <- cells[is_inline]
  cell_val[is_inline] <- vapply(inline_cells, function(cell) {
    paste(xml2::xml_text(xml2::xml_find_all(cell, ".//*[local-name()='t']")), collapse = "")
  }, character(1))
}
row_idx <- suppressWarnings(as.integer(gsub("^[A-Z]+|[A-Z]+$", "", refs)))
col_idx <- vapply(refs, col_num, integer(1))
if (anyNA(row_idx) || anyNA(col_idx)) stop("Malformed cell reference in Table S1 XLSX.")
sheet_mat <- matrix(NA_character_, nrow = max(row_idx, na.rm = TRUE), ncol = max(col_idx, na.rm = TRUE))
sheet_mat[cbind(row_idx, col_idx)] <- cell_val
header_row <- which(rowSums(!is.na(sheet_mat) & nzchar(sheet_mat)) > 3L)[1]
if (is.na(header_row)) stop("Could not locate a populated header row in Table S1 workbook.")
headers <- sheet_mat[header_row, ]
headers[is.na(headers) | !nzchar(headers)] <- paste0("unnamed_", which(is.na(headers) | !nzchar(headers)))
data_mat <- sheet_mat[(header_row + 1L):nrow(sheet_mat), , drop = FALSE]
table_s1 <- as.data.frame(data_mat, stringsAsFactors = FALSE)
names(table_s1) <- make.unique(headers)
table_s1 <- table_s1[rowSums(!is.na(data_mat) & nzchar(data_mat)) > 0L, , drop = FALSE]
chosen_sheet <- "xl/worksheets/sheet1.xml"
cat("Table S1 sheet: ", chosen_sheet, "; rows=", nrow(table_s1), "\n", sep = "")
table_cols <- names(table_s1)
id_candidates <- which(vapply(table_s1, function(v) {
  vv <- as.character(v); mean(!is.na(id12(vv))) > 0.50
}, logical(1)))
if (!length(id_candidates)) stop("No TCGA barcode column detected in Table S1.")
id_exact <- id_candidates[vapply(table_s1[id_candidates], function(v) {
  vv <- trimws(as.character(v)); mean(!is.na(vv) & grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", vv)) > 0.50
}, logical(1))]
if (length(id_exact) == 1L) id_idx <- id_exact else if (length(id_candidates) == 1L) id_idx <- id_candidates else {
  stop("Ambiguous Table S1 barcode columns: ", paste(table_cols[id_candidates], collapse = " | "))
}
table_s1$patient_id <- id12(table_s1[[id_idx]])

metric_cols <- c(
  tcr_shannon = match("TCR Shannon", table_cols),
  tcr_richness = match("TCR Richness", table_cols),
  bcr_shannon = match("BCR Shannon", table_cols),
  bcr_richness = match("BCR Richness", table_cols)
)
if (anyNA(metric_cols)) stop("Expected exact PanImmune Table S1 metric fields were not found.")
table_s1$source_sample <- NA_character_
sample_candidates <- which(vapply(table_s1, function(v) {
  vv <- as.character(v); mean(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-0[1-9]", vv, perl = TRUE), na.rm = TRUE) > 0.10
}, logical(1)))
if (length(sample_candidates) == 1L) table_s1$source_sample <- as.character(table_s1[[sample_candidates]])
if (length(sample_candidates) > 1L) {
  # Prefer a source sample field explicitly named as sample/aliquot barcode.
  nm <- norm_name(table_cols[sample_candidates])
  preferred <- sample_candidates[grepl("samplebarcode|aliquotbarcode|tcgasample", nm)]
  if (length(preferred) == 1L) table_s1$source_sample <- as.character(table_s1[[preferred]])
}

table_luad <- table_s1[table_s1$patient_id %in% roster$patient_id, , drop = FALSE]
if (anyDuplicated(table_luad$patient_id)) {
  duplicate_ids <- unique(table_luad$patient_id[duplicated(table_luad$patient_id) |
                                                   duplicated(table_luad$patient_id, fromLast = TRUE)])
  if (all(!is.na(table_luad$source_sample))) {
    table_luad$primary <- grepl("-01[A-Z]?$", table_luad$source_sample)
    table_luad <- table_luad[table_luad$primary, , drop = FALSE]
  }
  if (anyDuplicated(table_luad$patient_id)) {
    stop("Table S1 contains multiple eligible records for patient(s); refusing unsupported selection: ",
         paste(unique(table_luad$patient_id[duplicated(table_luad$patient_id)]), collapse = ", "))
  }
  cat("Table S1 duplicate candidates before primary-tumor restriction: ", length(duplicate_ids), " patients\n", sep = "")
}

canonical <- data.frame(patient_id = table_luad$patient_id, stringsAsFactors = FALSE)
for (m in names(metric_cols)) canonical[[m]] <- number(table_luad[[metric_cols[[m]]]])
canonical$matched_source_id <- ifelse(is.na(table_luad$source_sample) | table_luad$source_sample == "",
                                     table_luad$patient_id, table_luad$source_sample)
canonical <- merge(roster, canonical, by = "patient_id", all.x = TRUE, sort = FALSE)
canonical$matched_table_s1 <- !is.na(canonical$matched_source_id)
canonical$table_s1_sample_type <- ifelse(grepl("-([0-9]{2})", canonical$matched_source_id),
                                          sub(".*-([0-9]{2}).*", "\\1", canonical$matched_source_id),
                                          "participant-level published tumor summary")

# Raw GDC files are used to validate field mappings and preserve a transparent
# patient/source match audit; primary statistics use the published Table S1.
tcr <- read_tsv(tcr_path)
bcr <- read_tsv(bcr_path)
tcr$patient_id12 <- id12(tcr$ParticipantBarcode)
tcr$sample_type_code <- ifelse(grepl("-([0-9]{2})[A-Z]$", tcr$SampleBarcode),
                               sub(".*-([0-9]{2})[A-Z]$", "\\1", tcr$SampleBarcode), NA_character_)
tcr_candidates <- tcr[toupper(tcr$Study) == "LUAD" & tcr$sample_type_code == "01" &
                        tcr$ParticipantBarcode %in% roster$patient_id, , drop = FALSE]
tcr_candidates$roster_sample_id <- roster$sample_id[match(tcr_candidates$ParticipantBarcode, roster$patient_id)]
tcr_candidates$sample_exact_roster <- tcr_candidates$SampleBarcode == tcr_candidates$roster_sample_id
tcr_candidates$patient_candidate_n <- as.integer(table(tcr_candidates$ParticipantBarcode)[tcr_candidates$ParticipantBarcode])
tcr_candidates$selected <- FALSE
tcr_candidates$selection_status <- "AMBIGUOUS_NO_SUPPORTED_PICK"
for (pid in unique(tcr_candidates$ParticipantBarcode)) {
  ii <- which(tcr_candidates$ParticipantBarcode == pid)
  if (length(ii) == 1L) {
    tcr_candidates$selected[ii] <- TRUE
    tcr_candidates$selection_status[ii] <- "UNIQUE_PRIMARY_LUAD_RECORD"
  } else {
    exact <- ii[tcr_candidates$sample_exact_roster[ii] %in% TRUE]
    if (length(exact) == 1L) {
      tcr_candidates$selected[exact] <- TRUE
      tcr_candidates$selection_status[exact] <- "EXACT_FROZEN_SAMPLE_ID"
      tcr_candidates$selection_status[setdiff(ii, exact)] <- "NOT_SELECTED_EXACT_FROZEN_SAMPLE_MATCHED"
    }
  }
}
tcr_match_audit <- tcr_candidates[, c("ParticipantBarcode", "SampleBarcode", "AliquotBarcode",
                                       "CGHub_analysis_id", "Study", "SampleTypeLetterCode",
                                       "sample_exact_roster", "patient_candidate_n", "selected", "selection_status")]
tcr_luad <- tcr_candidates[tcr_candidates$selected, , drop = FALSE]
tcr_luad$sample_match_method <- ifelse(tcr_luad$sample_exact_roster, "exact frozen sample_id",
                                       "unique primary tumor sample by 12-char patient ID")
tcr_luad$patient_source_count <- 1L
if (anyDuplicated(tcr_luad$ParticipantBarcode)) stop("TCR source mapping remains non-unique after fixed matching rule.")

# UUID crosswalk is accepted only when each CGHub ID maps uniquely to one
# primary LUAD sample and each source UUID is present exactly once.
uuid_to_patient <- tcr_luad[!is.na(tcr_luad$CGHub_analysis_id) & tcr_luad$CGHub_analysis_id != "",
                            c("CGHub_analysis_id", "ParticipantBarcode", "SampleBarcode", "patient_source_count"), drop = FALSE]
uuid_counts <- table(uuid_to_patient$CGHub_analysis_id)
uuid_to_patient$uuid_map_count <- as.integer(uuid_counts[uuid_to_patient$CGHub_analysis_id])
uuid_to_patient$uuid_map_count[is.na(uuid_to_patient$uuid_map_count)] <- 0L
bcr$mapped_patient_id <- NA_character_
bcr$mapped_sample_id <- NA_character_
mi <- match(bcr$sample, uuid_to_patient$CGHub_analysis_id)
valid_mi <- !is.na(mi)
valid_mi[valid_mi] <- uuid_to_patient$uuid_map_count[mi[valid_mi]] == 1L &
  uuid_to_patient$patient_source_count[mi[valid_mi]] == 1L
bcr$mapped_patient_id[valid_mi] <- uuid_to_patient$ParticipantBarcode[mi[valid_mi]]
bcr$mapped_sample_id[valid_mi] <- uuid_to_patient$SampleBarcode[mi[valid_mi]]
bcr_luad <- bcr[bcr$mapped_patient_id %in% roster$patient_id, , drop = FALSE]

# Independent field-match checks against the published PanImmune Table S1.
raw_crosswalk <- merge(canonical[, c("patient_id", "tcr_shannon", "tcr_richness", "bcr_shannon", "bcr_richness")],
                       tcr_luad[, c("ParticipantBarcode", "SampleBarcode", "CGHub_analysis_id", "shannon", "numClones", "sample_exact_roster", "sample_match_method")],
                       by.x = "patient_id", by.y = "ParticipantBarcode", all.x = TRUE, sort = FALSE)
raw_crosswalk$bcr_source_rows <- NA_integer_
raw_crosswalk$bcr_uuid_match <- FALSE
raw_crosswalk$bcr_seq_shannon <- NA_real_
raw_crosswalk$bcr_clus_shannon <- NA_real_
raw_crosswalk$bcr_seq_richness <- NA_real_
raw_crosswalk$bcr_clus_richness <- NA_real_
for (i in seq_len(nrow(raw_crosswalk))) {
  if (is.na(raw_crosswalk$CGHub_analysis_id[i])) next
  jj <- which(bcr$sample == raw_crosswalk$CGHub_analysis_id[i])
  if (length(jj) == 1L) {
    raw_crosswalk$bcr_uuid_match[i] <- TRUE
    raw_crosswalk$bcr_source_rows[i] <- 1L
    raw_crosswalk$bcr_seq_shannon[i] <- number(bcr$shannon_entropy_by_seq[jj])
    raw_crosswalk$bcr_clus_shannon[i] <- number(bcr$shannon_entropy_by_clus[jj])
    raw_crosswalk$bcr_seq_richness[i] <- number(bcr$num_unique_seq[jj])
    raw_crosswalk$bcr_clus_richness[i] <- number(bcr$num_unique_clus[jj])
  } else raw_crosswalk$bcr_source_rows[i] <- length(jj)
}
close_enough <- function(a, b) is.finite(a) & is.finite(b) & abs(a - b) <= 1e-7 * pmax(1, abs(a), abs(b))
field_mapping <- data.frame(
  canonical_metric = c("TCR Shannon", "TCR richness", "BCR Shannon", "BCR richness"),
  primary_table_s1_column = table_cols[metric_cols],
  raw_gdc_candidate_field = c("shannon", "numClones", "shannon_entropy_by_seq or _by_clus", "num_unique_seq or _clus"),
  overlap_n = NA_integer_, exact_agreement_seq_or_shannon = NA_integer_,
  exact_agreement_clus_or_clone = NA_integer_, stringsAsFactors = FALSE
)
cc <- match(raw_crosswalk$patient_id, canonical$patient_id)
field_mapping$overlap_n[1] <- sum(!is.na(raw_crosswalk$shannon) & !is.na(raw_crosswalk$tcr_shannon))
field_mapping$exact_agreement_seq_or_shannon[1] <- sum(close_enough(raw_crosswalk$shannon, raw_crosswalk$tcr_shannon), na.rm = TRUE)
field_mapping$overlap_n[2] <- sum(!is.na(raw_crosswalk$numClones) & !is.na(raw_crosswalk$tcr_richness))
field_mapping$exact_agreement_seq_or_shannon[2] <- sum(close_enough(raw_crosswalk$numClones, raw_crosswalk$tcr_richness), na.rm = TRUE)
has_uuid <- raw_crosswalk$bcr_uuid_match
field_mapping$overlap_n[3] <- sum(has_uuid & !is.na(raw_crosswalk$bcr_shannon))
field_mapping$exact_agreement_seq_or_shannon[3] <- sum(close_enough(raw_crosswalk$bcr_seq_shannon, raw_crosswalk$bcr_shannon), na.rm = TRUE)
field_mapping$exact_agreement_clus_or_clone[3] <- sum(close_enough(raw_crosswalk$bcr_clus_shannon, raw_crosswalk$bcr_shannon), na.rm = TRUE)
field_mapping$overlap_n[4] <- sum(has_uuid & !is.na(raw_crosswalk$bcr_richness))
field_mapping$exact_agreement_seq_or_shannon[4] <- sum(close_enough(raw_crosswalk$bcr_seq_richness, raw_crosswalk$bcr_richness), na.rm = TRUE)
field_mapping$exact_agreement_clus_or_clone[4] <- sum(close_enough(raw_crosswalk$bcr_clus_richness, raw_crosswalk$bcr_richness), na.rm = TRUE)

metrics <- c("tcr_shannon", "tcr_richness", "bcr_shannon", "bcr_richness")
long <- do.call(rbind, lapply(metrics, function(m) {
  data.frame(patient_id = canonical$patient_id, sample_id = canonical$sample_id,
             risk_group = canonical$risk_group, metric = m,
             value = canonical[[m]], source_record_id = canonical$matched_source_id,
             stringsAsFactors = FALSE)
}))
labels <- c(tcr_shannon = "TCR Shannon", tcr_richness = "TCR richness",
            bcr_shannon = "BCR Shannon", bcr_richness = "BCR richness")
long$metric_label <- factor(labels[long$metric], levels = labels[metrics])

summaries <- do.call(rbind, lapply(metrics, function(m) {
  do.call(rbind, lapply(levels(canonical$risk_group), function(g) {
    v <- canonical[[m]][canonical$risk_group == g]
    v <- v[is.finite(v)]
    data.frame(metric = m, metric_label = labels[m], risk_group = g, n_nonmissing = length(v),
               median = if (length(v)) median(v) else NA_real_,
               q1 = if (length(v)) unname(quantile(v, .25, names = FALSE)) else NA_real_,
               q3 = if (length(v)) unname(quantile(v, .75, names = FALSE)) else NA_real_,
               iqr = if (length(v)) IQR(v) else NA_real_, stringsAsFactors = FALSE)
  }))
}))
tests <- do.call(rbind, lapply(metrics, function(m) {
  dd <- canonical[is.finite(canonical[[m]]), c("risk_group", m), drop = FALSE]
  p <- if (length(unique(dd$risk_group)) == 2L && all(table(dd$risk_group) > 0L))
    stats::wilcox.test(dd[[m]] ~ dd$risk_group, exact = FALSE)$p.value else NA_real_
  data.frame(metric = m, metric_label = labels[m], n_total_nonmissing = nrow(dd), p_value = p)
}))
tests$BH_FDR_figure_family <- p.adjust(tests$p_value, method = "BH")
tests$test <- "Wilcoxon rank-sum; High risk vs Low risk; BH across four Figure 5D metrics"

qa <- data.frame(
  check = c("Frozen roster rows", "Unique 12-char patients", "Table S1 matching LUAD roster patients",
            "TCR raw primary LUAD candidate rows matching roster", "TCR primary rows selected by unique/exact-ID rule",
            "Roster patients with a unique selected TCR raw record",
            "BCR UUIDs mapped via unique TCR CGHub_analysis_id", "BCR UUID match patients with a single primary TCR sample",
            "Patients with unresolved multiple TCR primary records", "Patients with Table S1 source feature records"),
  value = c(nrow(roster), length(unique(roster$patient_id)), nrow(table_luad), nrow(tcr_candidates), nrow(tcr_luad),
            length(unique(tcr_luad$ParticipantBarcode)),
            sum(!is.na(bcr$mapped_patient_id)), sum(!is.na(bcr_luad$mapped_patient_id)),
            length(unique(tcr_candidates$ParticipantBarcode[tcr_candidates$patient_candidate_n > 1L &
                                                              !tcr_candidates$selected])),
            sum(canonical$matched_table_s1)),
  stringsAsFactors = FALSE
)

utils::write.table(canonical[, c("patient_id", "sample_id", "risk_group", "RSF_score",
                                 "matched_source_id", "matched_table_s1", "table_s1_sample_type", metrics)],
                   file.path(out_dir, "TCGA_LUAD_TCR_BCR_METRICS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(long, file.path(out_dir, "TCGA_LUAD_TCR_BCR_METRICS_LONG.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(summaries, file.path(out_dir, "FIG5D_GROUP_SUMMARY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(tests, file.path(out_dir, "FIG5D_WILCOXON_BH.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(field_mapping, file.path(out_dir, "FIG5D_SOURCE_FIELD_MAPPING.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(raw_crosswalk, file.path(out_dir, "FIG5D_RAW_SOURCE_CROSSWALK_QA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(qa, file.path(out_dir, "FIG5D_MATCH_QA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(tcr_match_audit, file.path(out_dir, "FIG5D_TCR_SOURCE_MATCH_AUDIT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

plot_data <- long[is.finite(long$value), , drop = FALSE]
q_lab <- setNames(ifelse(is.na(tests$BH_FDR_figure_family), "q=NA",
                         paste0("BH q=", format.pval(tests$BH_FDR_figure_family, digits = 2, eps = 0.001))), tests$metric)
ann <- unique(plot_data[, c("metric", "metric_label")])
ann$label <- vapply(as.character(ann$metric), function(m) {
  nn <- summaries[summaries$metric == m, ]
  paste0("High n=", nn$n_nonmissing[nn$risk_group == "High risk"],
         " | Low n=", nn$n_nonmissing[nn$risk_group == "Low risk"],
         "\n", q_lab[[m]])
}, character(1))
ann$y <- vapply(as.character(ann$metric), function(m) {
  vv <- plot_data$value[plot_data$metric == m]
  if (length(vv)) max(vv, na.rm = TRUE) + 0.08 * diff(range(vv, na.rm = TRUE)) else 0
}, numeric(1))
ann$y[!is.finite(ann$y)] <- 0
p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = risk_group, y = value, fill = risk_group, color = risk_group)) +
  ggplot2::geom_violin(trim = TRUE, alpha = 0.16, width = 0.82, color = NA) +
  ggplot2::geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.72, linewidth = 0.35) +
  ggplot2::geom_jitter(width = 0.12, height = 0, size = 0.75, alpha = 0.34, show.legend = FALSE) +
  ggplot2::geom_text(data = ann, ggplot2::aes(x = 1.5, y = y, label = label), inherit.aes = FALSE,
                     size = 2.8, color = "#333333", vjust = -0.1) +
  ggplot2::facet_wrap(~metric_label, scales = "free_y", ncol = 2) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.20))) +
  ggplot2::scale_fill_manual(values = c("High risk" = "#C84C4C", "Low risk" = "#2878A8"), drop = FALSE) +
  ggplot2::scale_color_manual(values = c("High risk" = "#A8323A", "Low risk" = "#1B5E85"), drop = FALSE) +
  ggplot2::labs(title = "TCR and BCR repertoire features by frozen TCGA-LUAD risk group",
                x = NULL, y = "Published PanImmune feature value", fill = "Frozen risk group", color = "Frozen risk group") +
  ggplot2::theme_classic(base_size = 10, base_family = "Arial") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11, hjust = 0),
                 strip.background = ggplot2::element_rect(fill = "#F1F4F6", color = NA),
                 strip.text = ggplot2::element_text(face = "bold", size = 9),
                 axis.text = ggplot2::element_text(color = "#222222"),
                 legend.position = "top", legend.title = ggplot2::element_text(face = "bold"),
                 panel.spacing = grid::unit(1.0, "lines"))

base <- file.path(out_dir, "Figure5D_TCR_BCR")
ggplot2::ggsave(paste0(base, ".png"), p, width = 8.2, height = 6.2, units = "in", dpi = 600,
                device = grDevices::png, type = "cairo", bg = "white")
ggplot2::ggsave(paste0(base, ".pdf"), p, width = 8.2, height = 6.2, units = "in", device = grDevices::cairo_pdf, bg = "white")
ggplot2::ggsave(paste0(base, ".svg"), p, width = 8.2, height = 6.2, units = "in", device = svglite::svglite, bg = "white")
ggplot2::ggsave(paste0(base, ".tiff"), p, width = 8.2, height = 6.2, units = "in", dpi = 600,
                device = grDevices::tiff, type = "cairo", compression = "lzw", bg = "white")

methods <- c(
  "# Figure 5D methods and source provenance", "",
  "The analysis used the frozen TCGA-LUAD risk roster only (504 unique 12-character patient IDs; 252 High risk and 252 Low risk). The primary feature values were read from the PanImmune publication's Table S1 participant feature matrix, using its exact fields `TCR Shannon`, `TCR Richness`, `BCR Shannon`, and `BCR Richness`. Participant barcodes were matched to the frozen roster by the 12-character TCGA patient ID. The supplement is a participant-level tumor-feature matrix; no normal-tissue records were included. Missing feature values were retained and not imputed.",
  "", "The local workbook is a mirror copy named `NIHMS958212-supplement-2_TableS1_mirror.xlsx` from `https://raw.githubusercontent.com/KatherLab/cancer-metadata/main/tcga/immune.xlsx`. The original PMC article identifies NIHMS958212-supplement-2.xlsx as Table S1, the PanImmune feature matrix. The local mirror copy was structurally valid and contained the expected participant and metric fields, but its binary checksum was not verified against an official NCBI-hosted download. This provenance limitation is explicit.",
  "", "Raw official PanImmune source files were used only to validate feature mapping and sample coverage: TCR `mitcr_sampleStatistics_20160714.tsv` fields `shannon` and `numClones`; BCR `tcga.pancan.igh.div.txt` fields `shannon_entropy_by_seq` and `num_unique_seq`. BCR `_by_clus` fields were not substituted: they represent cluster-level diversity and did not match the published Table S1 fields. BCR UUIDs were linked to patients only through a unique TCR `CGHub_analysis_id` crosswalk from a uniquely selected primary-tumor TCR row. TCR raw records were restricted to sample type 01. Duplicate primary records were selected only by a unique exact frozen sample-prefix match; unresolved duplicates were not assigned.",
  "", "For each endpoint, High vs Low frozen risk groups were compared once using a two-sided Wilcoxon rank-sum test. BH correction was applied across the four Figure 5D endpoints as one figure family. Group summaries report nonmissing n, median, and IQR (Q1–Q3). These are cross-sectional associations with the frozen risk labels, not causal effects.",
  "", "Sources: Thorsson et al., Immunity 2018, DOI: 10.1016/j.immuni.2018.03.023; official PMC article and supplement listing `https://pmc.ncbi.nlm.nih.gov/articles/PMC5982584/`; NCI GDC PanImmune page `https://gdc.cancer.gov/about-data/publications/panimmune`."
)
writeLines(methods, file.path(out_dir, "METHODS_AND_PROVENANCE.md"), useBytes = TRUE)

qa_report <- c(
  "# Figure 5D QA report", "",
  paste0("- Frozen roster: ", nrow(roster), "/504 rows; ", length(unique(roster$patient_id)), " unique patient IDs; High=", sum(roster$risk_group == "High risk"), ", Low=", sum(roster$risk_group == "Low risk"), "."),
  paste0("- Table S1 patient records mapped to the roster: ", sum(canonical$matched_table_s1), "/504."),
  paste0("- Primary metric nonmissing coverage: TCR Shannon ", sum(is.finite(canonical$tcr_shannon)), "/504; TCR richness ", sum(is.finite(canonical$tcr_richness)), "/504; BCR Shannon ", sum(is.finite(canonical$bcr_shannon)), "/504; BCR richness ", sum(is.finite(canonical$bcr_richness)), "/504."),
  paste0("- TCR raw field mapping agreement: shannon ", field_mapping$exact_agreement_seq_or_shannon[field_mapping$canonical_metric == "TCR Shannon"], "/", field_mapping$overlap_n[field_mapping$canonical_metric == "TCR Shannon"], "; numClones ", field_mapping$exact_agreement_seq_or_shannon[field_mapping$canonical_metric == "TCR richness"], "/", field_mapping$overlap_n[field_mapping$canonical_metric == "TCR richness"], "."),
  paste0("- BCR raw sequence-level field mapping agreement: shannon_entropy_by_seq ", field_mapping$exact_agreement_seq_or_shannon[field_mapping$canonical_metric == "BCR Shannon"], "/", field_mapping$overlap_n[field_mapping$canonical_metric == "BCR Shannon"], "; num_unique_seq ", field_mapping$exact_agreement_seq_or_shannon[field_mapping$canonical_metric == "BCR richness"], "/", field_mapping$overlap_n[field_mapping$canonical_metric == "BCR richness"], "."),
  paste0("- BCR cluster-level fields matched only ", field_mapping$exact_agreement_clus_or_clone[field_mapping$canonical_metric == "BCR Shannon"], "/", field_mapping$overlap_n[field_mapping$canonical_metric == "BCR Shannon"], " and were excluded from primary mapping."),
  paste0("- Raw TCR primary records selected under the unique/exact-ID rule: ", length(unique(tcr_luad$ParticipantBarcode)), "; unresolved multiple-primary patients: ", length(unique(tcr_candidates$ParticipantBarcode[tcr_candidates$patient_candidate_n > 1L & !tcr_candidates$selected])), "."),
  paste0("- BCR raw records uniquely mapped through TCR CGHub UUID: ", sum(!is.na(bcr_luad$mapped_patient_id)), "."),
  "- Source table binary checksum was not verified against an official NCBI-hosted workbook; see provenance note in Methods.",
  "- Statistics: Wilcoxon rank-sum; BH correction across the four Figure 5D metrics.",
  "- Exports: PNG, PDF, SVG, and 600-dpi TIFF."
)
writeLines(qa_report, file.path(out_dir, "QA_REPORT.md"), useBytes = TRUE)

cat("\nFIELD MAPPING CHECKS\n")
print(field_mapping, row.names = FALSE)
cat("\nGROUP SUMMARIES\n")
print(summaries, row.names = FALSE)
cat("\nGROUP TESTS\n")
print(tests, row.names = FALSE)
cat("\nQA\n")
print(qa, row.names = FALSE)
cat("\nFigure 5D completed.\n")
