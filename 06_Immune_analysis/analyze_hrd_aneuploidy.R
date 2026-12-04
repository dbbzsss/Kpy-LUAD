options(stringsAsFactors = FALSE, scipen = 999)

# KPY FIG5-D1 / Figure 5E: TCGA-LUAD aneuploidy and HRD.
# The frozen 504-patient roster is the sole analysis cohort. Official GDC
# PanImmune files provide AS and HRD fields; only primary-tumor samples are
# eligible. Matching is by 12-character participant barcode, with exact
# frozen-sample preference and no arbitrary duplicate resolution.

root <- "external_data/KPY_FIG5_D1_TCGA_IMMUNE_LANDSCAPE_20261103T154953Z"
out_dir <- file.path(root, "04_GENOMIC_INSTABILITY/FIG5E")
src_dir <- file.path(out_dir, "source_data")
roster_path <- file.path(root, "01_FROZEN_RISK/TCGA_RSF_RISK_504.tsv")
absolute_path <- file.path(src_dir, "ABSOLUTE_scores.tsv")
hrd_path <- file.path(src_dir, "TCGA.HRD_withSampleID.txt")
table_s1_path <- file.path(root, "03_TCR_BCR/FIG5D/source_data/NIHMS958212-supplement-2_TableS1_mirror.xlsx")
task_lib <- "external_data/KPY_FIG5_D1_20261103T154953Z"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(task_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(task_lib, .libPaths()))

ensure_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org", lib = task_lib)
  still_missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(still_missing)) stop("Missing required R packages: ", paste(still_missing, collapse = ", "))
}
ensure_packages(c("xml2", "ggplot2", "svglite"))

log_path <- file.path(out_dir, "RUN_LOG.txt")
sink(log_path, split = TRUE)
on.exit(sink(), add = TRUE)
cat("KPY FIG5-D1 Figure 5E run\n", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
cat("R: ", R.version.string, "\n", sep = "")

read_tsv <- function(path) {
  if (!file.exists(path)) stop("Required source not found: ", path)
  read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("", "NA", "NaN", "NULL"), row.names = NULL)
}
id12 <- function(x) {
  x <- trimws(as.character(x))
  hit <- regmatches(x, regexpr("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", x, perl = TRUE))
  hit[hit == ""] <- NA_character_
  hit
}
number <- function(x) suppressWarnings(as.numeric(as.character(x)))
col_num <- function(ref) {
  letters <- gsub("[0-9]", "", ref)
  vals <- utf8ToInt(toupper(letters)) - 64L
  Reduce(function(a, b) a * 26L + b, vals, init = 0L)
}
read_xlsx_sheet1 <- function(path) {
  sc <- unz(path, "xl/sharedStrings.xml", open = "rb"); sdoc <- xml2::read_xml(sc); close(sc)
  shared_nodes <- xml2::xml_find_all(sdoc, "//*[local-name()='si']")
  shared <- vapply(shared_nodes, function(node) paste(xml2::xml_text(xml2::xml_find_all(node, ".//*[local-name()='t']")), collapse = ""), character(1))
  wc <- unz(path, "xl/worksheets/sheet1.xml", open = "rb"); wdoc <- xml2::read_xml(wc); close(wc)
  cells <- xml2::xml_find_all(wdoc, "//*[local-name()='sheetData']/*[local-name()='row']/*[local-name()='c']")
  refs <- xml2::xml_attr(cells, "r"); types <- xml2::xml_attr(cells, "t")
  vnodes <- xml2::xml_find_first(cells, "./*[local-name()='v']")
  vals <- xml2::xml_text(vnodes)
  iss <- !is.na(types) & types == "s"
  si <- suppressWarnings(as.integer(vals[iss])) + 1L
  vals[iss] <- ifelse(!is.na(si) & si >= 1L & si <= length(shared), shared[pmax(1L, pmin(length(shared), si))], NA_character_)
  ii <- !is.na(types) & types == "inlineStr"
  if (any(ii)) vals[ii] <- vapply(cells[ii], function(cell) paste(xml2::xml_text(xml2::xml_find_all(cell, ".//*[local-name()='t']")), collapse = ""), character(1))
  ri <- suppressWarnings(as.integer(gsub("^[A-Z]+|[A-Z]+$", "", refs)))
  ci <- vapply(refs, col_num, integer(1))
  mat <- matrix(NA_character_, nrow = max(ri), ncol = max(ci))
  mat[cbind(ri, ci)] <- vals
  hdr <- which(rowSums(!is.na(mat) & nzchar(mat)) > 3L)[1]
  if (is.na(hdr)) stop("Could not detect Table S1 header.")
  nms <- mat[hdr, ]; nms[is.na(nms) | !nzchar(nms)] <- paste0("unnamed_", which(is.na(nms) | !nzchar(nms)))
  dat <- mat[(hdr + 1L):nrow(mat), , drop = FALSE]
  df <- as.data.frame(dat, stringsAsFactors = FALSE); names(df) <- make.unique(nms)
  df[rowSums(!is.na(dat) & nzchar(dat)) > 0L, , drop = FALSE]
}

roster <- read_tsv(roster_path)
if (nrow(roster) != 504L || anyDuplicated(id12(roster$patient_id))) stop("Frozen roster must have 504 unique patients.")
roster$patient_id <- id12(roster$patient_id)
roster$risk_group <- factor(roster$risk_group, levels = c("High risk", "Low risk"))
if (!all(roster$cohort == "TCGA_LUAD") || !setequal(unique(roster$risk_group), c("High risk", "Low risk"))) stop("Frozen roster cohort/group fields do not match.")
cat("Frozen roster rows: ", nrow(roster), "; High=", sum(roster$risk_group == "High risk"),
    "; Low=", sum(roster$risk_group == "Low risk"), "\n", sep = "")

absolute <- read_tsv(absolute_path)
hrd <- read_tsv(hrd_path)
# ABSOLUTE_scores.tsv has one more data field than its header: the first
# (unnamed) field is the sample barcode, followed by the actual `AS` metric.
# Identify the barcode column from its contents so the source schema is explicit.
abs_id_indices <- which(vapply(absolute, function(x) {
  any(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}", as.character(x)))
}, logical(1)))
if (length(abs_id_indices) != 1L) stop("Could not uniquely identify ABSOLUTE sample-barcode column.")
absolute$sample_raw <- as.character(absolute[[abs_id_indices[1]]])
absolute$patient_id <- id12(absolute$sample_raw)
absolute$sample_type_code <- ifelse(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}", absolute$sample_raw),
                                    sub("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-([0-9]{2}).*", "\\1", absolute$sample_raw), NA_character_)
if (!"AS" %in% names(absolute)) stop("ABSOLUTE source lacks actual expected field AS.")
absolute$value <- number(absolute$AS)
hrd$sample_raw <- as.character(hrd$sampleID)
hrd$patient_id <- id12(hrd$sample_raw)
hrd$sample_type_code <- ifelse(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}", hrd$sample_raw),
                                sub("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-([0-9]{2}).*", "\\1", hrd$sample_raw), NA_character_)
if (!"HRD" %in% names(hrd)) stop("HRD source lacks actual expected field HRD.")
hrd$value <- number(hrd$HRD)

select_patient_sources <- function(df, metric_name) {
  cand <- df[!is.na(df$patient_id) & df$patient_id %in% roster$patient_id & df$sample_type_code == "01", , drop = FALSE]
  # Collapse only exact duplicate rows for the same sample/value; conflicting
  # or distinct primary tumor samples remain ambiguous unless frozen sample ID
  # identifies exactly one sample-level record.
  cand$roster_sample_id <- roster$sample_id[match(cand$patient_id, roster$patient_id)]
  cand$frozen_sample_prefix <- substr(cand$roster_sample_id, 1, 15)
  cand$exact_frozen_sample <- startsWith(cand$sample_raw, cand$frozen_sample_prefix)
  cand$duplicate_exact_key <- duplicated(cand[c("patient_id", "sample_raw", "value")])
  cand$collapsed_duplicate <- cand$duplicate_exact_key
  cand_use <- cand[!cand$duplicate_exact_key, , drop = FALSE]
  chosen <- vector("list", nrow(roster))
  audit <- vector("list", nrow(roster))
  for (i in seq_len(nrow(roster))) {
    pid <- roster$patient_id[i]
    ii <- which(cand_use$patient_id == pid)
    status <- "NO_PRIMARY_TUMOR_SOURCE_RECORD"
    idx <- integer()
    method <- NA_character_
    if (length(ii) == 1L) {
      idx <- ii; status <- "UNIQUE_PRIMARY_TUMOR_RECORD"; method <- "12-char patient + unique primary tumor source"
    } else if (length(ii) > 1L) {
      exact <- ii[cand_use$exact_frozen_sample[ii] %in% TRUE]
      if (length(exact) == 1L) {
        idx <- exact; status <- "RESOLVED_BY_EXACT_FROZEN_SAMPLE_ID"; method <- "exact 15-char sample prefix from frozen roster"
      } else status <- "AMBIGUOUS_MULTIPLE_PRIMARY_SOURCES_NO_PICK"
    }
    val <- if (length(idx)) cand_use$value[idx] else NA_real_
    sid <- if (length(idx)) cand_use$sample_raw[idx] else NA_character_
    chosen[[i]] <- data.frame(patient_id = pid, value = val, matched_source_sample = sid,
                              match_status = status, match_method = method, source_candidate_n = length(ii),
                              source_metric = metric_name, stringsAsFactors = FALSE)
    candidate_ids <- if (length(ii)) paste(cand_use$sample_raw[ii], collapse = ";") else NA_character_
    audit[[i]] <- data.frame(patient_id = pid, roster_sample_id = roster$sample_id[i],
                             source_candidate_n = length(ii), candidate_sample_ids = candidate_ids,
                             match_status = status, selected_sample_id = sid, selected_value = val,
                             match_method = method, stringsAsFactors = FALSE)
  }
  list(selected = do.call(rbind, chosen), audit = do.call(rbind, audit), candidates = cand)
}

as_sel <- select_patient_sources(absolute, "Aneuploidy Score (ABSOLUTE AS)")
hrd_sel <- select_patient_sources(hrd, "Homologous Recombination Defects (HRD)")
abs_selected <- as_sel$selected[, c("patient_id", "value", "matched_source_sample", "match_status", "match_method", "source_candidate_n")]
names(abs_selected)[names(abs_selected) == "value"] <- "aneuploidy_score"
names(abs_selected)[names(abs_selected) == "matched_source_sample"] <- "absolute_sample_id"
hrd_selected <- hrd_sel$selected[, c("patient_id", "value", "matched_source_sample", "match_status", "match_method", "source_candidate_n")]
names(hrd_selected)[names(hrd_selected) == "value"] <- "hrd_score"
names(hrd_selected)[names(hrd_selected) == "matched_source_sample"] <- "hrd_sample_id"
analysis <- merge(roster, abs_selected, by = "patient_id", all.x = TRUE, sort = FALSE)
analysis <- merge(analysis, hrd_selected, by = "patient_id", all.x = TRUE, sort = FALSE)

# PanImmune Table S1 is the published feature matrix and the primary source
# for the two published metrics. Raw GDC files are retained as field/source
# crosschecks, not substituted when a Table S1 value is missing.
table_s1 <- read_xlsx_sheet1(table_s1_path)
if (!all(c("TCGA Participant Barcode", "Aneuploidy Score", "Homologous Recombination Defects") %in% names(table_s1))) {
  stop("PanImmune Table S1 expected feature names absent.")
}
table_s1$patient_id <- id12(table_s1[["TCGA Participant Barcode"]])
# Preserve and inspect every source field that could encode participant, sample,
# aliquot, vial, or barcode identity before joining Table S1 to the frozen 01A
# aliquot roster. A participant-only match is explicitly not called sample-exact.
id_cols <- setdiff(names(table_s1)[grepl("barcode|sample|aliquot|vial|specimen|participant|patient", names(table_s1), ignore.case = TRUE)], "patient_id")
sample_id_cols <- names(table_s1)[grepl("sample|aliquot|vial|specimen", names(table_s1), ignore.case = TRUE) &
                                  !grepl("participant|patient", names(table_s1), ignore.case = TRUE)]
barcode_col_audit <- do.call(rbind, lapply(id_cols, function(nm) {
  z <- trimws(as.character(table_s1[[nm]])); z <- z[!is.na(z) & nzchar(z)]
  tcga <- z[grepl("TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", z, perl = TRUE)]
  data.frame(source_column = nm, nonempty_n = length(z), TCGA_identifier_n = length(tcga),
             unique_TCGA_identifier_n = length(unique(tcga)),
             frozen_504_exact_patient_n = length(intersect(unique(id12(tcga)), roster$patient_id)),
             frozen_504_exact_sample_id_n = if (nm %in% sample_id_cols) length(intersect(unique(tcga), roster$sample_id)) else 0L,
             examples = paste(utils::head(unique(tcga), 5L), collapse = ";"), stringsAsFactors = FALSE)
}))
utils::write.table(barcode_col_audit, file.path(out_dir, "FIG5E_TABLE_S1_IDENTIFIER_COLUMNS.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
table_s1_sample_audit <- do.call(rbind, lapply(seq_len(nrow(roster)), function(i) {
  pid <- roster$patient_id[i]; sid <- roster$sample_id[i]
  ii <- which(table_s1$patient_id == pid)
  participant_ids <- unique(trimws(as.character(table_s1[["TCGA Participant Barcode"]][ii])))
  participant_ids <- participant_ids[!is.na(participant_ids) & nzchar(participant_ids)]
  raw_ids <- unlist(lapply(sample_id_cols, function(nm) {
    v <- trimws(as.character(table_s1[[nm]][ii])); v[!is.na(v) & nzchar(v)]
  }), use.names = FALSE)
  raw_ids <- unique(raw_ids)
  exact <- length(raw_ids) > 0L && any(raw_ids == sid)
  sample_type <- substr(sid, 1L, 15L)
  type_match <- length(raw_ids) > 0L && any(startsWith(as.character(raw_ids), sample_type))
  status <- if (length(ii) == 0L) "NO_TABLE_S1_PARTICIPANT_ROW" else if (length(ii) > 1L) "AMBIGUOUS_MULTIPLE_TABLE_S1_ROWS" else if (exact) "EXACT_FROZEN_SAMPLE_ID" else if (type_match) "SAMPLE_TYPE_MATCH_NO_FROZEN_VIAL" else if (length(sample_id_cols) == 0L) "PARTICIPANT_ONLY_NO_SAMPLE_ID_FIELD" else if (length(raw_ids) == 0L) "SAMPLE_ID_FIELD_EMPTY" else "SAMPLE_ID_NOT_MATCHING_FROZEN_01A"
  data.frame(patient_id = pid, frozen_sample_id = sid, table_s1_row_n = length(ii),
             table_s1_participant_barcode_values = paste(participant_ids, collapse = ";"),
             table_s1_identifier_columns = paste(id_cols, collapse = ";"),
             table_s1_sample_identifier_columns = paste(sample_id_cols, collapse = ";"),
             table_s1_sample_identifier_values = paste(raw_ids, collapse = ";"),
             exact_frozen_sample_match = exact, same_sample_type_match = type_match,
             match_status = status, stringsAsFactors = FALSE)
}))
utils::write.table(table_s1_sample_audit, file.path(out_dir, "FIG5E_TABLE_S1_SAMPLE_MATCH_AUDIT.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
s1 <- table_s1[table_s1$patient_id %in% roster$patient_id, c("patient_id", "Aneuploidy Score", "Homologous Recombination Defects"), drop = FALSE]
if (anyDuplicated(s1$patient_id)) stop("Table S1 has duplicate patient rows; refusing unsupported selection.")
analysis <- merge(analysis, s1, by = "patient_id", all.x = TRUE, sort = FALSE)
analysis$S1_aneuploidy_score <- number(analysis[["Aneuploidy Score"]])
analysis$S1_hrd_score <- number(analysis[["Homologous Recombination Defects"]])
analysis$ABSOLUTE_AS_crosscheck <- analysis$aneuploidy_score
analysis$HRD_file_crosscheck <- analysis$hrd_score
analysis$aneuploidy_score <- analysis$S1_aneuploidy_score
analysis$hrd_score <- analysis$S1_hrd_score
close_enough <- function(a, b) is.finite(a) & is.finite(b) & abs(a - b) <= 1e-7 * pmax(1, abs(a), abs(b))

metrics <- c("aneuploidy_score", "hrd_score")
labels <- c(aneuploidy_score = "Aneuploidy score", hrd_score = "Homologous recombination defects")
long <- do.call(rbind, lapply(metrics, function(m) data.frame(
  patient_id = analysis$patient_id, sample_id = analysis$sample_id, risk_group = analysis$risk_group,
  metric = m, metric_label = labels[m], value = analysis[[m]], stringsAsFactors = FALSE)))
summaries <- do.call(rbind, lapply(metrics, function(m) do.call(rbind, lapply(levels(analysis$risk_group), function(g) {
  v <- analysis[[m]][analysis$risk_group == g]; v <- v[is.finite(v)]
  data.frame(metric = m, metric_label = labels[m], risk_group = g, n_nonmissing = length(v),
             median = if (length(v)) median(v) else NA_real_,
             q1 = if (length(v)) unname(quantile(v, .25, names = FALSE)) else NA_real_,
             q3 = if (length(v)) unname(quantile(v, .75, names = FALSE)) else NA_real_,
             iqr = if (length(v)) IQR(v) else NA_real_, stringsAsFactors = FALSE)
}))))
tests <- do.call(rbind, lapply(metrics, function(m) {
  dd <- analysis[is.finite(analysis[[m]]), c("risk_group", m), drop = FALSE]
  p <- if (length(unique(dd$risk_group)) == 2L && all(table(dd$risk_group) > 0L))
    stats::wilcox.test(dd[[m]] ~ dd$risk_group, exact = FALSE)$p.value else NA_real_
  data.frame(metric = m, metric_label = labels[m], n_total_nonmissing = nrow(dd), p_value = p)
}))
tests$BH_FDR_figure_family <- p.adjust(tests$p_value, method = "BH")
tests$test <- "Wilcoxon rank-sum; High risk vs Low risk; BH across two Figure 5E metrics"

field_mapping <- data.frame(
  metric = c("Aneuploidy score", "Homologous recombination defects"),
  primary_source_file = basename(table_s1_path),
  primary_source_field = c("Aneuploidy Score", "Homologous Recombination Defects"),
  raw_crosscheck_file = c(basename(absolute_path), basename(hrd_path)),
  raw_crosscheck_field = c("AS", "HRD"),
  official_source_rows = c(nrow(absolute), nrow(hrd)),
  Table_S1_nonmissing_n = c(sum(is.finite(analysis$aneuploidy_score)), sum(is.finite(analysis$hrd_score))),
  raw_crosscheck_nonmissing_n = c(sum(is.finite(analysis$ABSOLUTE_AS_crosscheck)), sum(is.finite(analysis$HRD_file_crosscheck))),
  paired_nonmissing_n = c(sum(is.finite(analysis$ABSOLUTE_AS_crosscheck) & is.finite(analysis$aneuploidy_score)),
                          sum(is.finite(analysis$HRD_file_crosscheck) & is.finite(analysis$hrd_score))),
  exact_value_agreement_n = c(sum(close_enough(analysis$ABSOLUTE_AS_crosscheck, analysis$aneuploidy_score), na.rm = TRUE),
                              sum(close_enough(analysis$HRD_file_crosscheck, analysis$hrd_score), na.rm = TRUE)),
  stringsAsFactors = FALSE
)

# Diagnose the Aneuploidy-vs-ABSOLUTE discrepancy only among patient pairs for
# which both sources have values, and independently report whether the source
# barcodes identify the same TCGA sample-type (and whether either has vial-level
# resolution). Similar HRD values provide a field-level crosscheck, not proof
# that the two Aneuploidy fields are semantically identical.
as_pair_audit <- merge(analysis[, c("patient_id", "sample_id", "absolute_sample_id", "aneuploidy_score", "ABSOLUTE_AS_crosscheck")],
                       table_s1_sample_audit[, c("patient_id", "table_s1_sample_identifier_values", "match_status", "exact_frozen_sample_match", "same_sample_type_match")],
                       by = "patient_id", all = FALSE, sort = FALSE)
as_pair_audit$ABSOLUTE_sample_type_id <- ifelse(is.na(as_pair_audit$absolute_sample_id), NA_character_, substr(as_pair_audit$absolute_sample_id, 1L, 15L))
as_pair_audit$ABSOLUTE_sample_type_matches_frozen <- !is.na(as_pair_audit$ABSOLUTE_sample_type_id) &
                                                     as_pair_audit$ABSOLUTE_sample_type_id == substr(as_pair_audit$sample_id, 1L, 15L)
as_pair_audit$AS_minus_TableS1 <- as_pair_audit$ABSOLUTE_AS_crosscheck - as_pair_audit$aneuploidy_score
as_pair_audit$exact_value_agreement <- close_enough(as_pair_audit$ABSOLUTE_AS_crosscheck, as_pair_audit$aneuploidy_score)
utils::write.table(as_pair_audit, file.path(out_dir, "FIG5E_ANEUPLOIDY_SAMPLE_AND_VALUE_RECONCILIATION.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
as_pairs <- as_pair_audit[is.finite(as_pair_audit$ABSOLUTE_AS_crosscheck) & is.finite(as_pair_audit$aneuploidy_score), , drop = FALSE]
as_diff_distribution <- as.data.frame(table(ABSOLUTE_AS_minus_TableS1 = as_pairs$AS_minus_TableS1), stringsAsFactors = FALSE)
names(as_diff_distribution) <- c("ABSOLUTE_AS_minus_TableS1", "patient_n")
utils::write.table(as_diff_distribution, file.path(out_dir, "FIG5E_ANEUPLOIDY_DIFFERENCE_DISTRIBUTION.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
as_spearman <- if (nrow(as_pairs) > 2L) suppressWarnings(stats::cor(as_pairs$aneuploidy_score, as_pairs$ABSOLUTE_AS_crosscheck, method = "spearman", use = "complete.obs")) else NA_real_
as_recon <- data.frame(
  item = c("Frozen 01A sample IDs with exact Table S1 sample_id match",
           "Frozen 01A sample IDs with same sample-type barcode (vial not identified)",
           "Frozen roster patients with participant-only Table S1 row (no sample identifier field)",
           "Frozen roster patients with multiple Table S1 participant rows",
           "GDC ABSOLUTE source candidates selected as unique primary-tumor sample records",
           "Paired nonmissing Table S1 Aneuploidy / GDC ABSOLUTE AS values",
           "Paired records whose ABSOLUTE sample-type prefix matches frozen 01A sample",
           "Paired records with exact numeric AS agreement",
           "Paired records with nonzero numeric AS difference",
           "Nonmatching pairs where GDC ABSOLUTE AS is greater than Table S1",
           "Median absolute numeric difference", "Spearman correlation, paired AS values",
           "HRD exact agreement among paired nonmissing values"),
  value = c(sum(table_s1_sample_audit$exact_frozen_sample_match),
            sum(table_s1_sample_audit$same_sample_type_match),
            sum(table_s1_sample_audit$match_status == "PARTICIPANT_ONLY_NO_SAMPLE_ID_FIELD"),
            sum(table_s1_sample_audit$match_status == "AMBIGUOUS_MULTIPLE_TABLE_S1_ROWS"),
            sum(as_sel$audit$match_status == "UNIQUE_PRIMARY_TUMOR_RECORD"),
            nrow(as_pairs), sum(as_pairs$ABSOLUTE_sample_type_matches_frozen, na.rm = TRUE),
            sum(as_pairs$exact_value_agreement, na.rm = TRUE), sum(!as_pairs$exact_value_agreement, na.rm = TRUE),
            sum(as_pairs$AS_minus_TableS1 > 0, na.rm = TRUE),
            if (nrow(as_pairs)) median(abs(as_pairs$AS_minus_TableS1), na.rm = TRUE) else NA_real_,
            as_spearman,
            paste0(field_mapping$exact_value_agreement_n[2], "/", field_mapping$paired_nonmissing_n[2])),
  stringsAsFactors = FALSE)
utils::write.table(as_recon, file.path(out_dir, "FIG5E_ANEUPLOIDY_DISCREPANCY_DIAGNOSIS.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

utils::write.table(analysis[, c("patient_id", "sample_id", "risk_group", "RSF_score",
                                "absolute_sample_id", "match_status.x", "match_method.x", "source_candidate_n.x", "aneuploidy_score",
                                "ABSOLUTE_AS_crosscheck", "hrd_sample_id", "match_status.y", "match_method.y", "source_candidate_n.y", "hrd_score", "HRD_file_crosscheck",
                                "S1_aneuploidy_score", "S1_hrd_score")],
                   file.path(out_dir, "TCGA_LUAD_ANEUPLOIDY_HRD_METRICS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(long, file.path(out_dir, "TCGA_LUAD_ANEUPLOIDY_HRD_METRICS_LONG.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(summaries, file.path(out_dir, "FIG5E_GROUP_SUMMARY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(tests, file.path(out_dir, "FIG5E_WILCOXON_BH.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(field_mapping, file.path(out_dir, "FIG5E_SOURCE_FIELD_MAPPING.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(as_sel$audit, file.path(out_dir, "FIG5E_ABSOLUTE_MATCH_AUDIT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(hrd_sel$audit, file.path(out_dir, "FIG5E_HRD_MATCH_AUDIT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

qa <- data.frame(check = c("Frozen roster rows", "Unique patients", "Table S1 Aneuploidy nonmissing",
                            "Table S1 HRD nonmissing", "Raw primary tumor ABSOLUTE records matched",
                            "Raw primary tumor HRD records matched", "Ambiguous ABSOLUTE records left missing",
                            "Ambiguous HRD records left missing", "ABSOLUTE AS vs Table S1 exact agreement",
                            "HRD file vs Table S1 exact agreement", "Table S1 exact frozen sample_id matches",
                            "Table S1 participant-only unique matches", "Ambiguous Table S1 participant rows",
                            "ABSOLUTE AS records matching frozen sample-type prefix"),
                 value = c(nrow(roster), length(unique(roster$patient_id)),
                           sum(is.finite(analysis$aneuploidy_score)), sum(is.finite(analysis$hrd_score)),
                           sum(is.finite(analysis$ABSOLUTE_AS_crosscheck)), sum(is.finite(analysis$HRD_file_crosscheck)),
                           sum(as_sel$audit$match_status == "AMBIGUOUS_MULTIPLE_PRIMARY_SOURCES_NO_PICK"),
                           sum(hrd_sel$audit$match_status == "AMBIGUOUS_MULTIPLE_PRIMARY_SOURCES_NO_PICK"),
                           paste0(field_mapping$exact_value_agreement_n[1], "/", field_mapping$paired_nonmissing_n[1]),
                           paste0(field_mapping$exact_value_agreement_n[2], "/", field_mapping$paired_nonmissing_n[2]),
                           sum(table_s1_sample_audit$exact_frozen_sample_match),
                           sum(table_s1_sample_audit$match_status == "PARTICIPANT_ONLY_NO_SAMPLE_ID_FIELD"),
                           sum(table_s1_sample_audit$match_status == "AMBIGUOUS_MULTIPLE_TABLE_S1_ROWS"),
                           sum(as_pair_audit$ABSOLUTE_sample_type_matches_frozen, na.rm = TRUE)),
                 stringsAsFactors = FALSE)
utils::write.table(qa, file.path(out_dir, "FIG5E_MATCH_QA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

ann <- data.frame(metric = metrics, metric_label = labels[metrics], stringsAsFactors = FALSE)
ann$label <- vapply(metrics, function(m) {
  nn <- summaries[summaries$metric == m, ]
  q <- tests$BH_FDR_figure_family[match(m, tests$metric)]
  paste0("High n=", nn$n_nonmissing[nn$risk_group == "High risk"], " | Low n=", nn$n_nonmissing[nn$risk_group == "Low risk"],
         "\nBH q=", format.pval(q, digits = 2, eps = 0.001))
}, character(1))
ann$y <- vapply(metrics, function(m) {
  v <- analysis[[m]]; v <- v[is.finite(v)]
  if (length(v)) max(v) + 0.08 * diff(range(v)) else 0
}, numeric(1))
pdat <- long[is.finite(long$value), , drop = FALSE]
p <- ggplot2::ggplot(pdat, ggplot2::aes(risk_group, value, fill = risk_group, color = risk_group)) +
  ggplot2::geom_violin(trim = TRUE, alpha = 0.16, width = 0.82, color = NA) +
  ggplot2::geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.72, linewidth = 0.35) +
  ggplot2::geom_jitter(width = 0.12, height = 0, size = 0.75, alpha = 0.34, show.legend = FALSE) +
  ggplot2::geom_text(data = ann, ggplot2::aes(x = 1.5, y = y, label = label), inherit.aes = FALSE,
                     size = 2.8, color = "#333333", vjust = -0.1) +
  ggplot2::facet_wrap(~metric_label, scales = "free_y", ncol = 2) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.20))) +
  ggplot2::scale_fill_manual(values = c("High risk" = "#C84C4C", "Low risk" = "#2878A8"), drop = FALSE) +
  ggplot2::scale_color_manual(values = c("High risk" = "#A8323A", "Low risk" = "#1B5E85"), drop = FALSE) +
  ggplot2::labs(title = "Genomic instability features by frozen TCGA-LUAD risk group", x = NULL,
                y = "Published score", fill = "Frozen risk group", color = "Frozen risk group") +
  ggplot2::theme_classic(base_size = 10, base_family = "Arial") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11, hjust = 0),
                 strip.background = ggplot2::element_rect(fill = "#F1F4F6", color = NA),
                 strip.text = ggplot2::element_text(face = "bold", size = 9),
                 axis.text = ggplot2::element_text(color = "#222222"), legend.position = "top",
                 legend.title = ggplot2::element_text(face = "bold"), panel.spacing = grid::unit(1, "lines"))
base <- file.path(out_dir, "Figure5E_Aneuploidy_HRD")
ggplot2::ggsave(paste0(base, ".png"), p, width = 8.2, height = 4.8, units = "in", dpi = 600,
                device = grDevices::png, type = "cairo", bg = "white")
ggplot2::ggsave(paste0(base, ".pdf"), p, width = 8.2, height = 4.8, units = "in", device = grDevices::cairo_pdf, bg = "white")
ggplot2::ggsave(paste0(base, ".svg"), p, width = 8.2, height = 4.8, units = "in", device = svglite::svglite, bg = "white")
ggplot2::ggsave(paste0(base, ".tiff"), p, width = 8.2, height = 4.8, units = "in", dpi = 600,
                device = grDevices::tiff, type = "cairo", compression = "lzw", bg = "white")

methods <- c(
  "# Figure 5E methods and provenance", "",
  "The analysis used only the frozen TCGA-LUAD risk roster at `01_FROZEN_RISK/TCGA_RSF_RISK_504.tsv` (504 unique 12-character TCGA patient IDs; 252 High risk and 252 Low risk). The complete Table S1 identity audit found one source identifier field, `TCGA Participant Barcode`, and no sample, aliquot, vial, or specimen barcode field. Exact frozen `sample_id` (`...-01A`) matches were therefore 0/504; 498/504 roster patients had one unique Table S1 participant row, with 0 multiple-row ambiguities, and 6/504 had no Table S1 participant row. The published fields `Aneuploidy Score` and `Homologous Recombination Defects` are matched at participant level only, not described as exact aliquot-level matches. Missing values were retained.",
  "", "The workbook used in this run is a mirror copy named `NIHMS958212-supplement-2_TableS1_mirror.xlsx` from `https://raw.githubusercontent.com/KatherLab/cancer-metadata/main/tcga/immune.xlsx`. The original PMC article identifies NIHMS958212-supplement-2.xlsx as Table S1, the PanImmune feature matrix. The local mirror copy was structurally valid and contained the expected participant and metric fields, but its binary checksum was not verified against an official NCBI-hosted download. This provenance limitation is recorded rather than described as an official-file download.",
  "", "GDC PanImmune companion files `ABSOLUTE_scores.tsv` field `AS` and `TCGA.HRD_withSampleID.txt` field `HRD` were used as crosschecks only. For all 486 patients with nonmissing Table S1 Aneuploidy and GDC AS, GDC contained exactly one primary-tumor (sample type 01) AS record per participant (0 multiple-source cases); all 486 GDC sample-type prefixes matched the frozen `...-01A` sample type. The source IDs omit the vial suffix and Table S1 provides no sample-level barcode, so exact aliquot identity is not established. This makes a wrong selected sample an unsupported explanation for the AS disagreement. Numeric AS agreed exactly for 102/486; in the other 384/486 GDC AS was higher by 1–5 (median absolute difference 2; mean signed difference 2.016; Spearman rho 0.9891). HRD agreed exactly for 486/486 on the same participant set. This pattern makes a source/version/derivation discrepancy in Aneuploidy more likely than a patient/sample-type mismatch, but its exact cause remains unresolved. Table S1 remains the prespecified primary source; raw GDC AS remains a crosscheck, with no outcome-driven source selection.",
  "", "For each endpoint and frozen risk group, report nonmissing n, median, and IQR (Q1–Q3). High vs Low risk was compared once per endpoint with the two-sided Wilcoxon rank-sum test; BH correction was applied across the two Figure 5E tests as one figure family. Missing values were not imputed.",
  "", "Sources: Thorsson et al., Immunity 2018, DOI: 10.1016/j.immuni.2018.03.023; official PMC article and supplement listing `https://pmc.ncbi.nlm.nih.gov/articles/PMC5982584/`; NCI GDC PanImmune page `https://gdc.cancer.gov/about-data/publications/panimmune`.",
  "", "Interpretation is associative with the frozen RSF risk-group labels and does not establish causality or treatment prediction."
)
writeLines(methods, file.path(out_dir, "METHODS_AND_PROVENANCE.md"), useBytes = TRUE)

report <- c("# Figure 5E QA report", "",
            paste0("- Frozen roster: ", nrow(roster), " patients; unique 12-character IDs: ", length(unique(roster$patient_id)), "."),
            paste0("- High risk: ", sum(roster$risk_group == "High risk"), "; Low risk: ", sum(roster$risk_group == "Low risk"), "."),
            paste0("- Primary Table S1 coverage: Aneuploidy ", sum(is.finite(analysis$aneuploidy_score)), "/504; HRD ", sum(is.finite(analysis$hrd_score)), "/504."),
            paste0("- Raw GDC primary-tumor crosscheck coverage: ABSOLUTE AS ", sum(is.finite(analysis$ABSOLUTE_AS_crosscheck)), "/504; HRD ", sum(is.finite(analysis$HRD_file_crosscheck)), "/504."),
            paste0("- Raw crosscheck exact agreement with Table S1: ABSOLUTE AS ", field_mapping$exact_value_agreement_n[1], "/", field_mapping$paired_nonmissing_n[1], "; HRD ", field_mapping$exact_value_agreement_n[2], "/", field_mapping$paired_nonmissing_n[2], "."),
            paste0("- Table S1 identity columns: ", paste(id_cols, collapse = ", "), "; sample/aliquot identifier columns: ", if (length(sample_id_cols)) paste(sample_id_cols, collapse = ", ") else "none"),
            paste0("- Table S1 matching: exact frozen sample_id ", sum(table_s1_sample_audit$exact_frozen_sample_match), "/504; participant-only unique ", sum(table_s1_sample_audit$match_status == "PARTICIPANT_ONLY_NO_SAMPLE_ID_FIELD"), "/504; ambiguous ", sum(table_s1_sample_audit$match_status == "AMBIGUOUS_MULTIPLE_TABLE_S1_ROWS"), "; no participant row ", sum(table_s1_sample_audit$match_status == "NO_TABLE_S1_PARTICIPANT_ROW"), "."),
            paste0("- ABSOLUTE AS mapping: unique primary tumor record in ", sum(as_sel$audit$match_status == "UNIQUE_PRIMARY_TUMOR_RECORD"), " patients; sample-type prefix match to frozen 01A in ", sum(as_pair_audit$ABSOLUTE_sample_type_matches_frozen, na.rm = TRUE), "/486 paired patients."),
            paste0("- AS differences (GDC AS minus Table S1): exact ", sum(as_pairs$exact_value_agreement), "/486; positive in ", sum(as_pairs$AS_minus_TableS1 > 0), "/486; range ", min(as_pairs$AS_minus_TableS1), " to ", max(as_pairs$AS_minus_TableS1), "; median absolute difference ", median(abs(as_pairs$AS_minus_TableS1)), "; Spearman rho ", format(as_spearman, digits = 4), "."),
            "- Raw source duplicate records were resolved only by unique tumor record or a unique frozen sample-prefix match; unresolved cases remain missing.",
            "- Table S1 file came from a mirror; its binary SHA-256 was not compared against the official PMC-hosted workbook.",
            "- The AS source/derivation discrepancy remains unresolved; the mapping audit found no evidence that a different selected patient or sample type explains it. Primary figure/statistics continue to use the prespecified Table S1 field.",
            "- Statistics: two-sided Wilcoxon rank-sum; BH correction within the two-endpoint Figure 5E family.",
            "- Plot exports: PNG, PDF, SVG, 600-dpi TIFF. No clinical outcomes beyond the frozen risk label were accessed.",
            "", "See `FIG5E_MATCH_QA.tsv`, `FIG5E_TABLE_S1_IDENTIFIER_COLUMNS.tsv`, `FIG5E_TABLE_S1_SAMPLE_MATCH_AUDIT.tsv`, `FIG5E_ANEUPLOIDY_SAMPLE_AND_VALUE_RECONCILIATION.tsv`, the difference distribution, per-source match audits, and run log for counts.")
writeLines(report, file.path(out_dir, "QA_REPORT.md"), useBytes = TRUE)

cat("\nTABLE S1 IDENTIFIER COLUMNS\n"); print(barcode_col_audit, row.names = FALSE)
cat("\nTABLE S1 SAMPLE MATCH STATUS\n"); print(table(table_s1_sample_audit$match_status))
cat("\nANEUPLOIDY DISCREPANCY DIAGNOSIS\n"); print(as_recon, row.names = FALSE)
cat("\nFIELD MAPPING\n"); print(field_mapping, row.names = FALSE)
cat("\nGROUP SUMMARY\n"); print(summaries, row.names = FALSE)
cat("\nGROUP TESTS\n"); print(tests, row.names = FALSE)
cat("\nQA\n"); print(qa, row.names = FALSE)
cat("\nFigure 5E completed.\n")
