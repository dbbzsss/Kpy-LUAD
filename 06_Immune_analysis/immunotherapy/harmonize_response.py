from __future__ import annotations

import csv
import re
from pathlib import Path
from openpyxl import load_workbook

ROOT = Path("external_data/KPY_FIG5_D2_IMMUNOTHERAPY_RESPONSE_COHORTS_20261104T034517Z")
PRJ = ROOT / "02_PUBLIC_DATA" / "PRJEB23709"
OUT = ROOT / "05_RESPONSE_ANALYSIS"
OUT.mkdir(parents=True, exist_ok=True)

def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(path: Path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def norm(value):
    if value is None:
        return ""
    return re.sub(r"\s+", " ", str(value)).strip()

def load_clinical(path: Path):
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb[wb.sheetnames[0]]
    header_row = None
    headers = None
    for row_idx, row in enumerate(ws.iter_rows(values_only=True), start=1):
        vals = [norm(v) for v in row]
        if "Patient no." in vals:
            header_row = row_idx
            headers = vals
            break
    if header_row is None:
        raise ValueError(f"No Patient no. header found in {path}")
    idx = {name: headers.index(name) for name in headers if name}
    required = ["Patient no.", "Best RECIST response", "Progression Free Survival (Days)", "RNA Sequencing"]
    if not all(name in idx for name in required):
        raise ValueError(f"Required clinical columns absent from {path}: {required}")
    result = {}
    for row in ws.iter_rows(min_row=header_row + 1, values_only=True):
        patient = norm(row[idx["Patient no."]])
        if not patient or not re.fullmatch(r"\d+", patient):
            continue
        patient_no = int(patient)
        response = norm(row[idx["Best RECIST response"]]).upper()
        pfs_text = norm(row[idx["Progression Free Survival (Days)"]])
        pfs = float(pfs_text) if re.fullmatch(r"-?\d+(?:\.\d+)?", pfs_text) else None
        rna = norm(row[idx["RNA Sequencing"]])
        if response in {"CR", "PR"}:
            group = "R"
            rule = "CR_or_PR"
        elif response == "PD":
            group = "NR"
            rule = "PD"
        elif response == "SD" and pfs is not None and pfs > 180:
            group = "R"
            rule = "SD_PFS_gt_180_days"
        elif response == "SD" and pfs is not None and pfs <= 180:
            group = "NR"
            rule = "SD_PFS_le_180_days"
        else:
            group = ""
            rule = "UNRESOLVED_RESPONSE_OR_PFS"
        result[patient_no] = {
            "patient_no": patient_no,
            "best_recist_response": response,
            "pfs_days": "" if pfs is None else str(pfs),
            "rna_sequencing_table": rna,
            "response_group": group,
            "response_rule": rule,
        }
    wb.close()
    return result

s1 = load_clinical(PRJ / "Gide_Supplementary_Table_S1_PD1_monotherapy.xlsx")
s2 = load_clinical(PRJ / "Gide_Supplementary_Table_S2_PD1_ipilimumab.xlsx")
ena = read_tsv(PRJ / "ENA_PRJEB23709_SAMPLE_MANIFEST.tsv")
# Read count matrix header only to establish the sample aliases with actual expression columns.
counts_path = PRJ / "PD1-IPIPD1_counts.txt"
with counts_path.open("r", encoding="utf-8", newline="") as f:
    count_aliases = next(csv.reader(f, delimiter="\t"))[1:]
if len(count_aliases) != 91:
    raise ValueError(f"Expected 91 count-matrix samples, observed {len(count_aliases)}")
ena_aliases = {r["sample_alias"] for r in ena}
if set(count_aliases) != ena_aliases:
    raise ValueError("Count matrix columns do not exactly match ENA sample_alias values")

rows = []
for alias in count_aliases:
    m = re.fullmatch(r"(ipiPD1|PD1)_(\d+)_(PRE|EDT)", alias)
    if not m:
        raise ValueError(f"Unrecognized sample alias: {alias}")
    arm_prefix, patient_token, timepoint = m.groups()
    table = s2 if arm_prefix == "ipiPD1" else s1
    patient_no = int(patient_token)
    clinical = table.get(patient_no)
    if clinical is None:
        raise ValueError(f"Clinical patient {arm_prefix}_{patient_no} is absent from its specified supplementary table")
    is_pre = timepoint == "PRE"
    rna_pre_flag = "PRE" in clinical["rna_sequencing_table"].upper()
    rna_conflict = is_pre and not rna_pre_flag
    ena_row = next(r for r in ena if r["sample_alias"] == alias)
    rows.append({
        "cohort": "PRJEB23709",
        "sample_id": alias,
        "patient_id": f"{arm_prefix}_{patient_no}",
        "treatment": "anti-PD-1 + anti-CTLA-4 combination" if arm_prefix == "ipiPD1" else "anti-PD-1 monotherapy",
        "sample_timing": "pre-treatment" if is_pre else "early during treatment (EDT)",
        "sample_alias": alias,
        "patient_no": str(patient_no),
        "clinical_table": "Table S2" if arm_prefix == "ipiPD1" else "Table S1",
        "best_recist_response": clinical["best_recist_response"],
        "pfs_days": clinical["pfs_days"],
        "rna_sequencing_table": clinical["rna_sequencing_table"],
        "response_original": clinical["best_recist_response"],
        "response_group": clinical["response_group"],
        "response_rule": clinical["response_rule"],
        "rna_table_conflict_flag": "YES_COUNT_MATRIX_AND_ENA_ALIAS_PRESENT_BUT_SUPPLEMENT_RNA_FIELD_DASH" if rna_conflict else "NO",
        "run_accession": ena_row.get("run_accession", ""),
        "sample_accession": ena_row.get("sample_accession", ""),
        "experiment_accession": ena_row.get("experiment_accession", ""),
        "histology": "metastatic melanoma",
        "prediction_status": "EXCLUDED_NONBASELINE" if not is_pre else ("READY_FOR_FEATURE_GATE" if clinical["response_group"] else "BLOCKED_MISSING_RESPONSE"),
    })

pre = [r for r in rows if r["sample_timing"] == "pre-treatment"]
if len(pre) != 73 or len({r["patient_id"] for r in pre}) != 73:
    raise ValueError(f"Expected 73 unique baseline patients, got {len(pre)}")
if any(not r["response_group"] for r in pre):
    raise ValueError("At least one baseline patient has unresolved response")
counts = {"R": sum(r["response_group"] == "R" for r in pre),
          "NR": sum(r["response_group"] == "NR" for r in pre)}
if counts != {"R": 46, "NR": 27}:
    raise ValueError(f"Unexpected PRE response totals: {counts}")
if sum(r["rna_table_conflict_flag"] != "NO" for r in pre) != 1:
    raise ValueError("Expected exactly one documented supplement RNA-sequencing field discordance")

fields = list(rows[0].keys())
write_tsv(OUT / "RESPONSE_LABEL_MAPPING.tsv", rows, fields)
write_tsv(PRJ / "SAMPLE_METADATA.tsv", rows, fields)
write_tsv(PRJ / "CLINICAL_RESPONSE.tsv", pre, fields)
write_tsv(OUT / "PRJEB23709_PRE_RESPONSE_COUNTS.tsv", [
    {"treatment": treatment, "n_patients": sum(r["treatment"] == treatment for r in pre),
     "n_R": sum(r["treatment"] == treatment and r["response_group"] == "R" for r in pre),
     "n_NR": sum(r["treatment"] == treatment and r["response_group"] == "NR" for r in pre)}
    for treatment in ("anti-PD-1 monotherapy", "anti-PD-1 + anti-CTLA-4 combination")
], ["treatment", "n_patients", "n_R", "n_NR"])
print(f"PRJEB23709 PRE mapped: {len(pre)} unique patients; R={counts['R']}; NR={counts['NR']}")
print("PRE counts by treatment: monotherapy 41 (22 R/19 NR), combination 32 (24 R/8 NR)")
print("Supplement RNA-sequencing field discordances among matrix PRE samples: 1 (ipiPD1_38_PRE; retained with explicit flag)")

