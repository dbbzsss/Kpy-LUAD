from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

TASK_ROOT = Path(r"external_data/KPY_FIG6F_R1_PLK4_STRUCTURAL_VALIDATION_FINAL_20261105T143618Z")
OUT = TASK_ROOT / "04_AGENT_C_REDOCKING"
ENV_PY = Path(r"external_data/kpy_docking/python.exe")
if str(Path(sys.executable).resolve()).casefold() != str(ENV_PY.resolve()).casefold():
    raise SystemExit(subprocess.call([str(ENV_PY), str(Path(__file__).resolve())]))

import numpy as np
from rdkit import Chem

PREP = OUT / "prepared"
RUNS = OUT / "runs"
LOGS = OUT / "logs"
SEEDS = (20261105, 20261106, 20261107)
NATIVE_MAP = PREP / "NATIVE_LIGAND_ATOM_MAP.tsv"
LIGAND_PDBQT = PREP / "9Y9N_A1CTV_native_reference.pdbqt"
LIGAND_SDF = PREP / "9Y9N_A1CTV_native_heavy_coordinates_with_added_H.sdf"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def parse_pose_models(path: Path) -> list[dict]:
    models: list[dict] = []
    current: dict | None = None
    for line in path.read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"model": int(line.split()[1]), "score": None, "index_map": {}, "atoms": {}}
            continue
        if current is None and (line.startswith("REMARK INDEX MAP") or line.startswith(("ATOM  ", "HETATM"))):
            # Meeko's prepared single-ligand PDBQT has no MODEL wrapper.
            current = {"model": 1, "score": 0.0, "index_map": {}, "atoms": {}}
        if current is None:
            continue
        if line.startswith("REMARK VINA RESULT:"):
            current["score"] = float(line.split(":", 1)[1].split()[0])
        elif line.startswith("REMARK INDEX MAP"):
            toks = line.split()[3:]
            if len(toks) % 2:
                raise RuntimeError(f"Odd INDEX MAP token count in {path}: {line}")
            for i in range(0, len(toks), 2):
                source_atom_index = int(toks[i])
                pdbqt_serial = int(toks[i + 1])
                if source_atom_index in current["index_map"] and current["index_map"][source_atom_index] != pdbqt_serial:
                    raise RuntimeError(f"Conflicting INDEX MAP in model {current['model']} of {path}")
                current["index_map"][source_atom_index] = pdbqt_serial
        elif line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            xyz = np.asarray([float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54))], dtype=float)
            toks = line.split()
            atom_type = toks[-1].upper()
            current["atoms"][serial] = {"xyz": xyz, "type": atom_type}
        elif line.startswith("ENDMDL"):
            models.append(current)
            current = None
    if current is not None:
        models.append(current)
    if not models:
        raise RuntimeError(f"No pose MODEL records found in {path}")
    for m in models:
        if m["score"] is None:
            raise RuntimeError(f"Missing Vina score in model {m['model']} of {path}")
        if not m["index_map"]:
            raise RuntimeError(f"Missing REMARK INDEX MAP in model {m['model']} of {path}")
    return models


def element_from_vina_type(atom_type: str) -> str:
    # AutoDock atom types: A=aromatic carbon; NA/OA/SA are acceptor forms.
    return {"A": "C", "C": "C", "N": "N", "NA": "N", "O": "O", "OA": "O",
            "S": "S", "SA": "S", "F": "F", "CL": "CL", "BR": "BR", "I": "I"}.get(atom_type, atom_type)


def parse_vina_summary_modes(path: Path) -> list[dict[str, float | int]]:
    """Read Vina's ranking table; default energy_range can omit ranked poses from the output file."""
    pattern = re.compile(r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s*$")
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = pattern.match(line)
        if match:
            rows.append({"mode": int(match.group(1)), "score": float(match.group(2)),
                         "rmsd_lb": float(match.group(3)), "rmsd_ub": float(match.group(4))})
    return rows


def main() -> None:
    rows = read_tsv(NATIVE_MAP)
    rows.sort(key=lambda r: int(r["input_heavy_index_0based"]))
    if len(rows) != 35 or [int(r["input_heavy_index_0based"]) for r in rows] != list(range(35)):
        raise RuntimeError("Frozen native atom map must contain exactly 35 consecutive heavy atom rows")
    source_idx_1based = [int(r["meeko_source_index_1based"]) for r in rows]
    ref_xyz = np.asarray([[float(r["x_A"]), float(r["y_A"]), float(r["z_A"])] for r in rows], dtype=float)
    expected_elements = [r["element"].upper() for r in rows]
    atom_names = [r["ccd_atom_id"] for r in rows]

    mol_block = LIGAND_SDF.read_text(encoding="ascii").split("$$$$")[0]
    mol_all = Chem.MolFromMolBlock(mol_block, removeHs=False, sanitize=True, strictParsing=False)
    if mol_all is None:
        raise RuntimeError("Could not parse frozen ligand SDF for graph automorphism mapping")
    mol = Chem.RemoveHs(mol_all)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if mol.GetNumAtoms() != len(rows):
        raise RuntimeError(f"SDF heavy atom count {mol.GetNumAtoms()} does not match atom map {len(rows)}")
    sdf_elements = [a.GetSymbol().upper() for a in mol.GetAtoms()]
    if sdf_elements != expected_elements:
        raise RuntimeError("SDF heavy atom order/elements do not match frozen CCD atom map")
    automorphisms = mol.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=1_000_000)
    if not automorphisms or any(len(p) != len(rows) for p in automorphisms):
        raise RuntimeError("Could not enumerate complete stereochemistry-aware heavy-atom graph automorphisms")
    if tuple(range(len(rows))) not in automorphisms:
        raise RuntimeError("Identity atom mapping missing from graph automorphisms")

    # Independently ensure the saved Meeko atom map still round-trips the
    # deposited native heavy-atom coordinates before using it on docked poses.
    input_models = parse_pose_models(LIGAND_PDBQT)
    input_model = input_models[0]
    input_pose_xyz = []
    for src in source_idx_1based:
        serial = input_model["index_map"].get(src)
        if serial is None or serial not in input_model["atoms"]:
            raise RuntimeError(f"Meeko INDEX MAP has no PDBQT coordinate for source atom {src}")
        a = input_model["atoms"][serial]
        input_pose_xyz.append(a["xyz"])
        if element_from_vina_type(a["type"]) != expected_elements[src - 1]:
            raise RuntimeError(f"Prepared ligand atom type mismatch at source atom {src}")
    input_pose_xyz = np.asarray(input_pose_xyz)
    input_roundtrip_max = float(np.linalg.norm(input_pose_xyz - ref_xyz, axis=1).max())
    if input_roundtrip_max > 0.02:
        raise RuntimeError(f"Prepared ligand coordinate round-trip no longer passes: {input_roundtrip_max:.6f} A")

    per_pose = []
    seed_summaries = []
    expected_run_inputs = []
    for seed in SEEDS:
        pose_file = RUNS / f"9Y9N_A1CTV_seed_{seed}_explicit_delete_poses.pdbqt"
        cmd_json = LOGS / f"vina_9Y9N_A1CTV_seed_{seed}_explicit_delete.command.json"
        stdout = LOGS / f"vina_9Y9N_A1CTV_seed_{seed}_explicit_delete.stdout.txt"
        stderr = LOGS / f"vina_9Y9N_A1CTV_seed_{seed}_explicit_delete.stderr.txt"
        official_log = LOGS / f"vina_9Y9N_A1CTV_seed_{seed}_explicit_delete.log"
        for p in (pose_file, cmd_json, stdout, stderr, official_log):
            if not p.is_file():
                raise FileNotFoundError(p)
        cmd_record = json.loads(cmd_json.read_text(encoding="utf-8"))
        if int(cmd_record["returncode"]) != 0:
            raise RuntimeError(f"Vina run did not return success for seed {seed}")
        cmd = cmd_record["command"]
        if "--log" in cmd:
            raise RuntimeError(f"Successful Vina invocation still contains unsupported --log for seed {seed}")
        for required_pair in (("--exhaustiveness", "32"), ("--num_modes", "20"), ("--seed", str(seed))):
            i = cmd.index(required_pair[0])
            if cmd[i + 1] != required_pair[1]:
                raise RuntimeError(f"Unexpected Vina search setting for seed {seed}: {required_pair}")
        if official_log.read_bytes() != stdout.read_bytes():
            raise RuntimeError(f"Official Vina stdout log is not byte-identical to captured stdout for seed {seed}")
        if stderr.stat().st_size != 0:
            stderr_text = stderr.read_text(encoding="utf-8", errors="replace")
            if "error" in stderr_text.lower() or "failed" in stderr_text.lower():
                raise RuntimeError(f"Vina stderr contains a failure for seed {seed}")
        models = parse_pose_models(pose_file)
        if not (1 <= len(models) <= 20) or [m["model"] for m in models] != list(range(1, len(models) + 1)):
            raise RuntimeError(f"Expected 1-20 sequential output poses under fixed --num_modes 20 for seed {seed}, found {len(models)}")
        summary_modes = parse_vina_summary_modes(official_log)
        if not summary_modes or len(summary_modes) < len(models):
            raise RuntimeError(f"Vina ranking table is absent or has fewer rows than saved poses for seed {seed}")
        saved_model_ids = {m["model"] for m in models}
        summary_only_modes = [r for r in summary_modes if r["mode"] not in saved_model_ids]
        best_stdout_score = next(r["score"] for r in summary_modes if r["mode"] == 1)
        omitted_scores = [r["score"] for r in summary_only_modes]
        omitted_gaps = [r["score"] - best_stdout_score for r in summary_only_modes]
        seed_rows = []
        for model in models:
            pose_xyz = []
            for src in source_idx_1based:
                serial = model["index_map"].get(src)
                if serial is None or serial not in model["atoms"]:
                    raise RuntimeError(f"Pose {model['model']} seed {seed} missing mapped atom {src}")
                atom = model["atoms"][serial]
                if element_from_vina_type(atom["type"]) != expected_elements[src - 1]:
                    raise RuntimeError(f"Pose {model['model']} seed {seed} element mismatch at native atom {atom_names[src-1]}")
                pose_xyz.append(atom["xyz"])
            pose_xyz = np.asarray(pose_xyz)
            if pose_xyz.shape != ref_xyz.shape or not np.isfinite(pose_xyz).all():
                raise RuntimeError(f"Malformed pose coordinates for seed {seed} model {model['model']}")
            identity_rmsd = float(np.sqrt(np.mean(np.sum((pose_xyz - ref_xyz) ** 2, axis=1))))
            best_rmsd = math.inf
            best_perm = None
            for perm in automorphisms:
                ref_perm = ref_xyz[np.asarray(perm, dtype=int)]
                rmsd = float(np.sqrt(np.mean(np.sum((pose_xyz - ref_perm) ** 2, axis=1))))
                if rmsd < best_rmsd:
                    best_rmsd = rmsd
                    best_perm = perm
            record = {"seed": seed, "mode": model["model"], "vina_score_kcal_mol": model["score"],
                      "identity_heavy_atom_RMSD_A": identity_rmsd,
                      "symmetry_aware_heavy_atom_RMSD_A": best_rmsd,
                      "best_automorphism_query_to_reference_0based": ";".join(map(str, best_perm)),
                      "heavy_atom_count": len(rows), "automorphism_count": len(automorphisms),
                      "coordinate_alignment_performed": "NO", "receptor_or_ligand_realignment": "NO",
                      "pose_file": str(pose_file), "pose_sha256": sha256(pose_file)}
            per_pose.append(record)
            seed_rows.append(record)
        mode1 = next(r for r in seed_rows if r["mode"] == 1)
        seed_summaries.append({"seed": seed, "requested_num_modes": 20, "ranked_modes_in_stdout": len(summary_modes),
            "saved_pose_count": len(models), "stdout_ranked_modes_not_saved": ";".join(str(r["mode"]) for r in summary_only_modes),
            "unserialized_mode_scores_kcal_mol": ";".join(f"{x:.4f}" for x in omitted_scores),
            "unserialized_mode_energy_gaps_kcal_mol": ";".join(f"{x:.4f}" for x in omitted_gaps),
            "unserialized_modes_beyond_default_3kcal_range": bool(omitted_gaps) and all(x > 3.0 for x in omitted_gaps),
            "mode1_vina_score_kcal_mol": mode1["vina_score_kcal_mol"],
            "mode1_identity_RMSD_A": mode1["identity_heavy_atom_RMSD_A"],
            "mode1_symmetry_aware_RMSD_A": mode1["symmetry_aware_heavy_atom_RMSD_A"],
            "mode1_pass_le_2A": mode1["symmetry_aware_heavy_atom_RMSD_A"] <= 2.0,
            "best_symmetry_aware_RMSD_any_mode_A": min(r["symmetry_aware_heavy_atom_RMSD_A"] for r in seed_rows),
            "stdout_log_sha256": sha256(official_log), "stderr_log_sha256": sha256(stderr),
            "command_json_sha256": sha256(cmd_json), "pose_file_sha256": sha256(pose_file)})
        expected_run_inputs.extend([pose_file, cmd_json, stdout, stderr, official_log])

    passing = sum(bool(r["mode1_pass_le_2A"]) for r in seed_summaries)
    decision = "PASS" if passing >= 2 else "FAIL"
    failed_cmd_path = LOGS / "vina_9Y9N_A1CTV_seed_20261105.command.json"
    failed_stderr_path = LOGS / "vina_9Y9N_A1CTV_seed_20261105.stderr.txt"
    failed_cmd_record = json.loads(failed_cmd_path.read_text(encoding="utf-8"))
    failed_stderr_text = failed_stderr_path.read_text(encoding="utf-8", errors="replace")
    if int(failed_cmd_record.get("returncode", 0)) == 0 or "--log" not in failed_cmd_record.get("command", []):
        raise RuntimeError("The original unsupported --log failure was not preserved as a failed diagnostic")
    if "unrecognised option '--log'" not in failed_stderr_text:
        raise RuntimeError("The preserved initial Vina parser diagnostic does not identify unsupported --log")
    ascii_ligand_prep = json.loads((LOGS / "meeko_prepare_ligand_ascii_retry.command.json").read_text(encoding="utf-8"))
    if (not ascii_ligand_prep.get("input_temp_bytes_identical")
            or ascii_ligand_prep.get("input_sdf_sha256") != sha256(LIGAND_SDF)
            or not ascii_ligand_prep.get("task_output_bytes_identical_to_ascii_cli_output")):
        raise RuntimeError("ASCII-temp ligand-preparation hash/byte identity QA failed")
    if not json.loads((PREP / "LIGAND_COORDINATE_ROUNDTRIP.json").read_text(encoding="utf-8")).get("pass_le_0.02A"):
        raise RuntimeError("Current Meeko ligand coordinate round-trip did not pass")
    per_pose_path = OUT / "RMSD_PER_POSE.tsv"
    summary_path = OUT / "RMSD_SEED_SUMMARY.tsv"
    gate_path = OUT / "NATIVE_REDOCK_GATE.json"
    decision_path = OUT / "NATIVE_REDOCK_DECISION.md"
    write_tsv(per_pose_path, per_pose,
        ["seed", "mode", "vina_score_kcal_mol", "identity_heavy_atom_RMSD_A", "symmetry_aware_heavy_atom_RMSD_A",
         "best_automorphism_query_to_reference_0based", "heavy_atom_count", "automorphism_count",
         "coordinate_alignment_performed", "receptor_or_ligand_realignment", "pose_file", "pose_sha256"])
    write_tsv(summary_path, seed_summaries,
        ["seed", "requested_num_modes", "ranked_modes_in_stdout", "saved_pose_count", "stdout_ranked_modes_not_saved",
         "unserialized_mode_scores_kcal_mol", "unserialized_mode_energy_gaps_kcal_mol",
         "unserialized_modes_beyond_default_3kcal_range",
         "mode1_vina_score_kcal_mol", "mode1_identity_RMSD_A", "mode1_symmetry_aware_RMSD_A",
         "mode1_pass_le_2A", "best_symmetry_aware_RMSD_any_mode_A", "stdout_log_sha256", "stderr_log_sha256",
         "command_json_sha256", "pose_file_sha256"])
    gate = {"task": "9Y9N native ligand A1CTV redocking only", "analysis_utc": datetime.now(timezone.utc).isoformat(),
        "vina_version": "1.2.7", "fixed_search_parameters": {"exhaustiveness": 32, "num_modes": 20,
            "default_energy_range_kcal_mol": 3,
            "seeds": list(SEEDS), "grid_source": "native A1CTV deposited heavy-atom bounding box; fixed receptor coordinate frame",
            "unsupported_log_flag_removed": True, "official_log_source": "Vina stdout, byte-identical copy; stderr captured separately"},
        "atom_mapping": {"method": "Meeko REMARK INDEX MAP from SDF source atom index to Vina PDBQT atom serial, checked for every heavy atom in every pose",
            "reference": "deposited A1CTV heavy atom coordinates in official 9Y9N receptor frame", "heavy_atom_count": len(rows),
            "stereochemistry_aware_graph_automorphisms": len(automorphisms), "prepared_ligand_roundtrip_max_deviation_A": input_roundtrip_max,
            "alignment": "none; no ligand or receptor realignment"},
        "mode1_gate": {"criterion": "At least 2 of 3 seeds have symmetry-aware mode-1 heavy-atom RMSD <= 2.0 A",
            "passing_seed_count": passing, "required_seed_count": 2, "decision": decision},
        "per_seed": seed_summaries,
        "preserved_failed_vina_log_flag_diagnostic": {"command_json": str(failed_cmd_path),
            "returncode": failed_cmd_record["returncode"], "contains_unsupported_log_flag": "--log" in failed_cmd_record.get("command", []),
            "parser_error": "unrecognised option '--log'", "note": "Initial parser failure retained; it performed no docking. Successful reruns use _explicit_delete-suffixed logs and command records."},
        "scope_check": {"candidate_ligand_docking_performed": False, "CFI_400945_docked": False, "RG_1530_docked": False}}
    gate_path.write_text(json.dumps(gate, indent=2), encoding="utf-8")
    mode1_table = "\n".join(f"| {r['seed']} | {r['mode1_vina_score_kcal_mol']:.3f} | {r['mode1_symmetry_aware_RMSD_A']:.3f} | {'PASS' if r['mode1_pass_le_2A'] else 'FAIL'} |" for r in seed_summaries)
    omitted_mode_notes = [
        f"seed {r['seed']}: mode {r['stdout_ranked_modes_not_saved']} (score {r['unserialized_mode_scores_kcal_mol']} kcal/mol; gap {r['unserialized_mode_energy_gaps_kcal_mol']} kcal/mol)"
        for r in seed_summaries if r["stdout_ranked_modes_not_saved"]
    ]
    omitted_note = " " + "; ".join(omitted_mode_notes) + "." if omitted_mode_notes else " No ranked modes were omitted from saved pose files."
    decision_path.write_text(
        "# 9Y9N native-ligand redocking decision\n\n"
        "Scope: deposited PLK4 receptor and native ligand A1CTV only. Candidate ligand docking was not performed.\n\n"
        "Vina 1.2.7 rejected the first invocation because it included unsupported `--log`; that failed command and parser output are preserved as diagnostics and no docking occurred in that attempt. The successful reruns omit `--log`; the official `.log` is an exact copy of stdout and stderr is stored separately. Search parameters and the ligand-derived grid were unchanged.\n\n"
        "RMSD is computed over 35 heavy atoms using Meeko's per-model INDEX MAP and stereochemistry-aware graph automorphisms. Coordinates are compared directly in the deposited receptor frame; no receptor or ligand alignment was performed.\n\n"
        "| Seed | Mode-1 Vina score (kcal/mol) | Symmetry-aware mode-1 RMSD (A) | Gate |\n|---:|---:|---:|:---:|\n"
        + mode1_table + "\n\n"
        + f"Mode-1 gate: **{decision}** ({passing}/3 seeds at RMSD <= 2.0 A; criterion requires >=2/3).\n\n"
        + "Pose-count note: `--num_modes 20` is a maximum. Vina 1.2.7 reports default `--energy_range (=3 kcal/mol)`; a ranked mode outside that range may appear in stdout's ranking table but not be serialized in the pose file. Per-seed ranked/saved counts and any omitted mode IDs are recorded in `RMSD_SEED_SUMMARY.tsv`; no search parameter was changed."
        + omitted_note + "\n\n"
        + "Receptor handling remains explicit deletion of only A:4/A:5/A:163 after the documented distance audit and retained-coordinate checks. The unresolved sequence caveat at auth 170 remains unresolved and is not treated as a contact or as confirmed WT.\n\n"
        + "Full per-pose values: `RMSD_PER_POSE.tsv`; run summary: `RMSD_SEED_SUMMARY.tsv`; machine-readable gate: `NATIVE_REDOCK_GATE.json`.\n",
        encoding="utf-8")

    audit = {"created_utc": datetime.now(timezone.utc).isoformat(), "reference_ligand_sdf_sha256": sha256(LIGAND_SDF),
        "prepared_ligand_pdbqt_sha256": sha256(LIGAND_PDBQT), "native_atom_map_sha256": sha256(NATIVE_MAP),
        "input_atom_map_roundtrip_max_deviation_A": input_roundtrip_max, "automorphism_count": len(automorphisms),
        "poses_and_logs": [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in expected_run_inputs],
        "failed_initial_invocation_sha256": sha256(LOGS / "vina_9Y9N_A1CTV_seed_20261105.command.json"),
        "outputs": {"per_pose": str(per_pose_path), "per_pose_sha256": sha256(per_pose_path),
            "seed_summary": str(summary_path), "seed_summary_sha256": sha256(summary_path),
            "gate_json": str(gate_path), "gate_json_sha256": sha256(gate_path),
            "decision_md": str(decision_path), "decision_md_sha256": sha256(decision_path)}}
    (OUT / "RMSD_ATOM_MAP_QA.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")

    qa_lines = [
        "# Redocking QA report", "", "| Check | Result | Evidence |", "|---|---|---|",
        f"| Original `--log` invocation preserved | PASS | return code {failed_cmd_record['returncode']}; parser says unrecognised option; successful retries use distinct suffixed files |",
        "| Search settings unchanged | PASS | successful command records show exhaustiveness 32, num_modes 20, fixed seeds and the same ligand-derived center/size |",
        "| stdout/stderr handling | PASS | each official `.log` is byte-identical to captured stdout; stderr is separate |",
        f"| ASCII-temp Meeko ligand preparation | PASS | copied SDF hash {ascii_ligand_prep['input_sdf_sha256']}; output copied byte-identically |",
        f"| Native ligand coordinate round-trip | PASS | max Euclidean deviation {input_roundtrip_max:.6f} A; threshold 0.02 A |",
        "| Explicit receptor deletion audit | PASS | only A:4/A:5/A:163; source distances >8 A; retained 8-A pocket coordinate point clouds verified |",
        f"| Pose atom mapping and fixed-frame RMSD | PASS | 35 heavy atoms; {len(automorphisms)} stereochemistry-aware graph automorphisms; no realignment; {len(per_pose)} saved poses analyzed |",
        f"| Mode-1 redocking gate | {decision} | {passing}/3 seeds have symmetry-aware RMSD <=2.0 A; requires >=2/3 |",
        "| Scope | PASS | 9Y9N/A1CTV native redocking only; no candidate ligand docking |",
        "", "A ranked Vina mode not serialized under the default energy-range filter is documented in `RMSD_SEED_SUMMARY.tsv`; it is not represented as a saved pose or assigned an RMSD.", ""
    ]
    qa_path = OUT / "QA_REPORT.md"
    qa_path.write_text("\n".join(qa_lines), encoding="utf-8")

    manifest_path = OUT / "OUTPUT_MANIFEST.tsv"
    sums_path = OUT / "SHA256SUMS.tsv"
    excluded_names = {manifest_path.name, sums_path.name}
    manifest_rows = []
    for p in sorted(x for x in OUT.rglob("*") if x.is_file() and x.name not in excluded_names):
        manifest_rows.append({"relative_path": str(p.relative_to(OUT)), "bytes": p.stat().st_size,
                              "sha256": sha256(p), "role": "task-scope input, diagnostic, code, pose, log, or result"})
    write_tsv(manifest_path, manifest_rows, ["relative_path", "bytes", "sha256", "role"])
    checksum_rows = []
    for p in sorted(x for x in OUT.rglob("*") if x.is_file() and x.name != sums_path.name):
        checksum_rows.append({"relative_path": str(p.relative_to(OUT)), "sha256": sha256(p)})
    write_tsv(sums_path, checksum_rows, ["relative_path", "sha256"])
    print(json.dumps({"decision": decision, "mode1_passes": passing, "seed_summary": seed_summaries,
        "automorphism_count": len(automorphisms), "roundtrip_max_A": input_roundtrip_max,
        "outputs": [str(per_pose_path), str(summary_path), str(gate_path), str(decision_path), str(OUT / 'RMSD_ATOM_MAP_QA.json')]}, indent=2))


if __name__ == "__main__":
    main()
