from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

# The fixed global launcher starts this bootstrap with the locked base Python.
# Re-execute the analysis body in the already provisioned task-scoped docking
# environment; no package discovery/install or global environment mutation.
_TASK_PY = Path(r"external_data/kpy_docking/python.exe")
if str(Path(sys.executable).resolve()).casefold() != str(_TASK_PY.resolve()).casefold():
    raise SystemExit(subprocess.call([str(_TASK_PY), str(Path(__file__).resolve())]))

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


TASK_ROOT = Path(r"external_data/KPY_FIG6F_R1_PLK4_STRUCTURAL_VALIDATION_FINAL_20261105T143618Z")
OUT = TASK_ROOT / "04_AGENT_C_REDOCKING"
SOURCE = Path(r"external_data/KPY_FIG6F_R1_PLK4_STRUCTURAL_VALIDATION_FINAL_20261105T143618Z/structures/9Y9N")
AGENT_A = TASK_ROOT / "02_AGENT_A_STRUCTURE"
ADJUDICATION = TASK_ROOT / "09_INDEPENDENT_QA" / "COORDINATOR_9Y9N_SEQUENCE_CAVEAT_ADJUDICATION.md"
ENV_PY = _TASK_PY
VINA = Path(r"external_data/KPY_FIG6_DEF_MULTIAGENT_FINAL_ANALYSIS_20261105T104019Z/04_AGENT_D_DOCKING/tools/vina_1.2.7_win.exe")
SEEDS = (20261105, 20261106, 20261107)

RAW = OUT / "raw_inputs"
PREP = OUT / "prepared"
RUNS = OUT / "runs"
LOGS = OUT / "logs"
for directory in (RAW, PREP, RUNS, LOGS):
    directory.mkdir(parents=True, exist_ok=True)

IDEAL_SDF = RAW / "A1CTV_ideal.sdf"
RECEPTOR_PDB = PREP / "9Y9N_chainA_deposited_ATOM_only.pdb"
RECEPTOR_PROBE = PREP / "meeko_explicit_delete_probe"
RECEPTOR_PDBQT = RECEPTOR_PROBE / "9Y9N_chainA_explicit_delete.pdbqt"
RECEPTOR_JSON = RECEPTOR_PROBE / "9Y9N_chainA_explicit_delete.json"
RECEPTOR_PREPARED_PDB = RECEPTOR_PROBE / "9Y9N_chainA_explicit_delete_prepared.pdb"
RECEPTOR_DELETE_AUDIT = RECEPTOR_PROBE / "EXPLICIT_DELETE_COORDINATE_VERIFICATION.json"
LIGAND_SDF = PREP / "9Y9N_A1CTV_native_heavy_coordinates_with_added_H.sdf"
LIGAND_PDBQT = PREP / "9Y9N_A1CTV_native_reference.pdbqt"
BOX_JSON = PREP / "9Y9N_A1CTV_native_box.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def clean(value: str | None) -> str:
    if value is None or value in {".", "?"}:
        return ""
    return str(value).strip()


def cif_category(block: gemmi.cif.Block, category: str) -> dict[str, list[str]]:
    return block.get_mmcif_category(category)


def pdb_atom_name(atom_name: str, element: str) -> str:
    if len(atom_name) < 4 and len(element) == 1 and not atom_name[0].isdigit():
        return f" {atom_name:<3}"
    return f"{atom_name:<4}"[:4]


def build_deposited_chain_pdb(atom_cat: dict[str, list[str]]) -> tuple[list[dict], list[dict]]:
    fields = ["group_PDB", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
              "label_asym_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv",
              "auth_seq_id", "auth_asym_id", "pdbx_PDB_ins_code", "pdbx_PDB_model_num"]
    n = len(atom_cat.get("group_PDB", []))
    raw = []
    for i in range(n):
        r = {k: atom_cat.get(k, [""] * n)[i] for k in fields}
        if clean(r["group_PDB"]) != "ATOM" or clean(r["auth_asym_id"]) != "A" or clean(r["pdbx_PDB_model_num"]) not in {"1", ""}:
            continue
        el = clean(r["type_symbol"]).upper()
        if el in {"H", "D"}:
            continue
        r.update({"element": el, "atom_name": clean(r["label_atom_id"]), "resname": clean(r["label_comp_id"]),
                  "alt": clean(r["label_alt_id"]), "chain": clean(r["auth_asym_id"]),
                  "resid": int(clean(r["auth_seq_id"])), "icode": clean(r["pdbx_PDB_ins_code"]),
                  "occupancy_f": float(clean(r["occupancy"]) or 1.0),
                  "x": float(clean(r["Cartn_x"])), "y": float(clean(r["Cartn_y"])), "z": float(clean(r["Cartn_z"])),
                  "b": float(clean(r["B_iso_or_equiv"]) or 0.0)})
        raw.append(r)
    # Resolve atom-site alternate locations deterministically: blank is preferred;
    # otherwise use highest occupancy, with A then lexical ID as tie-break.
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in raw:
        groups[(r["resid"], r["icode"], r["resname"], r["atom_name"])].append(r)
    chosen = []
    alt_audit = []
    for key, vals in groups.items():
        vals = sorted(vals, key=lambda x: (0 if not x["alt"] else 1,
                                           -x["occupancy_f"], 0 if x["alt"] == "A" else 1, x["alt"]))
        chosen.append(vals[0])
        if len(vals) > 1 or vals[0]["alt"]:
            alt_audit.append({"residue": key[2] + str(key[0]) + key[1], "atom_name": key[3],
                              "selected_altloc": vals[0]["alt"] or "blank", "selected_occupancy": vals[0]["occupancy_f"],
                              "observed_altlocs": ";".join(f"{v['alt'] or 'blank'}:{v['occupancy_f']:.3f}" for v in vals)})
    chosen.sort(key=lambda x: (x["resid"], x["icode"], x["atom_name"]))
    lines = []
    for serial, r in enumerate(chosen, start=1):
        if serial > 99999 or abs(r["resid"]) > 9999:
            raise RuntimeError("PDB fixed-column limit exceeded")
        line = (f"ATOM  {serial:5d} {pdb_atom_name(r['atom_name'], r['element'])}{' ':1s}{r['resname']:>3s} "
                f"{r['chain'][:1]:1s}{r['resid']:4d}{(r['icode'] or ' ')[:1]}   "
                f"{r['x']:8.3f}{r['y']:8.3f}{r['z']:8.3f}{r['occupancy_f']:6.2f}{r['b']:6.2f}          {r['element']:>2s}  ")
        lines.append(line)
    RECEPTOR_PDB.write_text("\n".join(lines + ["TER", "END", ""]), encoding="ascii")
    return chosen, alt_audit


def get_native_ligand_atoms(atom_cat: dict[str, list[str]]) -> list[dict]:
    fields = ["group_PDB", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
              "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "auth_seq_id", "auth_asym_id", "pdbx_PDB_model_num"]
    n = len(atom_cat.get("group_PDB", []))
    by_name: dict[str, list[dict]] = defaultdict(list)
    for i in range(n):
        r = {k: atom_cat.get(k, [""] * n)[i] for k in fields}
        if clean(r["group_PDB"]) != "HETATM" or clean(r["label_comp_id"]) != "A1CTV" or clean(r["auth_asym_id"]) != "A" or clean(r["auth_seq_id"]) != "301" or clean(r["pdbx_PDB_model_num"]) not in {"1", ""}:
            continue
        el = clean(r["type_symbol"]).upper()
        if el in {"H", "D"}:
            continue
        by_name[clean(r["label_atom_id"])].append({"atom_name": clean(r["label_atom_id"]), "element": el,
            "alt": clean(r["label_alt_id"]), "occupancy": float(clean(r["occupancy"]) or 1),
            "xyz": [float(clean(r[k])) for k in ("Cartn_x", "Cartn_y", "Cartn_z")]})
    atoms = []
    for name, vals in by_name.items():
        vals.sort(key=lambda x: (0 if not x["alt"] else 1, -x["occupancy"], 0 if x["alt"] == "A" else 1, x["alt"]))
        if len(vals) > 1 and any(v["alt"] for v in vals):
            raise RuntimeError(f"A1CTV ligand has alternate conformer for {name}; resolve explicitly before docking")
        if len(vals) != 1:
            raise RuntimeError(f"Duplicate native ligand atom name {name}")
        atoms.append(vals[0])
    return atoms


def run_logged(command: list[str], stem: str) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(command, text=True, capture_output=True, cwd=str(OUT))
    (LOGS / f"{stem}.stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (LOGS / f"{stem}.stderr.txt").write_text(proc.stderr, encoding="utf-8")
    (LOGS / f"{stem}.command.json").write_text(json.dumps({"command": command, "returncode": proc.returncode}, indent=2), encoding="utf-8")
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({proc.returncode}); see {LOGS / (stem + '.stderr.txt')}")
    return proc


def prepare_ligand_ascii_cli() -> dict:
    """Run the original Meeko CLI through an ASCII-only temporary input/output path."""
    temp_parent = Path(tempfile.gettempdir())
    if not str(temp_parent).isascii():
        raise RuntimeError(f"System temporary directory is not ASCII-only: {temp_parent}")
    with tempfile.TemporaryDirectory(prefix="kpy9y9n_meeko_", dir=str(temp_parent)) as td:
        temp = Path(td)
        sdf_ascii = temp / "native_A1CTV.sdf"
        pdbqt_ascii = temp / "native_A1CTV.pdbqt"
        sdf_bytes = LIGAND_SDF.read_bytes()
        sdf_ascii.write_bytes(sdf_bytes)
        source_hash = sha256(LIGAND_SDF)
        temp_hash = sha256(sdf_ascii)
        if source_hash != temp_hash or sdf_ascii.read_bytes() != sdf_bytes:
            raise RuntimeError("ASCII-temp SDF copy is not byte-identical to the task SDF")
        cmd = [str(ENV_PY), "-m", "meeko.cli.mk_prepare_ligand", "-i", str(sdf_ascii),
               "-o", str(pdbqt_ascii), "--add_index_map", "-v"]
        proc = subprocess.run(cmd, cwd=td, text=True, capture_output=True)
        (LOGS / "meeko_prepare_ligand_ascii_retry.stdout.txt").write_text(proc.stdout, encoding="utf-8")
        (LOGS / "meeko_prepare_ligand_ascii_retry.stderr.txt").write_text(proc.stderr, encoding="utf-8")
        record = {"method": "Meeko 0.8.0 official CLI on ASCII-only temporary path",
                  "input_sdf_task_path": str(LIGAND_SDF), "input_sdf_temp_path": str(sdf_ascii),
                  "input_sdf_sha256": source_hash, "temp_sdf_sha256": temp_hash,
                  "input_temp_bytes_identical": sdf_ascii.read_bytes() == sdf_bytes,
                  "output_pdbqt_temp_path": str(pdbqt_ascii), "command": cmd, "returncode": proc.returncode,
                  "stdout": proc.stdout, "stderr": proc.stderr,
                  "options": ["Meeko defaults", "--add_index_map", "-v (logging only)"],
                  "initial_unicode_path_cli_failure_command_json": str(LOGS / "meeko_prepare_ligand.command.json"),
                  "unicode_api_intermediate_sha256": sha256(LIGAND_PDBQT) if LIGAND_PDBQT.is_file() else None}
        (LOGS / "meeko_prepare_ligand_ascii_retry.command.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
        if proc.returncode != 0 or not pdbqt_ascii.is_file() or pdbqt_ascii.stat().st_size == 0:
            raise RuntimeError("Meeko CLI failed on ASCII temp path; inspect meeko_prepare_ligand_ascii_retry logs")
        # Preserve the previously generated, round-trip-verified API output separately.
        api_backup = PREP / "9Y9N_A1CTV_native_reference_api_workaround.pdbqt"
        if LIGAND_PDBQT.is_file() and not api_backup.exists():
            shutil.copyfile(LIGAND_PDBQT, api_backup)
        output_bytes = pdbqt_ascii.read_bytes()
        LIGAND_PDBQT.write_bytes(output_bytes)
        record["task_output_pdbqt"] = str(LIGAND_PDBQT)
        record["task_output_pdbqt_sha256"] = sha256(LIGAND_PDBQT)
        record["task_output_bytes_identical_to_ascii_cli_output"] = LIGAND_PDBQT.read_bytes() == output_bytes
        record["api_workaround_backup"] = str(api_backup) if api_backup.exists() else None
        record["api_workaround_backup_sha256"] = sha256(api_backup) if api_backup.exists() else None
        (LOGS / "meeko_prepare_ligand_ascii_retry.command.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
        if not record["task_output_bytes_identical_to_ascii_cli_output"]:
            raise RuntimeError("Copied Meeko PDBQT differs from ASCII-temp CLI output")
        return record


def main() -> None:
    required = [SOURCE / "9Y9N.cif", SOURCE / "A1CTV.cif", SOURCE / "9y9n_full_validation.pdf", IDEAL_SDF,
                AGENT_A / "PLK4_RECEPTOR_SELECTION.md", AGENT_A / "PLK4_LIGAND_VALIDATION.tsv",
                AGENT_A / "PLK4_POCKET_COMPLETENESS.tsv", ADJUDICATION, VINA, ENV_PY,
                OUT / "logs" / "UNMATCHED_RESIDUE_NATIVE_POCKET_AUDIT.tsv", RECEPTOR_DELETE_AUDIT,
                RECEPTOR_PROBE / "EXPLICIT_DELETE_COORDINATE_VERIFICATION.md", RECEPTOR_PDBQT,
                RECEPTOR_JSON, RECEPTOR_PREPARED_PDB]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise FileNotFoundError("Missing frozen/preflight inputs: " + "; ".join(missing))

    # Record read-only inputs and frozen source decisions before preparation.
    role_map = {
        SOURCE / "9Y9N.cif": "official RCSB deposited experimental structure; receptor and ligand coordinate source",
        SOURCE / "A1CTV.cif": "official RCSB CCD component atom/bond identity",
        SOURCE / "9y9n_full_validation.pdf": "official wwPDB ligand density/geometry QC source",
        IDEAL_SDF: "official RCSB CCD ideal chemical graph/stereochemistry; only used to define chemistry, not pose coordinates",
        AGENT_A / "PLK4_RECEPTOR_SELECTION.md": "read-only Agent A structure selection and caveat",
        AGENT_A / "PLK4_LIGAND_VALIDATION.tsv": "read-only Agent A ligand validation metrics",
        AGENT_A / "PLK4_POCKET_COMPLETENESS.tsv": "read-only deposited-coordinate ligand-distance and residue-completeness audit",
        ADJUDICATION: "coordinator adjudication of unresolved residue 170 sequence discrepancy",
        VINA: "frozen AutoDock Vina 1.2.7 executable",
        ENV_PY: "task-scoped docking Python executable",
        OUT / "logs" / "UNMATCHED_RESIDUE_NATIVE_POCKET_AUDIT.tsv": "independent native ligand distance and expected heavy atom audit for Meeko-unmatched residues",
        RECEPTOR_DELETE_AUDIT: "verified explicit deletion list and retained coordinate comparison",
        RECEPTOR_PROBE / "EXPLICIT_DELETE_COORDINATE_VERIFICATION.md": "human-readable explicit deletion and coordinate verification",
        RECEPTOR_PDBQT: "Meeko prepared receptor after explicit deletion of only A:4/A:5/A:163",
        RECEPTOR_JSON: "Meeko parameterized receptor object from same explicit-delete preparation",
        RECEPTOR_PREPARED_PDB: "Meeko prepared atom coordinates used for coordinate identity verification"
    }
    write_tsv(OUT / "INPUT_HASHES.tsv", [{"path": str(p), "role": role_map[p], "bytes": p.stat().st_size,
               "sha256": sha256(p)} for p in required], ["path", "role", "bytes", "sha256"])

    doc = gemmi.cif.read_file(str(SOURCE / "9Y9N.cif"))
    block = doc.sole_block()
    atom_cat = cif_category(block, "_atom_site.")
    receptor_atoms, alt_audit = build_deposited_chain_pdb(atom_cat)
    native_atoms = get_native_ligand_atoms(atom_cat)
    if len({(r["resid"], r["icode"], r["atom_name"]) for r in receptor_atoms}) != len(receptor_atoms):
        raise RuntimeError("Duplicate receptor atom key after altloc resolution")
    write_tsv(PREP / "RECEPTOR_ALTLOC_SELECTION.tsv", alt_audit,
              ["residue", "atom_name", "selected_altloc", "selected_occupancy", "observed_altlocs"])

    # Read CCD graph from official ideal SDF, then verify its atom order against
    # the official CCD CIF ideal coordinates and atom-site names before assigning
    # the experimental heavy-atom conformer in the deposited frame.
    ccd_doc = gemmi.cif.read_file(str(SOURCE / "A1CTV.cif"))
    ccd = ccd_doc.sole_block()
    ca = cif_category(ccd, "_chem_comp_atom.")
    atom_ids = ca["atom_id"]
    elements = [clean(x).upper() for x in ca["type_symbol"]]
    charges = [int(float(clean(x) or 0)) for x in ca["charge"]]
    ideal_xyz = np.asarray([[float(ca[k][i]) for k in ("pdbx_model_Cartn_x_ideal", "pdbx_model_Cartn_y_ideal", "pdbx_model_Cartn_z_ideal")] for i in range(len(atom_ids))], dtype=float)
    if len(atom_ids) != len(set(atom_ids)):
        raise RuntimeError("Duplicate CCD atom names")
    sdf_text = IDEAL_SDF.read_text(encoding="ascii").split("$$$$")[0]
    template = Chem.MolFromMolBlock(sdf_text, removeHs=False, sanitize=False, strictParsing=False)
    if template is None:
        raise RuntimeError("Could not parse official A1CTV ideal SDF")
    Chem.SanitizeMol(template)
    if template.GetNumAtoms() != len(atom_ids) or template.GetNumBonds() != len(cif_category(ccd, "_chem_comp_bond.")["atom_id_1"]):
        raise RuntimeError("CCD CIF and official ideal SDF graph sizes differ")
    sdf_elements = [a.GetSymbol().upper() for a in template.GetAtoms()]
    if sdf_elements != elements:
        raise RuntimeError("CCD atom order does not match official SDF atom order by element")
    sdf_xyz = np.asarray(template.GetConformer().GetPositions(), dtype=float)
    max_ideal_delta = float(np.max(np.linalg.norm(sdf_xyz - ideal_xyz, axis=1)))
    if max_ideal_delta > 0.003:
        raise RuntimeError(f"Official SDF/CIF ideal atom order or coordinates mismatch: {max_ideal_delta:.6f} A")
    native_map = {a["atom_name"]: a for a in native_atoms}
    heavy_indices = [i for i, el in enumerate(elements) if el not in {"H", "D"}]
    heavy_names = [atom_ids[i] for i in heavy_indices]
    if len(native_map) != 35 or set(native_map) != set(heavy_names):
        raise RuntimeError(f"Native A1CTV atom names do not exactly match CCD heavy atoms: native={len(native_map)}, CCD={len(heavy_names)}")
    for idx, atom_name in zip(heavy_indices, heavy_names):
        if native_map[atom_name]["element"] != elements[idx]:
            raise RuntimeError(f"Element mismatch at native atom {atom_name}")

    # Build a heavy-atom-only ligand conformer from experimental coordinates.
    heavy_mol = Chem.RemoveHs(template)
    if heavy_mol.GetNumAtoms() != len(heavy_names) or [a.GetSymbol().upper() for a in heavy_mol.GetAtoms()] != [elements[i] for i in heavy_indices]:
        raise RuntimeError("Heavy-atom graph/index order is not consistent with CCD atom rows")
    heavy_mol.RemoveAllConformers()
    conf = Chem.Conformer(heavy_mol.GetNumAtoms())
    conf.Set3D(True)
    atom_map_rows = []
    for heavy_idx, ccd_idx in enumerate(heavy_indices):
        atom_name = atom_ids[ccd_idx]
        rec = native_map[atom_name]
        conf.SetAtomPosition(heavy_idx, rec["xyz"])
        heavy_mol.GetAtomWithIdx(heavy_idx).SetProp("atom_name", atom_name)
        heavy_mol.GetAtomWithIdx(heavy_idx).SetProp("_TriposAtomName", atom_name)
        atom_map_rows.append({"input_heavy_index_0based": heavy_idx, "meeko_source_index_1based": heavy_idx + 1,
            "ccd_atom_id": atom_name, "element": elements[ccd_idx], "auth_chain": "A", "auth_residue": 301,
            "altloc": rec["alt"] or "blank", "occupancy": rec["occupancy"],
            "x_A": rec["xyz"][0], "y_A": rec["xyz"][1], "z_A": rec["xyz"][2],
            "formal_charge_ccd": charges[ccd_idx]})
    heavy_mol.AddConformer(conf, assignId=True)
    ligand = Chem.AddHs(heavy_mol, addCoords=True)
    ligand.SetProp("_Name", "9Y9N_A1CTV_native_bound_pose")
    ligand.SetProp("pdb_id", "9Y9N")
    ligand.SetProp("ccd_id", "A1CTV")
    ligand.SetProp("coordinate_source", "RCSB 9Y9N mmCIF atom_site, auth chain A residue 301; fixed deposited coordinate frame")
    ligand.SetProp("chemical_graph_source", "RCSB A1CTV ideal SDF/CCD; official atom ordering verified against CCD CIF ideal coordinates")
    ligand.SetProp("hydrogen_policy", "Remove ideal-coordinate hydrogens; regenerate explicit H with RDKit AddHs(addCoords=True) after transferring deposited heavy-atom coordinates")
    ligand.SetProp("formal_net_charge_ccd", str(sum(charges)))
    # Use Python's wide-path file I/O; this Windows RDKit build does not open
    # output paths containing the Chinese task-root characters directly.
    LIGAND_SDF.write_text(Chem.MolToMolBlock(ligand) + "\n$$$$\n", encoding="ascii")
    write_tsv(PREP / "NATIVE_LIGAND_ATOM_MAP.tsv", atom_map_rows)

    xyz = np.asarray([native_map[n]["xyz"] for n in heavy_names], dtype=float)
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    center, size = (lo + hi) / 2.0, (hi - lo) + 8.0
    box = {"pdb_id": "9Y9N", "native_ligand_ccd": "A1CTV", "auth_instance": "A:301",
        "coordinate_frame": "official deposited 9Y9N receptor coordinates; no realignment",
        "center_A": center.tolist(), "size_A": size.tolist(), "padding_total_A": 8.0,
        "padding_each_face_A": 4.0, "ligand_bbox_min_A": lo.tolist(), "ligand_bbox_max_A": hi.tolist(),
        "heavy_atom_count": len(heavy_names), "box_rule": "component-wise heavy-atom min/max then add 8.0 A to each axis extent"}
    BOX_JSON.write_text(json.dumps(box, indent=2), encoding="utf-8")

    # Do not rerun automatic bad-residue deletion. The explicit Meeko probe was
    # accepted only after per-residue distances and exact retained coordinate
    # point-cloud identity were independently verified.
    delete_audit = json.loads(RECEPTOR_DELETE_AUDIT.read_text(encoding="utf-8"))
    if delete_audit.get("verdict") != "PASS":
        raise RuntimeError("Explicit Meeko residue deletion/coordinate verification did not PASS")
    if delete_audit.get("raw_input_pdb_hash_and_deposit_crosscheck", {}).get("raw_atom_only_pdb_sha256") != sha256(RECEPTOR_PDB):
        raise RuntimeError("Raw deposited ATOM-only receptor hash differs from the explicit-delete probe input")
    if delete_audit.get("output_receptor_pdbqt_sha256") != sha256(RECEPTOR_PDBQT):
        raise RuntimeError("Explicit-delete receptor PDBQT changed after coordinate verification")
    if delete_audit.get("output_prepared_pdb_sha256") != sha256(RECEPTOR_PREPARED_PDB):
        raise RuntimeError("Explicit-delete prepared PDB changed after coordinate verification")
    if not delete_audit.get("coordinate_cloud_audit", {}).get("retained_coordinate_clouds_exact_8A_pocket"):
        raise RuntimeError("Retained 8-A pocket heavy-atom coordinates are not exactly identical")
    ligand_prep = prepare_ligand_ascii_cli()

    preparation = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "scope": "9Y9N native ligand A1CTV redocking only",
        "source_receptor": str(SOURCE / "9Y9N.cif"), "receptor_chain": "author chain A", "receptor_input_atom_records": len(receptor_atoms),
        "receptor_unique_residues": len({(r['resid'],r['icode'],r['resname']) for r in receptor_atoms}),
        "receptor_includes": "deposited ATOM protein heavy atoms only; ligand, waters, ions and other HETATM removed; no residue rebuilding or minimization",
        "receptor_altloc_policy": "blank altloc preferred; otherwise highest occupancy, tie A then lexical",
        "receptor_bad_residue_policy": "Meeko explicit --delete_residues A:4,5,163 only, after source-coordinate audit showed minimum native-ligand heavy-atom distances of 12.047872, 14.058198, and 11.690559 A, respectively. No --allow_bad_res / --delete_bad_res / box-radius deletion, atom addition, residue repair, minimization, or receptor mutation. Meeko coordinate audit found exact retained heavy-atom coordinate point-cloud identity for all residues and the full 8-A pocket; 112 atom-name-to-coordinate assignments among symmetry-equivalent LEU/PHE/TYR sidechain atoms were permuted in output serialization, with zero coordinate-point changes; see EXPLICIT_DELETE_COORDINATE_VERIFICATION.json and MEEKO_RETAINED_COORDINATE_DIFFERENCES.tsv.",
        "native_ligand": {"ccd": "A1CTV", "auth_chain": "A", "auth_residue": 301, "observed_heavy_atoms": len(native_atoms),
            "hydrogens_in_prepared_sdf": ligand.GetNumAtoms()-ligand.GetNumHeavyAtoms(), "formal_charge_ccd": sum(charges),
            "meeko_preparation": ligand_prep,
            "atom_name_map": "exact CCD atom_id to deposited label_atom_id, one-to-one; ideal SDF atom ordering verified against CCD CIF ideal coordinates (max coordinate difference %.6f A)" % max_ideal_delta,
            "altloc_policy": "all 35 heavy atoms have a single blank-altloc coordinate; no ligand alternate conformer selected",
            "protonation": "official neutral CCD form (net formal charge 0); explicit hydrogens regenerated by RDKit from CCD valence graph after experimental heavy coordinates; no pH-based protonation enumeration"},
        "box": box, "receptor_delete_coordinate_verification": delete_audit,
        "agent_A_validation": {"coordinate_completeness": "35/35 heavy atoms", "RSCC": 0.91, "RSR": 0.10,
            "bond_outliers": "1/39", "angle_outliers": "3/63", "chirality_ring_outliers": "none"},
        "receptor_caveat": "Coordinator adjudication: construct label_seq_id 167 / entity polymer sequence ASP / PDB seq 170 maps to UniProt O00444 position 170 THR, but residues 165-188 are unobserved and atom_site has zero protein atoms at auth 170. This is a construct-sequence/reference discrepancy in an unresolved segment, not an atom-level contact. Receptor is not called confirmed WT.",
        "tools": {"python": str(ENV_PY), "python_version": sys.version, "rdkit": Chem.rdBase.rdkitVersion,
            "vina": str(VINA), "vina_version": "AutoDock Vina v1.2.7", "meeko_version": "0.8.0", "gemmi_version": gemmi.__version__},
        "requested_vina_parameters": {"exhaustiveness": 32, "num_modes": 20, "seeds": list(SEEDS),
            "scoring_function": "Vina default", "cpu": "Vina default (not overridden)", "no_parameter_tuning": True}}
    prep_qa_path = PREP / "PREPARATION_QA.json"
    previous_prep_qa = PREP / "PREPARATION_QA_unicode_api_attempt_before_ascii_cli.json"
    if prep_qa_path.is_file() and not previous_prep_qa.exists():
        shutil.copyfile(prep_qa_path, previous_prep_qa)
    (PREP / "PREPARATION_QA.json").write_text(json.dumps(preparation, indent=2), encoding="utf-8")

    # Verify Meeko ligand atom map round-trips the reference heavy-atom coordinates.
    map_dict: dict[int, int] = {}
    pdbqt_atoms = {}
    for line in LIGAND_PDBQT.read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith("REMARK INDEX MAP"):
            vals = [int(x) for x in line.split()[3:]]
            if len(vals) % 2:
                raise RuntimeError("Odd Meeko INDEX MAP token count")
            map_dict.update({vals[i]: vals[i+1] for i in range(0, len(vals), 2)})
        elif line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            pdbqt_atoms[serial] = np.asarray([float(line[a:b]) for a,b in ((30,38),(38,46),(46,54))])
    if len(map_dict) < len(heavy_names):
        raise RuntimeError(f"Meeko INDEX MAP contains {len(map_dict)} entries, fewer than {len(heavy_names)} heavy atoms")
    ref_xyz = np.asarray([conf.GetAtomPosition(i) for i in range(len(heavy_names))], dtype=float)
    roundtrip = np.asarray([pdbqt_atoms[map_dict[i+1]] for i in range(len(heavy_names))], dtype=float)
    max_roundtrip = float(np.linalg.norm(ref_xyz-roundtrip, axis=1).max())
    roundtrip_path = PREP / "LIGAND_COORDINATE_ROUNDTRIP.json"
    previous_roundtrip = PREP / "LIGAND_COORDINATE_ROUNDTRIP_unicode_api_attempt.json"
    if roundtrip_path.is_file() and not previous_roundtrip.exists():
        shutil.copyfile(roundtrip_path, previous_roundtrip)
    (PREP / "LIGAND_COORDINATE_ROUNDTRIP.json").write_text(json.dumps({"heavy_atom_count": len(heavy_names),
        "meeko_index_map_entries": len(map_dict), "max_abs_euclidean_deviation_A": max_roundtrip,
        "rms_deviation_A": float(np.sqrt(np.mean(np.sum((ref_xyz-roundtrip)**2,axis=1)))),
        "pass_le_0.02A": max_roundtrip <= 0.02}, indent=2), encoding="utf-8")
    if max_roundtrip > 0.02:
        raise RuntimeError(f"Ligand atom mapping/coordinate roundtrip failed: {max_roundtrip:.6f} A")

    command_rows = []
    for seed in SEEDS:
        # Keep the earlier unsupported --log parse failure intact as a diagnostic.
        run_stem = f"vina_9Y9N_A1CTV_seed_{seed}_explicit_delete"
        out_pose = RUNS / f"9Y9N_A1CTV_seed_{seed}_explicit_delete_poses.pdbqt"
        vina_log = LOGS / f"{run_stem}.log"
        stdout_path = LOGS / f"{run_stem}.stdout.txt"
        stderr_path = LOGS / f"{run_stem}.stderr.txt"
        cmd = [str(VINA), "--receptor", str(RECEPTOR_PDBQT), "--ligand", str(LIGAND_PDBQT),
               "--center_x", f"{center[0]:.6f}", "--center_y", f"{center[1]:.6f}", "--center_z", f"{center[2]:.6f}",
               "--size_x", f"{size[0]:.6f}", "--size_y", f"{size[1]:.6f}", "--size_z", f"{size[2]:.6f}",
               "--exhaustiveness", "32", "--num_modes", "20", "--seed", str(seed), "--out", str(out_pose),
               "--verbosity", "2"]
        start = datetime.now(timezone.utc).isoformat()
        proc = subprocess.run(cmd, text=True, capture_output=True, cwd=str(OUT))
        stdout_path.write_text(proc.stdout, encoding="utf-8")
        stderr_path.write_text(proc.stderr, encoding="utf-8")
        # The official Vina log is stdout only. Keep stderr as a separate
        # diagnostic stream, as requested; do not merge the two streams.
        vina_log.write_text(proc.stdout, encoding="utf-8")
        cmd_record = {"seed": seed, "start_utc": start, "end_utc": datetime.now(timezone.utc).isoformat(),
            "returncode": proc.returncode, "command": cmd, "pose_file": str(out_pose), "vina_log": str(vina_log),
            "stdout": str(stdout_path), "stderr": str(stderr_path)}
        # The unsuffixed command JSON belongs to the earlier rejected
        # --log invocation. Never overwrite that syntax diagnostic.
        (LOGS / f"vina_9Y9N_A1CTV_seed_{seed}_explicit_delete.command.json").write_text(
            json.dumps(cmd_record, indent=2), encoding="utf-8")
        command_rows.append(cmd_record)
        if proc.returncode != 0 or not out_pose.is_file() or out_pose.stat().st_size == 0:
            raise RuntimeError(f"Vina failed for seed {seed}; see {stderr_path} and {vina_log}")
        print(f"Completed seed {seed}: {out_pose.stat().st_size} bytes; log={vina_log}", flush=True)

    write_tsv(OUT / "VINA_RUNS.tsv", command_rows,
        ["seed", "start_utc", "end_utc", "returncode", "pose_file", "vina_log", "stdout", "stderr"])
    print(json.dumps({"receptor_atoms": len(receptor_atoms), "native_ligand_heavy_atoms": len(native_atoms),
        "box": box, "native_pose_roundtrip_max_A": max_roundtrip, "seeds_completed": list(SEEDS)}, indent=2))


if __name__ == "__main__":
    main()
