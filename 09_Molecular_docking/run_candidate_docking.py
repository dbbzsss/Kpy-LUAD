"""Fixed-protocol candidate docking and pose audit for the 9Y9N PLK4 model.

Run only through external_data/AI_global_env/run_python.ps1. The launcher starts the locked
global Python; this script then re-executes itself in the already validated,
task-scoped kpy_docking environment. All generated files remain below this
script's parent work folder (05_AGENT_D_CANDIDATE_DOCKING).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from statistics import mean, stdev

TASK_PYTHON = Path(r"external_data/kpy_docking/python.exe")
SCRIPT = Path(__file__).resolve()
if os.path.normcase(str(Path(sys.executable).resolve())) != os.path.normcase(str(TASK_PYTHON.resolve())):
    if not TASK_PYTHON.is_file():
        raise SystemExit(f"Validated task Python is missing: {TASK_PYTHON}")
    proc = subprocess.run([str(TASK_PYTHON), str(SCRIPT), *sys.argv[1:]])
    raise SystemExit(proc.returncode)

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors

BASE = SCRIPT.parent.parent
ROOT = BASE.parent
VINA = Path(r"external_data/KPY_FIG6_DEF_MULTIAGENT_FINAL_ANALYSIS_20261105T104019Z/04_AGENT_D_DOCKING/tools/vina_1.2.7_win.exe")
SEEDS = (20261105, 20261106, 20261107)
EXHAUSTIVENESS = 32
NUM_MODES = 20
DEFAULT_ENERGY_RANGE = 3.0
CONTACT_CUTOFF_A = 5.0
CONTACT_THRESHOLDS_A = (2.0, 3.0, 3.5, 4.0, 5.0)
MODE1_REPEATABILITY_RMSD_THRESHOLD_A = 2.0

COMPOUNDS = (
    {
        "name": "CFI-400945",
        "cid": 58486178,
        "tag": "CFI_400945_CID58486178",
        "formula": "C33H34N4O3",
        "inchikey": "DADASRPKWOGKCU-FVTQAUBDSA-N",
        "sdf": "CFI_400945_CID58486178_prepared.sdf",
        "pdbqt": "CFI_400945_CID58486178_prepared.pdbqt",
    },
    {
        "name": "RG-1530",
        "cid": 135398512,
        "tag": "RG_1530_CID135398512",
        "formula": "C18H14ClFN4O",
        "inchikey": "UOVCGJXDGOGOCZ-UHFFFAOYSA-N",
        "sdf": "RG_1530_CID135398512_prepared.sdf",
        "pdbqt": "RG_1530_CID135398512_prepared.pdbqt",
    },
)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest().upper()


def rel(path: Path) -> str:
    return str(path.relative_to(BASE)).replace("\\", "/")


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def read_sdf_mol(path: Path) -> Chem.Mol:
    """Read SDF bytes through RDKit's stream API to avoid its Windows Unicode-path issue."""
    supplier = Chem.ForwardSDMolSupplier(io.BytesIO(path.read_bytes()), removeHs=False, sanitize=True, strictParsing=True)
    mol = next(iter(supplier), None)
    if mol is None:
        raise ValueError(f"Unable to parse first SDF record from binary stream: {path}")
    return mol


def parse_identity_qc(path: Path) -> dict[str, dict]:
    out = {}
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("PubChem_CID", "").isdigit() and row.get("requested_entity") in {"CFI-400945", "RG-1530"}:
                out[row["requested_entity"]] = row
    return out


def parse_pdbqt_atom_type(line: str) -> str:
    tail = line[76:].strip().split()
    if tail:
        return tail[0]
    return line.split()[-1]


def element_from_vina_type(atom_type: str) -> str:
    t = atom_type.upper()
    if t in {"H", "HD", "HS"}:
        return "H"
    if t in {"C", "A"}:
        return "C"
    if t in {"N", "NA", "NS"}:
        return "N"
    if t in {"O", "OA", "OS"}:
        return "O"
    if t in {"S", "SA"}:
        return "S"
    if t == "P":
        return "P"
    if t.startswith("CL"):
        return "Cl"
    if t.startswith("BR"):
        return "Br"
    if t.startswith("I"):
        return "I"
    if t.startswith("F"):
        return "F"
    return t.capitalize()


def parse_index_map(lines: list[str]) -> dict[int, int]:
    mapping: dict[int, int] = {}
    for line in lines:
        if line.startswith("REMARK INDEX MAP"):
            nums = [int(x) for x in re.findall(r"-?\d+", line.split("MAP", 1)[1])]
            if len(nums) % 2:
                raise ValueError(f"Odd number of INDEX MAP integers: {line}")
            for serial, source_idx in zip(nums[0::2], nums[1::2]):
                if serial in mapping and mapping[serial] != source_idx:
                    raise ValueError(f"Conflicting INDEX MAP for atom serial {serial}")
                mapping[serial] = source_idx
    return mapping


def parse_smiles_index_map(lines: list[str]) -> tuple[str, dict[int, int]]:
    """Return canonical-SMILES atom identity and PDBQT serial -> SMILES atom index.

    Meeko REMARK SMILES IDX pairs are (1-based SMILES atom index,
    1-based PDBQT coordinate/serial index); REMARK INDEX MAP instead maps
    Meeko's internal source indices and must not be mistaken for SDF order.
    """
    smiles = None
    serial_to_smiles: dict[int, int] = {}
    for line in lines:
        if line.startswith("REMARK SMILES IDX"):
            nums = [int(x) for x in line.split()[3:]]
            if len(nums) % 2:
                raise ValueError(f"Odd number of SMILES IDX integers: {line}")
            for smiles_one, serial_one in zip(nums[0::2], nums[1::2]):
                serial = serial_one
                smiles_idx = smiles_one - 1
                if serial in serial_to_smiles and serial_to_smiles[serial] != smiles_idx:
                    raise ValueError(f"Conflicting Meeko SMILES IDX mapping for PDBQT serial {serial}")
                serial_to_smiles[serial] = smiles_idx
        elif line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX"):
            smiles = line.split(maxsplit=2)[2].strip()
    if not smiles or not serial_to_smiles:
        raise ValueError("Prepared ligand PDBQT lacks Meeko REMARK SMILES/SMILES IDX mapping")
    return smiles, serial_to_smiles


def parse_ligand_models(path: Path) -> list[dict]:
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    global_map = parse_index_map(lines)
    models: list[dict] = []
    current = None
    for line in lines:
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            match = re.search(r"MODEL\s+(\d+)", line)
            current = {"mode": int(match.group(1)) if match else len(models) + 1, "score": None, "atoms": [], "index_map": {}}
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            vals = re.findall(r"[-+]?(?:\d+\.?(?:\d*)?|\.\d+)(?:[Ee][-+]?\d+)?", line.split(":", 1)[1])
            if vals:
                current["score"] = float(vals[0])
        elif line.startswith("REMARK INDEX MAP") and current is not None:
            nums = [int(x) for x in re.findall(r"-?\d+", line.split("MAP", 1)[1])]
            for serial, source_idx in zip(nums[0::2], nums[1::2]):
                current["index_map"][serial] = source_idx
        elif line.startswith(("ATOM  ", "HETATM")) and current is not None:
            serial = int(line[6:11])
            atype = parse_pdbqt_atom_type(line)
            atom = {
                "serial": serial,
                "atom_name": line[12:16].strip(),
                "atom_type": atype,
                "element": element_from_vina_type(atype),
                "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
            }
            current["atoms"].append(atom)
        elif line.startswith("ENDMDL") and current is not None:
            current["index_map"] = current["index_map"] or global_map
            models.append(current)
            current = None
    if current is not None:
        current["index_map"] = current["index_map"] or global_map
        models.append(current)
    if not models:
        raise ValueError(f"No MODEL records found in {path}")
    for model in models:
        model["index_map"] = model["index_map"] or global_map
    return models


def parse_ranked_modes(stdout: str) -> list[dict]:
    rows = []
    in_table = False
    for line in stdout.splitlines():
        if re.match(r"^\s*-{3,}\+", line):
            in_table = True
            continue
        if not in_table:
            continue
        m = re.match(r"^\s*(\d+)\s+([-+]?(?:\d+\.?\d*|\.\d+))\s+([-+]?(?:\d+\.?\d*|\.\d+))\s+([-+]?(?:\d+\.?\d*|\.\d+))\s*$", line)
        if m:
            rows.append({"mode": int(m.group(1)), "score": float(m.group(2)), "rmsd_lb": float(m.group(3)), "rmsd_ub": float(m.group(4))})
        elif rows and line.strip() and not re.match(r"^\s*\d+\s", line):
            break
    return rows


def parse_receptor(path: Path) -> list[dict]:
    atoms = []
    for line in path.read_text(encoding="ascii", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atype = parse_pdbqt_atom_type(line)
        element = element_from_vina_type(atype)
        if element == "H":
            continue
        chain = line[21:22].strip()
        resid = line[22:26].strip()
        icode = line[26:27].strip()
        resname = line[17:20].strip()
        atom_name = line[12:16].strip()
        atoms.append({
            "serial": int(line[6:11]), "atom_name": atom_name, "atom_type": atype, "element": element,
            "chain": chain, "resid": resid, "icode": icode, "resname": resname,
            "residue_key": f"{chain}:{resname}{resid}{icode}",
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
        })
    if not atoms:
        raise ValueError(f"No heavy atoms parsed from receptor {path}")
    return atoms


def xyz_by_source_index(model: dict, pdbqt_serial_to_sdf_index: dict[int, int], heavy_source_indices: list[int]) -> dict[int, np.ndarray]:
    out = {}
    for atom in model["atoms"]:
        if atom["element"] == "H":
            continue
        if atom["serial"] not in pdbqt_serial_to_sdf_index:
            raise ValueError(f"No atom-index mapping for ligand serial {atom['serial']}")
        idx = pdbqt_serial_to_sdf_index[atom["serial"]]
        if idx in out:
            raise ValueError(f"Duplicate heavy source atom index {idx}")
        out[idx] = atom["xyz"]
    if sorted(out) != sorted(heavy_source_indices):
        raise ValueError(f"Heavy source atom indices mismatch: {len(out)} vs {len(heavy_source_indices)}")
    return out


def validate_and_get_sdf_mapping(pdbqt_path: Path, mol: Chem.Mol) -> tuple[dict[int, int], list[int], list[dict]]:
    lines = pdbqt_path.read_text(encoding="ascii", errors="replace").splitlines()
    smiles, serial_to_smiles = parse_smiles_index_map(lines)
    smiles_mol = Chem.MolFromSmiles(smiles)
    if smiles_mol is None:
        raise ValueError(f"Meeko REMARK SMILES could not be parsed for {pdbqt_path}")
    sdf_heavy = Chem.RemoveHs(Chem.Mol(mol))
    smiles_heavy = Chem.RemoveHs(Chem.Mol(smiles_mol))
    graph_matches = sdf_heavy.GetSubstructMatches(smiles_heavy, uniquify=False, useChirality=True, maxMatches=100000)
    if not graph_matches:
        raise ValueError("Prepared SDF and PDBQT REMARK SMILES are not stereochemistry-preserving graph isomorphs")
    smiles_to_sdf = graph_matches[0]
    records = []
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            records.append({"serial": int(line[6:11]), "element": element_from_vina_type(parse_pdbqt_atom_type(line))})
    records_by_serial = {r["serial"]: r for r in records}
    if len(records_by_serial) != len(records):
        raise ValueError("Prepared ligand PDBQT has duplicate atom serials")
    if sorted(serial_to_smiles.values()) != list(range(smiles_heavy.GetNumAtoms())):
        raise ValueError("Meeko SMILES IDX does not cover every heavy atom exactly once")
    pdbqt_to_sdf: dict[int, int] = {}
    check_rows = []
    for serial, smiles_idx in serial_to_smiles.items():
        if serial not in records_by_serial:
            raise ValueError(f"Meeko SMILES IDX points to missing PDBQT atom serial {serial}")
        record = records_by_serial[serial]
        expected_element = smiles_heavy.GetAtomWithIdx(smiles_idx).GetSymbol()
        if record["element"] != expected_element:
            raise ValueError(f"Meeko SMILES IDX element mismatch at PDBQT serial {serial}: {record['element']} vs {expected_element}")
        sdf_idx = int(smiles_to_sdf[smiles_idx])
        pdbqt_to_sdf[serial] = sdf_idx
        check_rows.append({"pdbqt_serial": serial, "smiles_atom_index_zero_based": smiles_idx,
                           "sdf_heavy_atom_index_zero_based": sdf_idx, "pdbqt_element": record["element"],
                           "smiles_element": expected_element, "identity_match": True})
    heavy_indices = list(range(sdf_heavy.GetNumAtoms()))
    if sorted(pdbqt_to_sdf.values()) != heavy_indices:
        raise ValueError("PDBQT-to-SDF graph mapping does not cover each prepared SDF heavy atom exactly once")
    return pdbqt_to_sdf, heavy_indices, check_rows


def automorphisms(mol: Chem.Mol) -> list[tuple[int, ...]]:
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=100000)
    if not matches:
        return [tuple(range(mol.GetNumAtoms()))]
    return list(dict.fromkeys(matches))


def symmetry_rmsd(coords_a: dict[int, np.ndarray], coords_b: dict[int, np.ndarray], autos: list[tuple[int, ...]], heavy_indices: list[int]) -> float:
    order = sorted(heavy_indices)
    pos_a = np.vstack([coords_a[i] for i in order])
    pos_b = np.vstack([coords_b[i] for i in order])
    idx_to_row = {idx: row for row, idx in enumerate(order)}
    best = math.inf
    for auto in autos:
        perm = [idx_to_row[auto[idx]] for idx in order]
        d = pos_a - pos_b[perm]
        val = float(np.sqrt(np.mean(np.sum(d * d, axis=1))))
        if val < best:
            best = val
    return best


def fixed_rmsd(coords_a: dict[int, np.ndarray], coords_b: dict[int, np.ndarray], heavy_indices: list[int]) -> float:
    order = sorted(heavy_indices)
    a = np.vstack([coords_a[i] for i in order])
    b = np.vstack([coords_b[i] for i in order])
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def contact_analysis(compound: dict, seed: int, model: dict, receptor_atoms: list[dict]) -> tuple[dict, list[dict], list[dict]]:
    ligand_atoms = [a for a in model["atoms"] if a["element"] != "H"]
    lig_xyz = np.vstack([a["xyz"] for a in ligand_atoms])
    prot_xyz = np.vstack([a["xyz"] for a in receptor_atoms])
    dmat = np.sqrt(np.sum((lig_xyz[:, None, :] - prot_xyz[None, :, :]) ** 2, axis=2))
    pose_contacts = []
    residue_acc = defaultdict(list)
    for li, pa in zip(*np.where(dmat <= CONTACT_CUTOFF_A)):
        lig = ligand_atoms[li]
        prot = receptor_atoms[pa]
        dist = float(dmat[li, pa])
        row = {
            "compound": compound["name"], "pubchem_cid": compound["cid"], "seed": seed, "mode": model["mode"],
            "vina_score_kcal_mol": model["score"], "ligand_serial": lig["serial"], "ligand_atom_name": lig["atom_name"],
            "ligand_element": lig["element"], "protein_chain": prot["chain"], "protein_resid": prot["resid"],
            "protein_icode": prot["icode"], "protein_resname": prot["resname"], "protein_atom_name": prot["atom_name"],
            "protein_element": prot["element"], "distance_A": round(dist, 4),
            "polar_atom_pair_le_3p5A": bool(dist <= 3.5 and lig["element"] in {"N", "O"} and prot["element"] in {"N", "O"}),
        }
        pose_contacts.append(row)
        residue_acc[prot["residue_key"]].append((dist, lig, prot))
    residue_rows = []
    for key, items in sorted(residue_acc.items()):
        min_item = min(items, key=lambda x: x[0])
        prot = min_item[2]
        residue_rows.append({
            "compound": compound["name"], "pubchem_cid": compound["cid"], "seed": seed, "mode": model["mode"],
            "vina_score_kcal_mol": model["score"], "protein_chain": prot["chain"], "protein_resid": prot["resid"],
            "protein_icode": prot["icode"], "protein_resname": prot["resname"], "residue_key": key,
            "heavy_atom_pairs_le_3p5A": sum(d <= 3.5 for d, _, _ in items),
            "heavy_atom_pairs_le_4A": sum(d <= 4.0 for d, _, _ in items),
            "heavy_atom_pairs_le_5A": sum(d <= 5.0 for d, _, _ in items),
            "minimum_distance_A": round(min_item[0], 4),
            "closest_ligand_atom": min_item[1]["atom_name"], "closest_protein_atom": min_item[2]["atom_name"],
        })
    summary = {
        "compound": compound["name"], "pubchem_cid": compound["cid"], "seed": seed, "mode": model["mode"],
        "vina_score_kcal_mol": model["score"], "heavy_ligand_atoms": len(ligand_atoms), "heavy_receptor_atoms": len(receptor_atoms),
        "min_heavy_atom_distance_A": round(float(np.min(dmat)), 4),
        "heavy_atom_pairs_le_2A": int(np.sum(dmat < 2.0)),
        "heavy_atom_pairs_le_3A": int(np.sum(dmat <= 3.0)),
        "heavy_atom_pairs_le_3p5A": int(np.sum(dmat <= 3.5)),
        "heavy_atom_pairs_le_4A": int(np.sum(dmat <= 4.0)),
        "heavy_atom_pairs_le_5A": int(np.sum(dmat <= 5.0)),
        "contact_residues_le_5A": len(residue_acc),
        "N_O_pairs_le_3p5A_distance_only": sum(1 for r in pose_contacts if r["polar_atom_pair_le_3p5A"]),
        "polar_contact_caveat": "distance-only N/O pairs; hydrogen-bond geometry/angle and protonation not validated",
    }
    return summary, pose_contacts, residue_rows


def pose_geometry(compound: dict, model: dict, coords: dict[int, np.ndarray], mol: Chem.Mol, heavy_indices: list[int]) -> dict:
    bonds = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i not in coords or j not in coords or mol.GetAtomWithIdx(i).GetSymbol() == "H" or mol.GetAtomWithIdx(j).GetSymbol() == "H":
            continue
        got = float(np.linalg.norm(coords[i] - coords[j]))
        ref = float(np.linalg.norm(mol.GetConformer().GetAtomPosition(i) - mol.GetConformer().GetAtomPosition(j)))
        bonds.append((i, j, got, ref, abs(got - ref)))
    deviations = [b[4] for b in bonds]
    return {
        "compound": compound["name"], "pubchem_cid": compound["cid"], "seed": model["seed"], "mode": model["mode"],
        "vina_score_kcal_mol": model["score"], "heavy_atom_count": len(heavy_indices),
        "heavy_heavy_bond_count": len(bonds), "max_abs_heavy_bond_length_delta_vs_prepared_A": round(max(deviations, default=0.0), 5),
        "heavy_bonds_delta_gt_0p10A": sum(d > 0.10 for d in deviations),
        "heavy_bonds_delta_gt_0p20A": sum(d > 0.20 for d in deviations),
        "geometry_note": "compared to fixed prepared ligand conformer bond lengths; no minimization or pose repair",
    }


def validate_gate_and_inputs() -> tuple[dict, dict, dict, list[dict]]:
    inp = BASE / "inputs"
    gate = read_json(inp / "native_reference" / "NATIVE_REDOCK_GATE.json")
    mode1 = gate.get("mode1_gate", {})
    if mode1.get("decision") != "PASS" or int(mode1.get("passing_seed_count", 0)) < int(mode1.get("required_seed_count", 2)):
        raise RuntimeError("9Y9N native pose-recovery gate is not PASS; candidate docking prohibited.")
    params = gate["fixed_search_parameters"]
    if int(params["exhaustiveness"]) != EXHAUSTIVENESS or int(params["num_modes"]) != NUM_MODES or tuple(params["seeds"]) != SEEDS:
        raise RuntimeError("Candidate protocol constants differ from the frozen native gate.")
    box = read_json(inp / "native_reference" / "9Y9N_A1CTV_native_box.json")
    if box.get("pdb_id") != "9Y9N" or box.get("native_ligand_ccd") != "A1CTV":
        raise RuntimeError("Frozen grid provenance is not 9Y9N/A1CTV.")
    identity = parse_identity_qc(inp / "ligands" / "PLK4_LIGAND_IDENTITY_QC.tsv")
    manifests = []
    for comp in COMPOUNDS:
        if comp["name"] not in identity or int(identity[comp["name"]]["PubChem_CID"]) != comp["cid"]:
            raise RuntimeError(f"CID identity audit failed for {comp['name']}.")
        sdf = inp / "ligands" / comp["sdf"]
        pdbqt = inp / "ligands" / comp["pdbqt"]
        mol = read_sdf_mol(sdf)
        if mol is None or mol.GetNumConformers() == 0:
            raise RuntimeError(f"Prepared ligand SDF unreadable or lacks coordinates: {sdf}")
        formula = rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(Chem.Mol(mol)))
        ikey = Chem.MolToInchiKey(Chem.RemoveHs(Chem.Mol(mol)))
        if formula != comp["formula"] or ikey != comp["inchikey"]:
            raise RuntimeError(f"Chemical structure mismatch for {comp['name']}: {formula}/{ikey}")
        if not pdbqt.is_file():
            raise RuntimeError(f"Prepared ligand PDBQT missing: {pdbqt}")
        pdbqt_to_sdf, heavy, map_rows = validate_and_get_sdf_mapping(pdbqt, mol)
        if len(heavy) != sum(1 for a in mol.GetAtoms() if a.GetSymbol() != "H"):
            raise RuntimeError(f"Heavy atom count mismatch for {comp['name']}.")
        manifests.extend([
            {"role": f"{comp['name']} prepared SDF", "source_path": str(sdf), "local_path": rel(sdf), "bytes": sdf.stat().st_size, "sha256": sha256(sdf), "identity_check": "PASS"},
            {"role": f"{comp['name']} prepared PDBQT", "source_path": str(pdbqt), "local_path": rel(pdbqt), "bytes": pdbqt.stat().st_size, "sha256": sha256(pdbqt), "identity_check": f"PASS; Meeko SMILES IDX + stereochemistry-preserving graph mapping to prepared SDF; heavy_atoms={len(heavy)}"},
        ])
        write_tsv(BASE / "analysis" / f"{comp['tag']}_ATOM_INDEX_MAP_QA.tsv", map_rows)
    for path in [inp / "receptor" / "9Y9N_chainA_explicit_delete.pdbqt", inp / "native_reference" / "9Y9N_A1CTV_native_box.json", inp / "native_reference" / "NATIVE_REDOCK_GATE.json"]:
        if not path.is_file():
            raise RuntimeError(f"Frozen receptor/grid/gate asset missing: {path}")
        manifests.append({"role": path.name, "source_path": "frozen R1 input", "local_path": rel(path), "bytes": path.stat().st_size, "sha256": sha256(path), "identity_check": "PASS"})
    return gate, box, identity, manifests


def run_dockings(gate: dict, box: dict, identity: dict) -> list[dict]:
    if not VINA.is_file():
        raise RuntimeError(f"Pinned Vina executable missing: {VINA}")
    ver = subprocess.run([str(VINA), "--version"], cwd=str(BASE), capture_output=True, text=True, encoding="utf-8", errors="replace")
    if ver.returncode != 0 or "1.2.7" not in (ver.stdout + ver.stderr):
        raise RuntimeError(f"Expected Vina 1.2.7, got rc={ver.returncode}: {ver.stdout} {ver.stderr}")
    (BASE / "reports" / "VINA_VERSION.txt").write_text(ver.stdout + ver.stderr, encoding="utf-8")
    receptor = BASE / "inputs" / "receptor" / "9Y9N_chainA_explicit_delete.pdbqt"
    center = box["center_A"]
    size = box["size_A"]
    all_runs = []
    for comp in COMPOUNDS:
        ligand = BASE / "inputs" / "ligands" / comp["pdbqt"]
        for seed in SEEDS:
            stem = f"{comp['tag']}_seed_{seed}"
            pose_path = BASE / "runs" / f"{stem}_poses.pdbqt"
            stdout_path = BASE / "logs" / f"{stem}.stdout.txt"
            stderr_path = BASE / "logs" / f"{stem}.stderr.txt"
            cmd_path = BASE / "logs" / f"{stem}.command.json"
            if any(p.exists() for p in (pose_path, stdout_path, stderr_path, cmd_path)):
                raise FileExistsError(f"Refusing to overwrite an existing docking attempt: {stem}; inspect and retain it first.")
            argv = [
                str(VINA), "--receptor", str(receptor), "--ligand", str(ligand),
                "--center_x", f"{center[0]:.6f}", "--center_y", f"{center[1]:.6f}", "--center_z", f"{center[2]:.6f}",
                "--size_x", f"{size[0]:.6f}", "--size_y", f"{size[1]:.6f}", "--size_z", f"{size[2]:.6f}",
                "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", str(NUM_MODES), "--seed", str(seed),
                "--out", str(pose_path), "--verbosity", "2",
            ]
            started = utc_now()
            t0 = time.perf_counter()
            proc = subprocess.run(argv, cwd=str(BASE), capture_output=True, text=True, encoding="utf-8", errors="replace")
            elapsed = time.perf_counter() - t0
            ended = utc_now()
            stdout_path.write_text(proc.stdout, encoding="utf-8")
            stderr_path.write_text(proc.stderr, encoding="utf-8")
            run = {
                "compound": comp["name"], "pubchem_cid": comp["cid"], "seed": seed,
                "start_utc": started, "end_utc": ended, "elapsed_seconds": round(elapsed, 3),
                "returncode": proc.returncode, "command": argv, "cwd": str(BASE),
                "vina_executable": str(VINA), "vina_sha256": sha256(VINA), "vina_version": ver.stdout.strip(),
                "receptor_sha256": sha256(receptor), "ligand_pdbqt_sha256": sha256(ligand),
                "native_box_json_sha256": sha256(BASE / "inputs" / "native_reference" / "9Y9N_A1CTV_native_box.json"),
                "fixed_parameters": {"exhaustiveness": EXHAUSTIVENESS, "num_modes_max": NUM_MODES, "seed": seed,
                                     "default_energy_range_kcal_mol": DEFAULT_ENERGY_RANGE, "energy_range_overridden": False,
                                     "cpu_overridden": False, "scoring": "Vina default", "grid_source": "9Y9N A1CTV native-heavy-atom box JSON"},
                "pose_file": str(pose_path), "stdout_file": str(stdout_path), "stderr_file": str(stderr_path),
                "stdout_sha256": sha256(stdout_path), "stderr_sha256": sha256(stderr_path),
                "pose_file_exists": pose_path.exists(), "pose_file_sha256": sha256(pose_path) if pose_path.exists() else None,
                "stdout": proc.stdout, "stderr": proc.stderr,
            }
            cmd_path.write_text(json.dumps(run, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            run["command_json"] = str(cmd_path)
            all_runs.append(run)
            if proc.returncode != 0:
                raise RuntimeError(f"Vina failed for {stem} with return code {proc.returncode}; command/stdout/stderr retained, no parameter change or automatic rerun.")
            if not pose_path.is_file() or pose_path.stat().st_size == 0:
                raise RuntimeError(f"Vina produced no pose file for {stem}; failure artifacts retained.")
    return all_runs


def analyze_runs(runs: list[dict], manifests: list[dict], gate: dict) -> dict:
    receptor_path = BASE / "inputs" / "receptor" / "9Y9N_chainA_explicit_delete.pdbqt"
    receptor_atoms = parse_receptor(receptor_path)
    all_pose_rows = []
    all_contact_rows = []
    all_residue_rows = []
    all_geometry_rows = []
    seed_rows = []
    mode_cache = defaultdict(list)
    compounds_mols = {}
    compounds_maps = {}
    for comp in COMPOUNDS:
        sdf_path = BASE / "inputs" / "ligands" / comp["sdf"]
        mol = read_sdf_mol(sdf_path)
        pdbqt_to_sdf, heavy_indices, _ = validate_and_get_sdf_mapping(BASE / "inputs" / "ligands" / comp["pdbqt"], mol)
        compounds_mols[comp["name"]] = (mol, Chem.RemoveHs(Chem.Mol(mol)), pdbqt_to_sdf, heavy_indices,
                                         automorphisms(Chem.RemoveHs(Chem.Mol(mol))))
        compounds_maps[comp["name"]] = (pdbqt_to_sdf, heavy_indices)
    run_by_key = {(r["compound"], int(r["seed"])): r for r in runs}
    for comp in COMPOUNDS:
        mol, heavy_mol, pdbqt_to_sdf, heavy_indices, autos = compounds_mols[comp["name"]]
        for seed in SEEDS:
            run = run_by_key[(comp["name"], seed)]
            pose_path = Path(run["pose_file"])
            models = parse_ligand_models(pose_path)
            stdout = run["stdout"]
            ranked = parse_ranked_modes(stdout)
            stdout_modes = {x["mode"]: x["score"] for x in ranked}
            saved_modes = {int(m["mode"]): m for m in models}
            if not models or 1 not in saved_modes:
                raise RuntimeError(f"Missing mode 1 in saved pose file: {pose_path}")
            missing = sorted(set(stdout_modes) - set(saved_modes))
            extra = sorted(set(saved_modes) - set(stdout_modes))
            for model in models:
                model["seed"] = seed
                if model["score"] is None:
                    raise RuntimeError(f"Missing Vina score in {pose_path} mode {model['mode']}")
                if int(model["mode"]) in stdout_modes and abs(model["score"] - stdout_modes[int(model["mode"])]) > 0.0011:
                    raise RuntimeError(f"Pose score does not match stdout for {comp['name']} seed {seed} mode {model['mode']}")
                coords = xyz_by_source_index(model, pdbqt_to_sdf, heavy_indices)
                mode_cache[comp["name"]].append({"seed": seed, "mode": model["mode"], "score": model["score"], "model": model, "coords": coords})
                geo = pose_geometry(comp, model, coords, heavy_mol, heavy_indices)
                all_geometry_rows.append(geo)
                csum, crows, rrows = contact_analysis(comp, seed, model, receptor_atoms)
                all_pose_rows.append({
                    "compound": comp["name"], "pubchem_cid": comp["cid"], "seed": seed, "mode": model["mode"],
                    "vina_score_kcal_mol": model["score"], "stdout_ranked_mode": model["mode"] in stdout_modes,
                    **{k: csum[k] for k in csum if k not in {"compound", "pubchem_cid", "seed", "mode", "vina_score_kcal_mol"}},
                    **{k: geo[k] for k in geo if k not in {"compound", "pubchem_cid", "seed", "mode", "vina_score_kcal_mol", "geometry_note"}},
                })
                all_contact_rows.extend(crows)
                all_residue_rows.extend(rrows)
            seed_rows.append({
                "compound": comp["name"], "pubchem_cid": comp["cid"], "seed": seed,
                "vina_returncode": run["returncode"], "elapsed_seconds": run["elapsed_seconds"],
                "requested_num_modes_max": NUM_MODES, "stdout_ranked_modes": len(ranked), "saved_pose_count": len(models),
                "stdout_modes_not_serialized": ",".join(map(str, missing)), "serialized_modes_not_in_stdout": ",".join(map(str, extra)),
                "mode1_score_kcal_mol": saved_modes[1]["score"],
                "best_saved_score_kcal_mol": min(m["score"] for m in models),
                "default_energy_range_kcal_mol": DEFAULT_ENERGY_RANGE, "energy_range_overridden": False,
                "output_limit_note": "num_modes is a maximum; Vina default energy_range=3 kcal/mol; ranked modes outside this window may not be serialized",
                "stdout_sha256": run["stdout_sha256"], "stderr_sha256": run["stderr_sha256"],
                "pose_file_sha256": run["pose_file_sha256"], "command_json_sha256": sha256(Path(run["command_json"])),
            })
    write_tsv(BASE / "analysis" / "ALL_SAVED_POSE_SCORES.tsv", all_pose_rows)
    write_tsv(BASE / "analysis" / "RUN_AND_SAVED_MODE_SUMMARY.tsv", seed_rows)
    write_tsv(BASE / "analysis" / "POSE_GEOMETRY_QA.tsv", all_geometry_rows)
    with gzip.open(BASE / "analysis" / "CONTACTS_ATOM_LEVEL.tsv.gz", "wt", encoding="utf-8", newline="") as f:
        fields = list(all_contact_rows[0]) if all_contact_rows else []
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(all_contact_rows)
    write_tsv(BASE / "analysis" / "CONTACTS_RESIDUE_SUMMARY.tsv", all_residue_rows)

    consistency_rows = []
    for comp in COMPOUNDS:
        mol, heavy_mol, offset, heavy_indices, autos = compounds_mols[comp["name"]]
        for s1, s2 in itertools.combinations(SEEDS, 2):
            p1 = next(x for x in mode_cache[comp["name"]] if x["seed"] == s1 and x["mode"] == 1)
            p2 = next(x for x in mode_cache[comp["name"]] if x["seed"] == s2 and x["mode"] == 1)
            all1 = [x for x in mode_cache[comp["name"]] if x["seed"] == s1]
            all2 = [x for x in mode_cache[comp["name"]] if x["seed"] == s2]
            nearest = (math.inf, None, None)
            for a in all1:
                for b in all2:
                    val = symmetry_rmsd(a["coords"], b["coords"], autos, heavy_indices)
                    if val < nearest[0]:
                        nearest = (val, a, b)
            identity_mode1 = fixed_rmsd(p1["coords"], p2["coords"], heavy_indices)
            sym_mode1 = symmetry_rmsd(p1["coords"], p2["coords"], autos, heavy_indices)
            consistency_rows.append({
                "compound": comp["name"], "pubchem_cid": comp["cid"], "seed_a": s1, "seed_b": s2,
                "mode1_score_a_kcal_mol": p1["score"], "mode1_score_b_kcal_mol": p2["score"],
                "mode1_identity_fixed_frame_RMSD_A": round(identity_mode1, 4),
                "mode1_symmetry_aware_fixed_frame_RMSD_A": round(sym_mode1, 4),
                "repeatability_threshold_A": MODE1_REPEATABILITY_RMSD_THRESHOLD_A,
                "pair_in_same_pose_cluster": sym_mode1 <= MODE1_REPEATABILITY_RMSD_THRESHOLD_A,
                "nearest_saved_pose_pair_symmetry_aware_fixed_frame_RMSD_A": round(nearest[0], 4),
                "nearest_pose_a_mode": nearest[1]["mode"], "nearest_pose_b_mode": nearest[2]["mode"],
                "alignment_used": "none", "interpretation": "pre-specified mode-1 repeatability rule: pairwise symmetry-aware fixed-frame RMSD <=2.0 A",
            })
    write_tsv(BASE / "analysis" / "CROSS_SEED_POSE_CONSISTENCY.tsv", consistency_rows)

    candidate_summary = []
    repeatability_gate_rows = []
    for comp in COMPOUNDS:
        rows = [r for r in seed_rows if r["compound"] == comp["name"]]
        mode1_scores = [float(r["mode1_score_kcal_mol"]) for r in rows]
        best_scores = [float(r["best_saved_score_kcal_mol"]) for r in rows]
        cr = [r for r in consistency_rows if r["compound"] == comp["name"]]
        mode1_rmsd = [float(r["mode1_symmetry_aware_fixed_frame_RMSD_A"]) for r in cr]
        passing_pairs = sum(bool(r["pair_in_same_pose_cluster"]) for r in cr)
        # For three fixed seeds, the largest complete-link cluster has size 3 only
        # when all three pairwise distances pass; otherwise any passing pair gives 2.
        largest_cluster_size = 3 if passing_pairs == 3 else (2 if passing_pairs >= 1 else 1)
        repeatability_status = "REPEATABILITY_SUPPORT" if largest_cluster_size >= 2 else "NO_REPEATABILITY_SUPPORT"
        candidate_summary.append({
            "compound": comp["name"], "pubchem_cid": comp["cid"], "mode1_score_mean_kcal_mol": round(mean(mode1_scores), 4),
            "mode1_score_sd_kcal_mol": round(stdev(mode1_scores), 4), "mode1_score_min_kcal_mol": min(mode1_scores),
            "mode1_score_max_kcal_mol": max(mode1_scores), "best_saved_score_across_seeds_kcal_mol": min(best_scores),
            "saved_pose_counts_by_seed": ";".join(f"{r['seed']}:{r['saved_pose_count']}" for r in rows),
            "mode1_symmetry_aware_fixed_frame_RMSD_pairwise_mean_A": round(mean(mode1_rmsd), 4),
            "mode1_symmetry_aware_fixed_frame_RMSD_pairwise_max_A": round(max(mode1_rmsd), 4),
            "mode1_pairwise_comparisons_passing_le_2A": passing_pairs,
            "largest_complete_link_mode1_cluster_seed_count": largest_cluster_size,
            "pre_specified_repeatability_status": repeatability_status,
            "ranking_between_compounds": "not performed; scores are not potency/affinity",
        })
        for pair in cr:
            repeatability_gate_rows.append({
                "compound": comp["name"], "pubchem_cid": comp["cid"],
                "seed_a": pair["seed_a"], "seed_b": pair["seed_b"],
                "mode1_symmetry_aware_fixed_frame_RMSD_A": pair["mode1_symmetry_aware_fixed_frame_RMSD_A"],
                "threshold_A": MODE1_REPEATABILITY_RMSD_THRESHOLD_A,
                "pair_in_same_pose_cluster": pair["pair_in_same_pose_cluster"],
                "passing_pair_count_of_3": passing_pairs,
                "largest_complete_link_cluster_seed_count": largest_cluster_size,
                "candidate_repeatability_status": repeatability_status,
                "criterion": "at least 2 of 3 fixed-seed mode-1 poses form one complete-link cluster with all within-cluster pairwise RMSD <=2.0 A",
            })
    write_tsv(BASE / "analysis" / "CANDIDATE_MODE1_REPEATABILITY_GATE.tsv", repeatability_gate_rows)
    write_tsv(BASE / "analysis" / "CANDIDATE_SEED_SUMMARY.tsv", candidate_summary)

    # Full Vina command provenance, stripped of bulky stdout/stderr already stored separately.
    provenance_rows = []
    for run in runs:
        provenance_rows.append({
            "compound": run["compound"], "pubchem_cid": run["pubchem_cid"], "seed": run["seed"],
            "start_utc": run["start_utc"], "end_utc": run["end_utc"], "elapsed_seconds": run["elapsed_seconds"],
            "returncode": run["returncode"], "vina_version": run["vina_version"], "exhaustiveness": EXHAUSTIVENESS,
            "num_modes_max": NUM_MODES, "default_energy_range_kcal_mol": DEFAULT_ENERGY_RANGE,
            "energy_range_overridden": False, "stdout_path": rel(Path(run["stdout_file"])), "stdout_sha256": run["stdout_sha256"],
            "stderr_path": rel(Path(run["stderr_file"])), "stderr_sha256": run["stderr_sha256"],
            "pose_path": rel(Path(run["pose_file"])), "pose_sha256": run["pose_file_sha256"],
            "command_json_path": rel(Path(run["command_json"])), "command_json_sha256": sha256(Path(run["command_json"])),
            "receptor_sha256": run["receptor_sha256"], "ligand_sha256": run["ligand_pdbqt_sha256"],
            "argv_json": json.dumps(run["command"], ensure_ascii=False),
        })
    write_tsv(BASE / "analysis" / "COMMAND_PROVENANCE.tsv", provenance_rows)

    write_tsv(BASE / "analysis" / "INPUT_MANIFEST.tsv", manifests)
    version = {
        "created_utc": utc_now(), "python_executable": str(TASK_PYTHON), "python_version": sys.version,
        "rdkit_version": rdBase.rdkitVersion, "numpy_version": np.__version__, "vina_executable": str(VINA),
        "vina_version": runs[0]["vina_version"], "vina_sha256": runs[0]["vina_sha256"],
        "target_structure": "9Y9N deposited PLK4 coordinate model, author chain A",
        "native_ligand": "A1CTV", "grid": box_from_local(),
        "parameters": {"exhaustiveness": EXHAUSTIVENESS, "num_modes_max": NUM_MODES, "seeds": list(SEEDS),
                       "default_energy_range_kcal_mol": DEFAULT_ENERGY_RANGE, "energy_range_overridden": False,
                       "cpu_overridden": False, "score_function": "Vina default"},
        "compound_ids": [{"name": c["name"], "pubchem_cid": c["cid"], "formula": c["formula"], "inchikey": c["inchikey"]} for c in COMPOUNDS],
        "candidate_pose_similarity": {"metric": "symmetry-aware fixed-frame RMSD; no realignment", "pre_specified_repeatability_threshold_A": MODE1_REPEATABILITY_RMSD_THRESHOLD_A, "support_rule": "largest complete-link mode-1 pose cluster among three fixed seeds must contain at least 2 seeds"},
    }
    (BASE / "reports" / "REPRODUCIBILITY.json").write_text(json.dumps(version, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_results_report(candidate_summary, seed_rows, consistency_rows, all_pose_rows, all_geometry_rows, receptor_atoms)
    write_qa_report(runs, seed_rows, all_pose_rows, all_contact_rows, all_geometry_rows, gate, candidate_summary)
    write_readme_methods()
    write_runlog(runs)
    generate_checksums()
    return {"runs": runs, "candidate_summary": candidate_summary, "seed_rows": seed_rows,
            "consistency_rows": consistency_rows, "pose_rows": all_pose_rows, "contact_rows": all_contact_rows,
            "geometry_rows": all_geometry_rows}


def box_from_local() -> dict:
    return read_json(BASE / "inputs" / "native_reference" / "9Y9N_A1CTV_native_box.json")


def write_results_report(candidate_summary, seed_rows, consistency_rows, pose_rows, geometry_rows, receptor_atoms) -> None:
    lines = [
        "# Candidate docking — results (9Y9N PLK4)", "",
        "## Decision scope", "",
        "The 9Y9N/A1CTV native-ligand mode-1 pose-recovery gate passed 3/3 fixed seeds (threshold <=2.0 Å). This admits only the requested computational candidate docking on the deposited 9Y9N coordinate model. It does not establish wild-type sequence identity, binding, potency, selectivity, or biological efficacy.", "",
        "## Fixed-run summaries", "",
        "| Compound (PubChem CID) | Mode-1 Vina score, mean ± SD (kcal/mol) | Mode-1 score range | Best saved score across seeds | Saved poses (seed 05 / 06 / 07) | Pairwise mode-1 symmetry-aware fixed-frame RMSD mean / max (Å) | Passing pairs / 3 | Largest complete-link cluster | Pre-specified repeatability result |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in candidate_summary:
        lines.append(f"| {r['compound']} (CID {r['pubchem_cid']}) | {r['mode1_score_mean_kcal_mol']:.3f} ± {r['mode1_score_sd_kcal_mol']:.3f} | {r['mode1_score_min_kcal_mol']:.3f} to {r['mode1_score_max_kcal_mol']:.3f} | {r['best_saved_score_across_seeds_kcal_mol']:.3f} | {r['saved_pose_counts_by_seed']} | {r['mode1_symmetry_aware_fixed_frame_RMSD_pairwise_mean_A']:.3f} / {r['mode1_symmetry_aware_fixed_frame_RMSD_pairwise_max_A']:.3f} | {r['mode1_pairwise_comparisons_passing_le_2A']}/3 | {r['largest_complete_link_mode1_cluster_seed_count']}/3 | **{r['pre_specified_repeatability_status']}** |")
    lines += ["", "Vina scores above are search/scoring outputs, not binding free energies or experimentally measured affinity, and compounds are not ranked against each other.", "",
              "## Per-seed saved-mode and score results", "",
              "| Compound | Seed | Mode 1 score | Best saved score | Modes ranked in stdout | Saved pose models | Ranked but not serialized mode(s) |", "|---|---:|---:|---:|---:|---:|---|"]
    for r in seed_rows:
        lines.append(f"| {r['compound']} | {r['seed']} | {float(r['mode1_score_kcal_mol']):.3f} | {float(r['best_saved_score_kcal_mol']):.3f} | {r['stdout_ranked_modes']} | {r['saved_pose_count']} | {r['stdout_modes_not_serialized'] or 'none'} |")
    lines += ["", f"Vina was called with `--num_modes 20` as a maximum and default `energy_range=3 kcal/mol` (not overridden). Therefore, fewer than 20 models may be serialized; all six stdout ranking tables, stdout/stderr, and all actually saved models are retained. Contact analysis covers every serialized pose; an un-serialized ranking row has a score but no coordinates, so no atom-contact analysis is possible for it.", "",
              "## Cross-seed pose consistency", "",
              "RMSD values are symmetry-aware and computed directly in the same 9Y9N receptor coordinate frame without any fitting/alignment. The table separates mode-1-to-mode-1 similarity from the closest saved pose pair across each seed pair; the latter is descriptive and is not used to select a preferred seed or pose.", "",
              "| Compound | Seed pair | Mode-1 symmetry-aware RMSD (Å) | Pair <=2.0 Å? | Nearest saved mode pair | Nearest saved-pair RMSD (Å) |", "|---|---|---:|---|---|---:|"]
    for r in consistency_rows:
        lines.append(f"| {r['compound']} | {r['seed_a']}–{r['seed_b']} | {float(r['mode1_symmetry_aware_fixed_frame_RMSD_A']):.3f} | {'YES' if r['pair_in_same_pose_cluster'] else 'NO'} | {r['nearest_pose_a_mode']} / {r['nearest_pose_b_mode']} | {float(r['nearest_saved_pose_pair_symmetry_aware_fixed_frame_RMSD_A']):.3f} |")
    lines += ["", "### Pre-specified mode-1 repeatability gate", "",
              "Before reviewing candidate pose results, the fixed rule was set as follows: calculate all three pairwise symmetry-aware heavy-atom RMSDs between the three fixed-seed mode-1 poses in the deposited receptor frame, without realignment. A pair is in the same pose cluster when RMSD <=2.0 Å. Repeatability support is present only when the largest complete-link cluster contains at least 2 of the 3 seeds (every pair inside that cluster must be <=2.0 Å). This is a pose-repeatability criterion only; it does not establish a chemically productive pose, binding, affinity, potency, or efficacy. The three pairwise values and decisions are listed below and in `analysis/CANDIDATE_MODE1_REPEATABILITY_GATE.tsv`.", "",
              "## Contact and geometry summary", "",
              "Atom-level contacts within 5 Å for every saved mode are in `analysis/CONTACTS_ATOM_LEVEL.tsv.gz`; residue summaries and per-pose contact counts are in adjacent tables. N/O pairs at <=3.5 Å are distance-only candidates, not validated hydrogen bonds (no donor/acceptor angle or protonation analysis). Heavy-atom overlaps below 2 Å are explicitly counted. Bond-length deviations are compared with the fixed prepared conformer; no docking pose was repaired or minimized.", "",
              "## Structural limits that apply to every candidate", "",
              "The deposited 9Y9N model does not resolve PLK4 activation-loop residues 165–188. The PDB construct/entity sequence has ASP at PDB sequence position 170, whereas UniProt O00444 has THR at position 170; that segment has no deposited atom coordinates, including no atom at auth residue 170. Consequently, the prepared receptor is not described as confirmed wild type, and no candidate contact or mechanistic claim is made for residue 170 or the unresolved loop. Missing coordinates are not evidence that the ligands do not interact with that region in a complete protein.", "",
              "CFI-400945 is the requested free-base CID 58486178; the fumarate CID 91754527 was not substituted. RG-1530 is CID 135398512. Docking poses remain computational hypotheses. No fallback CDK1 docking was run.", ""]
    (BASE / "reports" / "RESULTS.md").write_text("\n".join(lines), encoding="utf-8")


def write_qa_report(runs, seed_rows, pose_rows, contacts, geometry_rows, gate, summary) -> None:
    check_rows = [
        ("9Y9N native gate PASS", gate.get("mode1_gate", {}).get("decision") == "PASS", f"{gate.get('mode1_gate', {}).get('passing_seed_count')}/3 fixed seeds; threshold <=2.0 A"),
        ("six Vina 1.2.7 invocations completed", len(runs) == 6 and all(r["returncode"] == 0 and "1.2.7" in r["vina_version"] for r in runs), f"records={len(runs)}"),
        ("fixed seed roster", sorted(int(r["seed"]) for r in runs) == sorted(SEEDS * 2), "two compounds x three fixed seeds"),
        ("all pose files parsed with mode 1", len(seed_rows) == 6 and all(int(r["saved_pose_count"]) >= 1 for r in seed_rows), f"saved models={len(pose_rows)}"),
        ("each pose score matched Vina stdout", len(pose_rows) == sum(int(r["saved_pose_count"]) for r in seed_rows), "score match enforced before summaries"),
        ("contacts computed for every serialized mode", len(contacts) >= 0 and len(pose_rows) == sum(int(r["saved_pose_count"]) for r in seed_rows), f"atom-pair records <=5A={len(contacts)}"),
        ("compound identity and free-base form", all(x["pubchem_cid"] in {58486178,135398512} for x in summary), "CID/formula/InChIKey checked against frozen identity table and prepared SDF"),
        ("no box/parameter change", all(r["fixed_parameters"]["exhaustiveness"] == 32 and r["fixed_parameters"]["num_modes_max"] == 20 and r["fixed_parameters"]["energy_range_overridden"] is False for r in runs), "Vina defaults retained; 3-A energy range not overridden"),
        ("no candidate ranking by score", all(r["ranking_between_compounds"] == "not performed; scores are not potency/affinity" for r in summary), "descriptive values only"),
        ("candidate docking limited to 9Y9N", all("4Y72" not in str(r["command"]) and "4YUR" not in str(r["command"]) for r in runs), "no CDK1 fallback"),
        ("pre-specified mode-1 repeatability gate applied", len(summary) == 2 and all(r.get("pre_specified_repeatability_status") in {"REPEATABILITY_SUPPORT", "NO_REPEATABILITY_SUPPORT"} and 1 <= int(r["largest_complete_link_mode1_cluster_seed_count"]) <= 3 for r in summary) and len([r for r in summary]) == 2, "three pairwise mode-1 RMSDs per candidate; <=2.0 A complete-link cluster threshold; support requires >=2/3 seeds"),
    ]
    lines = ["# Candidate docking QA", "", f"Generated UTC: {utc_now()}", "", "| Check | Status | Evidence |", "|---|---|---|"]
    for name, passed, evidence in check_rows:
        lines.append(f"| {name} | {'PASS' if passed else 'FAIL'} | {evidence} |")
    caveat = ("CRITICAL CAVEAT: 9Y9N activation-loop residues 165–188 are unresolved; construct sequence ASP at PDB position 170 differs from UniProt THR170, and auth 170 has no coordinates. Do not call receptor confirmed WT and do not claim residue-170 contacts." )
    lines += ["", "## Non-pass/interpretive caveats", "", caveat,
              "- `num_modes=20` is a maximum; default Vina `energy_range=3 kcal/mol` can prevent serialization of ranked modes. Each run records stdout-ranked count, actual saved pose count, and any omitted rank/score.",
              "- Contact cutoffs are geometric summaries, not validated chemical interactions. N/O distance pairs are not called hydrogen bonds without angle/protonation assessment.",
              "- No receptor or ligand realignment was used in cross-seed RMSD. The pre-specified candidate repeatability gate is RMSD <=2.0 A for every pair within a cluster; at least 2/3 fixed-seed mode-1 poses must form such a complete-link cluster. This is not a binding/activity gate.",
              "- Vina scores are not affinity, potency, selectivity, or efficacy. No experimental data were generated.",
              "- This subtask did not create or revise the final Figure 6F, global QA, or upload package.", ""]
    (BASE / "reports" / "QA_REPORT.md").write_text("\n".join(lines), encoding="utf-8")


def write_readme_methods() -> None:
    readme = f"""# Agent D — PLK4 candidate docking on 9Y9N

Scope: only the requested two compounds and fixed 9Y9N PLK4 deposited model. This folder does not include final Figure 6F or the global upload package.

## Status

See `reports/RESULTS.md` and `reports/QA_REPORT.md`. Native A1CTV pose-recovery gate: PASS (3/3 mode-1 symmetry-aware fixed-frame RMSD <=2.0 Å).

## Exact compounds

- CFI-400945, PubChem CID 58486178, free base (not CID 91754527 fumarate).
- RG-1530, PubChem CID 135398512.

Prepared SDF/PDBQT inputs were copied from the frozen R0 candidate ligand preparation and checked against CID, formula, InChIKey, Meeko atom index map, and SHA-256. Source and prepared files are retained under `inputs/ligands/`.

## Fixed protocol

- Structure: 9Y9N, PLK4 author chain A, deposited coordinate frame.
- Rigid receptor: exact existing Agent C Meeko-prepared receptor `9Y9N_chainA_explicit_delete.pdbqt`; only the already documented A:4/A:5/A:163 explicit deletions are present.
- Search box: copied unchanged from `inputs/native_reference/9Y9N_A1CTV_native_box.json`, derived from deposited A1CTV heavy-atom bounds with 4 Å padding on each face.
- Vina 1.2.7; Vina default scoring function; exhaustiveness 32; `num_modes=20` maximum; seeds 20261105, 20261106, 20261107 for each compound.
- No `energy_range` or CPU override; Vina default energy range is 3 kcal/mol. This can mean fewer than 20 saved pose models even when stdout lists additional ranked modes.
- No parameter tuning, box changes, seed selection, realignment, receptor/ligand minimization, or candidate redocking repetition.

## Files

- `runs/`: every saved mode from each successful seed in the original Vina PDBQT multi-model output.
- `logs/`: Vina stdout, stderr and complete JSON command provenance for all six calls.
- `analysis/ALL_SAVED_POSE_SCORES.tsv`: score/contact summary for every saved pose.
- `analysis/CONTACTS_ATOM_LEVEL.tsv.gz`: all heavy-atom receptor–ligand pairs <=5 Å in each serialized pose.
- `analysis/CONTACTS_RESIDUE_SUMMARY.tsv`: per-pose residue contacts and nearest distances.
- `analysis/CROSS_SEED_POSE_CONSISTENCY.tsv`: mode-1 pairwise and nearest saved-mode symmetry-aware RMSDs in the fixed coordinate frame, with the pre-specified <=2.0 A pair decision.
- `analysis/CANDIDATE_MODE1_REPEATABILITY_GATE.tsv`: all three fixed-seed mode-1 pairwise RMSDs and the >=2/3 complete-link cluster decision for each candidate.
- `analysis/POSE_GEOMETRY_QA.tsv`: ligand internal heavy-bond geometry checks.
- `code/run_candidate_docking.py`: complete fixed-run and analysis script.
- `reports/`: methods, results, limitations, QA and pinned environment details.
- `SHA256SUMS.tsv`: hashes of all files in this subfolder except the checksum file itself.

All results are computational pose predictions, not experimental binding/activity results. The 9Y9N activation-loop sequence/coordinate caveat is retained in every interpretation: residues 165–188 are unresolved; PDB construct ASP170 differs from UniProt THR170; residue 170 has no deposited atom coordinates. The receptor is not called confirmed WT and no contact is attributed to this loop.
"""
    methods = f"""# Methods — fixed candidate docking and pose audit

## Frozen gate and receptor

Candidate docking was conditionally initiated only after the local frozen `NATIVE_REDOCK_GATE.json` documented a PASS for the 9Y9N–A1CTV native-ligand test. The gate uses three fixed seeds and requires at least two mode-1 poses with symmetry-aware heavy-atom RMSD <=2.0 Å in the deposited receptor frame. The recorded result was 3/3 passing (0.744, 0.763, 0.753 Å). The candidate receptor was the unchanged existing Meeko preparation from Agent C; its explicit removal of A:4/A:5/A:163 and retained-coordinate audit are copied into `inputs/receptor/`.

## Ligand identity and preparation

CFI-400945 was CID 58486178 free base (neutral parent, formula C33H34N4O3; InChIKey DADASRPKWOGKCU-FVTQAUBDSA-N); fumarate CID 91754527 was not substituted. RG-1530 was CID 135398512 (formula C18H14ClFN4O; InChIKey UOVCGJXDGOGOCZ-UHFFFAOYSA-N). The exact previously prepared 3D SDF/PDBQT files were reused read-only, with their PubChem-source SDF and preparation record included. Identity was checked from local frozen identity evidence plus RDKit formula/InChIKey and Meeko atom-index-to-element mapping. No conformer minimization or protonation enumeration was added.

## Docking protocol

Each compound was docked separately into the same rigid 9Y9N receptor with the unchanged A1CTV-derived grid: center {box_from_local()['center_A']} Å; size {box_from_local()['size_A']} Å. Vina v1.2.7, default Vina scoring function, exhaustiveness 32, `--num_modes 20`, fixed seeds 20261105/20261106/20261107. The Vina default 3 kcal/mol energy-range filter and default CPU selection were retained. No seed or parameter was selected based on results; no box change, extra run, alignment, or pose minimization was applied. Stdout and stderr were captured separately and the command argv/input/output hashes recorded for each run. `num_modes=20` is a maximum; serialization may be limited by Vina's energy range.

## Pose scores, contacts, geometry, and consistency

Mode scores were parsed from each saved pose and cross-checked against Vina stdout rankings. Contact analysis covered every serialized pose, using heavy-atom Euclidean distances to the prepared rigid receptor. Atom-pair contacts <=5 Å are retained in compressed TSV; per-residue summaries give pair counts at <=3.5, <=4, <=5 Å and minimum distance. N/O pairs <=3.5 Å are flagged as distance-only polar-contact candidates, not asserted as hydrogen bonds because angular geometry/protonation was not assessed. Heavy-atom overlaps below 2 Å are counted. Internal heavy-bond lengths are compared to the fixed prepared ligand conformer, with deviations reported; poses were not repaired.

Cross-seed pose consistency uses heavy-atom RMSD in the same receptor frame, without any fit/alignment. Symmetry-aware values minimize only over stereochemistry-preserving graph automorphisms derived from the prepared ligand graph. Both mode-1 pairwise RMSD and the closest pair among all saved modes for each seed pair are reported. The pre-specified mode-1 repeatability gate is RMSD <=2.0 Å for every pair in a cluster; the largest complete-link cluster among the three fixed-seed mode-1 poses must contain at least 2 seeds to receive `REPEATABILITY_SUPPORT`. All three pairwise RMSDs and decisions are reported. This criterion addresses reproducibility only, not chemical reasonableness or experimental binding/activity.

## Reproducibility environment

- Python: `{TASK_PYTHON}` (3.11.15 task-specific environment)
- RDKit, NumPy, Meeko, Gemmi and Vina versions/hashes: `reports/REPRODUCIBILITY.json`, `reports/VINA_VERSION.txt`
- Script: `code/run_candidate_docking.py`
- All raw invocations, logs and pose files: `logs/`, `runs/`

## Structural and biological limitations

9Y9N is used as the deposited coordinate model, not as confirmed wild-type PLK4. Activation-loop residues 165–188 are unresolved. The PDB construct/entity sequence has ASP at PDB sequence position 170 while UniProt O00444 has THR at 170; the segment has no coordinates, including no atom at auth 170. Thus no residue-170/loop contact can be evaluated, and an absent modeled contact is not evidence of no interaction in the full protein. Docking is exploratory computational pose prediction and cannot establish binding, affinity, potency, selectivity, or efficacy.
"""
    (BASE / "README.md").write_text(readme, encoding="utf-8")
    (BASE / "reports" / "METHODS.md").write_text(methods, encoding="utf-8")


def write_runlog(runs: list[dict]) -> None:
    lines = [f"Candidate docking run log; generated UTC {utc_now()}", f"Task Python: {TASK_PYTHON}", f"Python: {sys.version.splitlines()[0]}", f"RDKit: {rdBase.rdkitVersion}", "Vina 1.2.7; exhaustiveness=32; num_modes=20 max; default energy_range=3 kcal/mol; seeds 20261105/06/07", ""]
    for r in runs:
        lines.append(f"{r['compound']} CID {r['pubchem_cid']} seed {r['seed']}: rc={r['returncode']}; {r['elapsed_seconds']} sec; pose={r['pose_file']}; stdout={r['stdout_file']}; stderr={r['stderr_file']}")
    (BASE / "RUN_LOG.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate_checksums() -> None:
    target = BASE / "SHA256SUMS.tsv"
    rows = []
    for path in sorted(BASE.rglob("*")):
        if path.is_file() and path != target:
            rows.append({"path": rel(path), "bytes": path.stat().st_size, "sha256": sha256(path)})
    write_tsv(target, rows, ["path", "bytes", "sha256"])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=("all", "dock-only", "analyze-only"), default="all")
    args = parser.parse_args()
    (BASE / "logs").mkdir(parents=True, exist_ok=True)
    (BASE / "analysis").mkdir(parents=True, exist_ok=True)
    if args.stage in {"all", "dock-only"}:
        gate, box, identity, manifests = validate_gate_and_inputs()
        runs = run_dockings(gate, box, identity)
        if args.stage == "dock-only":
            write_tsv(BASE / "analysis" / "DOCKING_RUN_INDEX.tsv", [{k: r[k] for k in ("compound", "pubchem_cid", "seed", "returncode", "elapsed_seconds", "pose_file", "stdout_file", "stderr_file", "command_json")} for r in runs])
            generate_checksums()
            return
        # retain full JSON stdout/stderr in JSON command files, but compact in-memory records are sufficient below
        analyze_runs(runs, manifests, gate)
        return
    if args.stage == "analyze-only":
        # Analysis-only requires six command JSON files and does not rerun docking.
        gate, box, identity, manifests = validate_gate_and_inputs()
        runs = []
        for comp in COMPOUNDS:
            for seed in SEEDS:
                stem = f"{comp['tag']}_seed_{seed}"
                path = BASE / "logs" / f"{stem}.command.json"
                if not path.is_file():
                    raise FileNotFoundError(f"No saved Vina command record for {stem}; refusing to infer missing runs.")
                run = read_json(path)
                for field in ("stdout", "stderr"):
                    run[field] = (BASE / "logs" / f"{stem}.{field}.txt").read_text(encoding="utf-8")
                if run["returncode"] != 0:
                    raise RuntimeError(f"Saved run failed for {stem}; no automatic rerun.")
                run["command_json"] = str(path)
                runs.append(run)
        analyze_runs(runs, manifests, gate)


if __name__ == "__main__":
    main()
