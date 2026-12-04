from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path


WORK = Path(r"external_data/KPY_FIG6F_R1_PLK4_STRUCTURAL_VALIDATION_FINAL_20261105T143618Z")
PYMOL = Path(r"external_data/AppData/Local/Programs/Python/Python37/Scripts/pymol.exe")
RECEPTOR = Path(r"external_data/KPY_FIG6F_R1_PLK4_STRUCTURAL_VALIDATION_FINAL_20261105T143618Z/structures/9Y9N/9Y9N.cif")
NATIVE_SDF = WORK / "05_AGENT_D_CANDIDATE_DOCKING" / "inputs" / "native_reference" / "A1CTV_native_heavy_coordinates_with_added_H.sdf"
SEEDS = (20261105, 20261106, 20261107)
SEED_COLORS = ("#D55E00", "#0072B2", "#009E73")


def first_model(source: Path, destination: Path) -> None:
    lines = source.read_text(encoding="ascii", errors="strict").splitlines(keepends=True)
    inside = False
    found = False
    out: list[str] = []
    for line in lines:
        if line.startswith("MODEL"):
            if line.split()[-1] == "1":
                inside = found = True
                out.append(line)
            elif inside:
                break
            continue
        if inside:
            out.append(line)
            if line.startswith("ENDMDL"):
                break
    if not found or not any(x.startswith("ENDMDL") for x in out):
        raise ValueError(f"Could not extract a complete MODEL 1 from {source}")
    destination.write_text("".join(out), encoding="ascii")


def source_pose_path(compound: str, seed: int) -> Path:
    if compound == "A1CTV":
        return WORK / "04_AGENT_C_REDOCKING" / "runs" / f"9Y9N_A1CTV_seed_{seed}_explicit_delete_poses.pdbqt"
    prefix = "CFI_400945_CID58486178" if compound == "CFI-400945" else "RG_1530_CID135398512"
    return WORK / "05_AGENT_D_CANDIDATE_DOCKING" / "runs" / f"{prefix}_seed_{seed}_poses.pdbqt"


def pymol_script(receptor: Path, native_sdf: Path, poses: list[Path], output: Path, workdir: Path) -> str:
    # Keep every PML path ASCII because the installed PyMOL is bundled with an older Windows Python.
    def q(path: Path) -> str:
        return str(path).replace("\\", "/")

    lines = [
        "reinitialize",
        "bg_color white",
        "set ray_opaque_background, 1",
        "set orthoscopic, 1",
        "set antialias, 2",
        "set ray_shadows, 0",
        "set depth_cue, 0",
        "set ray_trace_fog, 0",
        "set ambient, 0.58",
        "set direct, 0.72",
        "set specular, 0.12",
        "set shininess, 18",
        "set surface_quality, 1",
        "set stick_radius, 0.18",
        "load " + q(receptor) + ", prot",
        "load " + q(native_sdf) + ", native",
        "hide everything, all",
        "show surface, prot and chain A",
        "color gray85, prot and chain A",
        "set transparency, 0.82, prot and chain A",
        "show sticks, native",
        "color gray35, native",
        "set stick_radius, 0.17, native",
    ]
    for i, pose in enumerate(poses, start=1):
        obj = f"seed{i}"
        color = SEED_COLORS[i - 1]
        rgb = ",".join(str(int(color[j:j + 2], 16)) for j in (1, 3, 5))
        lines += [
            f"load {q(pose)}, {obj}",
            f"show sticks, {obj}",
            f"set_color pose{i}, [{rgb}]",
            f"color pose{i}, {obj}",
            f"set stick_radius, 0.19, {obj}",
        ]
    lines += [
        "select all_ligands, native or seed1 or seed2 or seed3",
        "select pocket, byres (prot and chain A within 4.2 of all_ligands)",
        "show sticks, pocket and not name N+CA+C+O",
        "color gray55, pocket and elem C",
        "set stick_radius, 0.13, pocket",
        "orient prot and chain A",
        "zoom native, 4.5",
        "clip slab, 30",
        "ray 1500, 1300",
        "png " + q(output) + ", 1500, 1300, 300, 1",
        "quit",
    ]
    return "\n".join(lines) + "\n"


def render(compound: str, out_png: Path, log_path: Path, intermediate: Path) -> dict:
    if not PYMOL.is_file():
        raise FileNotFoundError(f"PyMOL executable not found: {PYMOL}")
    if not RECEPTOR.is_file() or not NATIVE_SDF.is_file():
        raise FileNotFoundError("Frozen receptor or experimental native-ligand coordinates are unavailable")
    intermediate.mkdir(parents=True, exist_ok=True)
    ascii_dir = Path(tempfile.mkdtemp(prefix="KPY6F_"))
    try:
        receptor_copy = ascii_dir / "receptor.cif"
        native_copy = ascii_dir / "native.sdf"
        shutil.copyfile(RECEPTOR, receptor_copy)
        shutil.copyfile(NATIVE_SDF, native_copy)
        pose_copies = []
        for idx, seed in enumerate(SEEDS, start=1):
            src = source_pose_path(compound, seed)
            dst = ascii_dir / f"pose_seed_{seed}.pdbqt"
            first_model(src, dst)
            pose_copies.append(dst)
        pml = ascii_dir / "render.pml"
        png = ascii_dir / "render.png"
        pml.write_text(pymol_script(receptor_copy, native_copy, pose_copies, png, ascii_dir), encoding="ascii")
        completed = subprocess.run([str(PYMOL), "-cq", str(pml)], cwd=str(ascii_dir), capture_output=True, text=True, timeout=240)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(
            f"command={PYMOL} -cq {pml}\nreturncode={completed.returncode}\n--- stdout ---\n{completed.stdout}\n--- stderr ---\n{completed.stderr}\n",
            encoding="utf-8",
        )
        if completed.returncode != 0 or not png.is_file():
            raise RuntimeError(f"PyMOL render failed for {compound}; see {log_path}")
        out_png.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(png, out_png)
        pml_copy = intermediate / f"{compound.replace('-', '_')}_render.pml"
        shutil.copyfile(pml, pml_copy)
        return {
            "compound": compound,
            "seed_order": list(SEEDS),
            "seed_colors": list(SEED_COLORS),
            "pymol_executable": str(PYMOL),
            "receptor_source": str(RECEPTOR),
            "native_reference_source": str(NATIVE_SDF),
            "pose_sources": [str(source_pose_path(compound, s)) for s in SEEDS],
            "rendered_panel": str(out_png),
            "image_size_px": [1500, 1300],
            "view_anchor": "experimental A1CTV ligand; same deposited receptor frame and fixed zoom in all panels",
            "returncode": completed.returncode,
        }
    finally:
        # Preserve the ASCII staging files and .pml only on failure for diagnostics.
        if log_path.is_file() and "returncode=0" in log_path.read_text(encoding="utf-8", errors="ignore"):
            shutil.rmtree(ascii_dir, ignore_errors=True)
        else:
            failed = intermediate / f"{compound.replace('-', '_')}_failed_ascii_inputs"
            if ascii_dir.exists() and not failed.exists():
                shutil.move(str(ascii_dir), str(failed))


def main() -> None:
    global WORK
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", type=Path, default=WORK)
    args = parser.parse_args()
    WORK = args.workdir
    figures = WORK / "06_FINAL_FIGURES"
    jobs = WORK / "08_REPRODUCIBLE_CODE" / "pymol_sources"
    provenance = []
    items = (("A1CTV", "Figure6F_panel_A_native_control.png"), ("CFI-400945", "Figure6F_panel_B_CFI400945.png"), ("RG-1530", "Figure6F_panel_C_RG1530.png"))
    for compound, filename in items:
        out = figures / "molecular_panels" / filename
        log = WORK / "08_REPRODUCIBLE_CODE" / "logs" / f"render_{compound.replace('-', '_')}.txt"
        provenance.append(render(compound, out, log, jobs))
    manifest = figures / "molecular_panels" / "PANEL_RENDER_PROVENANCE.json"
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps(provenance, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
