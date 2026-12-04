from pathlib import Path
import shutil

STAGE = Path(r"external_data/KPY_PUBPOLISH_RENDER_20261202R3")
if STAGE.exists():
    raise FileExistsError(STAGE)
STAGE.mkdir(parents=True)

fig5_src = Path(r"external_data/KPY_FIG5_MAIN_S5_FINAL_R2_20261124T143813Z")
fig5_dst = STAGE / "FIG5"
(fig5_dst / "01_INPUTS").mkdir(parents=True)
shutil.copytree(fig5_src / "01_INPUTS" / "01_FROZEN_INPUTS", fig5_dst / "01_INPUTS" / "01_FROZEN_INPUTS")
shutil.copytree(fig5_src / "03_SOURCE_DATA", fig5_dst / "03_SOURCE_DATA")
for sub in ("04_CODE", "02_FIGURES", "05_REVIEW"):
    (fig5_dst / sub).mkdir(parents=True, exist_ok=True)
shutil.copy2(fig5_src / "04_CODE" / "redraw_figure5_main_s5.R", fig5_dst / "04_CODE" / "redraw_figure5_main_s5.R")

s3_src = Path(r"external_data/KPY_SUPP_FIGS3_PLK4_VKO_STRUCTURAL_VALIDATION_20261108T133616Z")
s3_dst = STAGE / "S3"
data_dst = s3_dst / "S3_DATA"
s3_rel = [
    "01_S3A_NETWORK_PERTURBATION/AGENT_A_S3A_plot_input.tsv",
    "02_S3B_KPY313_ENRICHMENT/AGENT_A_S3B_existing_null_distribution.tsv",
    "02_S3B_KPY313_ENRICHMENT/AGENT_A_S3B_recomputed_statistics.tsv",
    "03_S3C_HIGH_LOW/AGENT_A_S3C_enrichment_summary.tsv",
    "03_S3C_HIGH_LOW/AGENT_A_S3C_gene_distance_distribution.tsv",
    "04_S3D_FUNCTION_CONTROLS/S3D_pathway_source_data.tsv",
    "04_S3D_FUNCTION_CONTROLS/S3D_control_source_data.tsv",
    "05_S3E_NATIVE_REDOCKING/S3E_seed_summary_recomputed.tsv",
    "05_S3E_NATIVE_REDOCKING/S3E_POSE_FILES/S3E_seed_20261105_mode1.png",
    "05_S3E_NATIVE_REDOCKING/S3E_POSE_FILES/S3E_seed_20261106_mode1.png",
    "05_S3E_NATIVE_REDOCKING/S3E_POSE_FILES/S3E_seed_20261107_mode1.png",
    "06_S3F_INHIBITOR_DOCKING/S3F_SOURCE_REFERENCE_SEED_SUMMARY.tsv",
    "06_S3F_INHIBITOR_DOCKING/S3F_POSE_FILES/S3F_CFI_400945_CID58486178_seed_20261105_mode1.png",
    "06_S3F_INHIBITOR_DOCKING/S3F_POSE_FILES/S3F_CFI_400945_CID58486178_seed_20261106_mode1.png",
    "06_S3F_INHIBITOR_DOCKING/S3F_POSE_FILES/S3F_CFI_400945_CID58486178_seed_20261107_mode1.png",
    "06_S3F_INHIBITOR_DOCKING/S3F_POSE_FILES/S3F_RG_1530_CID135398512_seed_20261105_mode1.png",
    "06_S3F_INHIBITOR_DOCKING/S3F_POSE_FILES/S3F_RG_1530_CID135398512_seed_20261106_mode1.png",
    "06_S3F_INHIBITOR_DOCKING/S3F_POSE_FILES/S3F_RG_1530_CID135398512_seed_20261107_mode1.png",
]
for rel in s3_rel:
    src = s3_src / rel
    if not src.is_file():
        raise FileNotFoundError(src)
    dst = data_dst / rel
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)

(s3_dst / "02_SUPPLEMENTARY_FIGURES" / "S3").mkdir(parents=True)
(s3_dst / "04_CODE" / "R_SCRIPTS").mkdir(parents=True)
shutil.copy2(
    Path(r"external_data/KPY_SUPPLEMENTARY_FIGURES_ALL_20261127T064825Z/02_SUPPORT/S3/render_s3.R"),
    s3_dst / "02_SUPPLEMENTARY_FIGURES" / "S3" / "render_s3.R",
)
shutil.copy2(
    Path(r"external_data/KPY_ALL_FIGURES_NATURE_SUBMISSION_POLISH_R1_20261108T154401Z/04_CODE/R_SCRIPTS/nature_style_helpers.R"),
    s3_dst / "04_CODE" / "R_SCRIPTS" / "nature_style_helpers.R",
)
print(f"Staged Figure 5 source inputs and {len(s3_rel)} S3 data/image inputs at {STAGE}")
