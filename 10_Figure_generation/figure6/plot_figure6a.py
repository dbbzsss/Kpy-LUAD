from pathlib import Path
import sys
import json

import numpy as np
import pandas as pd

SKILL_SCRIPTS = Path(r"external_data/.codex/skills/scipilot-figure-skill/scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))
from setup_style import setup_style
from visual_qa import render_preview, audit_layout, print_report

ROOT = Path(r"external_data/KPY_FIG6_D1_MULTIAgent_TARGET_DISCOVERY_20261104T154800Z")
DIR = ROOT / "02_AGENT_A_FIG6A"
INPUT = DIR / "KpySig_DRUGGABLE_CORRELATION_ALL.tsv"
OUT = DIR / "FIG6A_R1"

def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(INPUT, sep="\t")
    df = df[df["tested"]].copy()
    selected = df["selection_pass"].astype(bool)
    rho_cut, fdr_cut = 0.30, 0.05
    y_cut = -np.log10(fdr_cut)

    setup_style(journal="nature", lang="en", use_sciplots=False)
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 9, "axes.titlesize": 10,
                         "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "legend.fontsize": 8, "axes.unicode_minus": False,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(7.2, 4.7), constrained_layout=True)
    ax.scatter(df.loc[~selected, "spearman_rho"], df.loc[~selected, "neg_log10_fdr"],
               s=12, c="#9AA0A6", alpha=0.33, linewidths=0,
               label="Other tested druggable genes", rasterized=True, zorder=1)
    ax.scatter(df.loc[selected, "spearman_rho"], df.loc[selected, "neg_log10_fdr"],
               s=22, c="#B2182B", alpha=0.88, linewidths=0.25, edgecolors="white",
               label=f"Selected (n={int(selected.sum())})", rasterized=True, zorder=3)
    ax.axvline(rho_cut, color="#333333", linestyle=(0, (4, 3)), linewidth=0.9, zorder=2)
    ax.axhline(y_cut, color="#333333", linestyle=(0, (4, 3)), linewidth=0.9, zorder=2)
    ax.text(rho_cut + 0.008, ax.get_ylim()[1] * 0.96, r"$\rho=0.30$", ha="left", va="top", fontsize=7)
    ax.text(ax.get_xlim()[0] + 0.01, y_cut + 0.5, "FDR = 0.05", ha="left", va="bottom", fontsize=7)
    ax.set_xlabel("Spearman correlation with frozen continuous KpySig risk score (ρ)")
    ax.set_ylabel("−log10(BH-adjusted P value)")
    ax.set_title("Druggable-gene expression and KpySig risk", loc="left", weight="bold", pad=8)
    ax.legend(loc="upper left", frameon=False, handletextpad=0.5, borderaxespad=0.2)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.margins(x=0.035, y=0.06)
    ax.grid(axis="y", color="#E6E6E6", linewidth=0.45, zorder=0)
    ax.grid(axis="x", visible=False)
    preview = OUT / "FIG6A_preview.png"
    render_preview(fig, str(preview), dpi=150)
    issues = audit_layout(fig)
    print_report(issues)
    (OUT / "FIG6A_VISUAL_QA.json").write_text(json.dumps(issues, ensure_ascii=False, indent=2), encoding="utf-8")
    if any(sev == "FAIL" for sev, _ in issues):
        raise RuntimeError("Figure 6A visual QA has FAIL issues; do not export final figure")
    base = OUT / "Figure6A_druggable_risk_scatter"
    fig.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, bbox_inches="tight", facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("FIG6A_EXPORT", *[str(base.with_suffix("." + ext)) for ext in ("png", "pdf", "svg", "tiff")], sep="\n")

if __name__ == "__main__":
    main()
