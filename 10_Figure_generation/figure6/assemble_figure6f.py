from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib import patches

SKILL_SCRIPTS = Path(r"external_data/.codex/skills/scipilot-figure-skill/scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))
from setup_style import setup_style  # noqa: E402
from export_figure import export_figure  # noqa: E402
from visual_qa import audit_layout, print_report, render_preview  # noqa: E402


def _panel_text(record: dict) -> tuple[str, str]:
    title = str(record["title"])
    subtitle = str(record["subtitle"])
    return title, subtitle


def build_figure(data: dict, preview_path: Path, qa_path: Path, out_stem: Path) -> None:
    style = setup_style(journal="general", lang="en", use_sciplots=True, constrained_layout=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 7.2,
        "axes.labelcolor": "#263746",
        "text.color": "#172B3A",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })

    panels = data["panels"]
    if len(panels) != 3:
        raise ValueError("Figure 6F requires exactly three frozen panels: native recovery, CFI-400945, RG-1530.")
    for rec in panels:
        image_path = Path(rec["image"])
        if not image_path.is_file():
            raise FileNotFoundError(image_path)

    width_in = 190.0 / 25.4
    height_in = float(data.get("height_mm", 132.0)) / 25.4
    fig = plt.figure(figsize=(width_in, height_in), facecolor="white")
    gs = fig.add_gridspec(
        nrows=3, ncols=3,
        height_ratios=(0.55, 4.45, 1.18),
        left=0.045, right=0.985, top=0.86, bottom=0.18,
        wspace=0.055, hspace=0.04,
    )
    fig.suptitle(
        "PLK4 experimental-pose recovery and candidate docking in 9Y9N",
        x=0.045, y=0.965, ha="left", va="top", fontsize=10.2, fontweight="bold", color="#15324A",
    )
    fig.text(
        0.045, 0.925,
        "Deposited receptor frame; native control and all three fixed-seed mode-1 poses shown per panel",
        ha="left", va="top", fontsize=7.2, color="#516575",
    )

    for idx, rec in enumerate(panels):
        ax_title = fig.add_subplot(gs[0, idx])
        ax_img = fig.add_subplot(gs[1, idx])
        ax_info = fig.add_subplot(gs[2, idx])
        title, subtitle = _panel_text(rec)

        ax_title.axis("off")
        ax_title.text(0.0, 0.78, chr(ord("A") + idx), transform=ax_title.transAxes,
                      fontsize=10.0, fontweight="bold", color="#15324A", ha="left", va="center")
        ax_title.text(0.11, 0.78, title, transform=ax_title.transAxes,
                      fontsize=8.0, fontweight="bold", color="#1E3548", ha="left", va="center")
        ax_title.text(0.11, 0.20, subtitle, transform=ax_title.transAxes,
                      fontsize=6.7, color="#526575", ha="left", va="center", wrap=True)

        img = mpimg.imread(rec["image"])
        ax_img.imshow(img)
        ax_img.set_axis_off()
        ax_img.set_facecolor("white")
        # A thin neutral keyline keeps differently rendered molecular panels visually aligned.
        ax_img.add_patch(patches.Rectangle((0, 0), 1, 1, transform=ax_img.transAxes,
                                           fill=False, linewidth=0.5, edgecolor="#D7DEE4", clip_on=False))

        ax_info.axis("off")
        lines = rec.get("annotations", [])
        if not lines:
            lines = ["No annotation supplied; see result tables."]
        for j, line in enumerate(lines[:4]):
            ax_info.text(0.02, 0.92 - j * 0.235, str(line), transform=ax_info.transAxes,
                         fontsize=6.65, color="#354B5C", ha="left", va="top", wrap=True)

        if idx < 2:
            fig.add_artist(plt.Line2D([0.045 + (idx + 1) * 0.313, 0.045 + (idx + 1) * 0.313],
                                      [0.20, 0.86], transform=fig.transFigure,
                                      color="#DDE3E8", linewidth=0.5, zorder=0))

    footnote = str(data["footnote"])
    fig.text(0.045, 0.105, footnote, ha="left", va="top", fontsize=6.3,
             color="#536575", wrap=True)
    scope_note = str(data.get(
        "scope_note",
        "Docking scores and geometric contacts are computational outputs; they do not establish binding, potency, selectivity, or therapeutic efficacy.",
    ))
    fig.text(0.045, 0.043, scope_note,
             ha="left", va="bottom", fontsize=6.3, color="#536575", wrap=True)

    preview_path.parent.mkdir(parents=True, exist_ok=True)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    render_preview(fig, str(preview_path), dpi=150)
    issues = audit_layout(fig)
    verdict = print_report(issues)
    qa_path.parent.mkdir(parents=True, exist_ok=True)
    qa_path.write_text(
        "SciPilot Figure visual QA\n"
        f"setup_style={json.dumps(style, ensure_ascii=False)}\n"
        f"verdict={verdict}\n"
        + "\n".join(f"{severity}\t{message}" for severity, message in issues)
        + "\n\nAI visual checklist: review rendered preview for text overlap/cropping, panel alignment, image balance, label legibility, and caveat visibility.\n",
        encoding="utf-8",
    )
    if any(severity == "FAIL" for severity, _ in issues):
        raise RuntimeError("SciPilot visual QA reported FAIL; revise the figure before export.")

    export_figure(
        fig,
        basename=str(out_stem),
        formats=("pdf", "svg", "png", "tiff"),
        dpi=600,
        size_inches=(width_in, height_in),
        grayscale_preview=True,
        tight=False,
        transparent=False,
    )
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Assemble final Figure 6F from audited molecular-render panels and frozen result annotations.")
    parser.add_argument("--data-json", required=True, type=Path)
    parser.add_argument("--preview", required=True, type=Path)
    parser.add_argument("--qa-report", required=True, type=Path)
    parser.add_argument("--out-stem", required=True, type=Path)
    args = parser.parse_args()
    build_figure(json.loads(args.data_json.read_text(encoding="utf-8")), args.preview, args.qa_report, args.out_stem)


if __name__ == "__main__":
    main()
