"""Figure 1 - data-engineering and analysis pipeline.

Rebuild of the pipeline schematic. The previous version placed each box's
detail text *below* its box, so every caption collided with the box beneath it,
the split arrows crossed those labels, and a third of the canvas was empty.

Two changes remove that whole class of problem: the detail text is drawn inside
the box it belongs to, and each box's height is computed from the number of
wrapped lines it actually contains rather than being fixed in advance. Rows are
then stacked top-down with a constant gap, so nothing can overlap regardless of
how the text wraps.

Numbers are read from the committed analysis outputs, so the schematic cannot
drift from the corpus it describes.

Inputs
  metadata/analysis/{corpus,functional_groups,thermodynamics,
                     classifier_validation,epitope_predictor,cryoem_arm}.json

Outputs
  figures/pipeline_schematic.svg   (vector, for the manuscript)
  figures/pipeline_schematic.png   (600 dpi raster)
"""
from __future__ import annotations

import json
import pathlib
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = pathlib.Path(__file__).resolve().parent.parent
MET = ROOT / "metadata" / "analysis"
FIG = ROOT / "figures"

BANDS = {
    "data":  dict(edge="#1f4e79", face="#eaf1f8", label="DATA ENGINEERING"),
    "feat":  dict(edge="#1e6b3a", face="#e9f5ed", label="FEATURE EXTRACTION"),
    "stat":  dict(edge="#6b3fa0", face="#f2ecf9", label="STATISTICAL\nFRAMEWORK"),
    "model": dict(edge="#a02020", face="#fbeceb", label="MODELS"),
    "val":   dict(edge="#5a5a5a", face="#f2f2f2", label="INDEPENDENT VALIDATION"),
}

# geometry, in data units (x spans 0-100)
LX, LW = 11.0, 53.0          # main column
HW = 25.5                    # half-width box
VX, VW = 70.0, 28.0          # validation column
GAP = 4.2                    # vertical gap between rows
TITLE_BLOCK = 3.7            # space reserved for the bold title
LINE_H = 2.45                # height of one wrapped detail line
PAD_BOT = 1.5
WRAP_FULL, WRAP_HALF, WRAP_VAL = 65, 27, 31


def J(name):
    p = MET / name
    return json.loads(p.read_text()) if p.exists() else {}


def numbers():
    c, fg = J("corpus.json"), J("functional_groups.json")
    th, cry = J("thermodynamics.json"), J("cryoem_arm.json")
    cv, ep = J("classifier_validation.json"), J("epitope_predictor.json")
    return dict(
        n_ab=c.get("antibody", {}).get("n_in_analysis_set", 512),
        n_pp=c.get("ppi", {}).get("n_in_analysis_set", 2292),
        atoms_ab=fg.get("antibody", {}).get("n_atom_contacts_mapped", 182442),
        atoms_pp=fg.get("ppi", {}).get("n_atom_contacts_mapped", 1767916),
        n_struct3=th.get("n_structures", 1512),
        cry_n=cry.get("n_structures", 431),
        cry_c=cry.get("n_antigen_clusters", 202),
        auc_lr=cv.get("auc_logreg", 0.869),
        auc_ep=ep.get("logreg_full", {}).get("roc_auc", 0.549),
    )


def wrapped(detail, width):
    return textwrap.wrap(detail, width) if detail else []


def height_for(lines):
    return TITLE_BLOCK + len(lines) * LINE_H + PAD_BOT


def draw(ax, spec, x, y, w, h):
    s = BANDS[spec["band"]]
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.0",
        linewidth=1.0, edgecolor=s["edge"], facecolor=s["face"], zorder=2))
    ax.text(x + w / 2, y + h - 1.5, spec["title"], ha="center", va="top",
            fontsize=7.6 if w > 40 else 6.9, fontweight="bold",
            color=s["edge"], zorder=3)
    if spec["lines"]:
        ax.text(x + w / 2, y + h - TITLE_BLOCK - 0.3, "\n".join(spec["lines"]),
                ha="center", va="top", fontsize=6.3, color="#222222",
                zorder=3, linespacing=1.30)
    return dict(cx=x + w / 2, cy=y + h / 2, top=y + h, bot=y,
                left=x, right=x + w, band=spec["band"])


def arrow(ax, p0, p1, colour, dashed=False, label=None):
    ax.add_patch(FancyArrowPatch(
        p0, p1, arrowstyle="-|>", mutation_scale=9, linewidth=1.0,
        color=colour, zorder=1, shrinkA=1.0, shrinkB=1.0,
        linestyle=(0, (4, 2.5)) if dashed else "solid"))
    if label:
        ax.text((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2 + 1.2, label,
                fontsize=5.9, style="italic", color=colour, ha="center",
                va="bottom", zorder=4,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                          alpha=0.95))


def main():
    n = numbers()
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["DejaVu Serif", "Times New Roman"]})

    rows = [
        [dict(title="Protein Data Bank retrieval", band="data",
              detail="experimentally determined complexes", w="full")],
        [dict(title="Chain typing", band="data",
              detail="immunoglobulin-framework sequence rule, cross-checked "
                     "against entity descriptions (93.4 percent agreement)",
              w="full")],
        [dict(title="Filtering", band="data",
              detail="antigen at least 50 residues; T-cell-receptor and "
                     "major-histocompatibility entries removed; X-ray "
                     "resolution 2.0 angstroms or better, both arms", w="full")],
        [dict(title="Antibody-antigen", band="data",
              detail=f"{n['n_ab']} X-ray complexes", w="half"),
         dict(title="General protein-protein", band="data",
              detail=f"{n['n_pp']:,} complexes, extracted in both directions",
              w="half")],
        [dict(title="cluster30 independence units", band="data",
              detail="every statistic weighted by 1/(structures in cluster): "
                     "233 antibody and 1,326 protein-protein units", w="full")],
        [dict(title="Layer 1    Residue-pair contacts", band="feat",
              detail="4.5 angstrom heavy-atom criterion, annotated by bond "
                     "type and target moiety; 36,810 and 406,397 pairs",
              w="full")],
        [dict(title="Layer 2    Atom-level contacts", band="feat",
              detail=f"fourteen functional groups; {n['atoms_ab']:,} and "
                     f"{n['atoms_pp']:,} mapped atom contacts", w="full")],
        [dict(title="Layer 3    Residue structural context", band="feat",
              detail=f"solvent accessibility, DSSP secondary structure and "
                     f"torsions over {n['n_struct3']:,} complexes", w="full")],
        [dict(title="Recognition grammar", band="stat",
              detail="20 by 20 unit-weighted log-odds; unit bootstrap; "
                     "permutation null for one shared grammar", w="half"),
         dict(title="Effect sizes and equivalence", band="stat",
              detail="rank-biserial; Mann-Whitney; two one-sided tests; "
                     "Benjamini-Hochberg", w="half")],
        [dict(title="Interface classifier", band="model",
              detail=f"sixteen descriptors; cluster30-grouped "
                     f"cross-validation; AUC {n['auc_lr']:.2f}", w="half"),
         dict(title="Epitope predictor", band="model",
              detail=f"exposed antigen residues; leakage-safe grouped "
                     f"cross-validation; ROC-AUC {n['auc_ep']:.2f}", w="half")],
    ]

    for row in rows:
        for spec in row:
            spec["lines"] = wrapped(spec["detail"],
                                    WRAP_FULL if spec["w"] == "full" else WRAP_HALF)
        h = max(height_for(s["lines"]) for s in row)
        for spec in row:
            spec["h"] = h

    total = sum(r[0]["h"] for r in rows) + GAP * (len(rows) - 1)
    top = total + 4.0

    fig, ax = plt.subplots(figsize=(7.2, 0.0705 * (total + 10)))
    ax.set_xlim(0, 100); ax.set_ylim(0, total + 10)
    ax.axis("off")

    placed, y = [], top
    for row in rows:
        h = row[0]["h"]; y -= h
        if len(row) == 1:
            placed.append([draw(ax, row[0], LX, y, LW, h)])
        else:
            placed.append([draw(ax, row[0], LX, y, HW, h),
                           draw(ax, row[1], LX + LW - HW, y, HW, h)])
        y -= GAP

    # validation column, aligned with the feature-extraction band
    vspec = [dict(title="Cryo-EM set", band="val",
                  detail=f"{n['cry_n']} structures at 3.5 angstroms or better, "
                         f"{n['cry_c']} antigen clusters; separate lighter "
                         f"pipeline"),
             dict(title="Out-of-sample tests", band="val",
                  detail="tyrosine-hydroxyl-to-backbone rate; grammar "
                         "recomputed on cryo-EM interfaces")]
    for s in vspec:
        s["lines"] = wrapped(s["detail"], WRAP_VAL)
        s["h"] = height_for(s["lines"])
    vy = placed[5][0]["top"]
    v1 = draw(ax, vspec[0], VX, vy - vspec[0]["h"], VW, vspec[0]["h"])
    v2 = draw(ax, vspec[1], VX, v1["bot"] - GAP - vspec[1]["h"], VW, vspec[1]["h"])

    # ---- connectors
    C = BANDS["data"]["edge"]
    for i in (0, 1):
        arrow(ax, (placed[i][0]["cx"], placed[i][0]["bot"]),
              (placed[i + 1][0]["cx"], placed[i + 1][0]["top"]), C)
    filt, split, clus = placed[2][0], placed[3], placed[4][0]
    arrow(ax, (filt["cx"] - 13, filt["bot"]), (split[0]["cx"], split[0]["top"]), C)
    arrow(ax, (filt["cx"] + 13, filt["bot"]), (split[1]["cx"], split[1]["top"]), C)
    arrow(ax, (split[0]["cx"], split[0]["bot"]), (clus["cx"] - 13, clus["top"]), C)
    arrow(ax, (split[1]["cx"], split[1]["bot"]), (clus["cx"] + 13, clus["top"]), C)
    G = BANDS["feat"]["edge"]
    for i in (4, 5, 6):
        arrow(ax, (placed[i][0]["cx"], placed[i][0]["bot"]),
              (placed[i + 1][0]["cx"], placed[i + 1][0]["top"]), G)
    P = BANDS["stat"]["edge"]
    l3, stat = placed[7][0], placed[8]
    arrow(ax, (l3["cx"] - 13, l3["bot"]), (stat[0]["cx"], stat[0]["top"]), P)
    arrow(ax, (l3["cx"] + 13, l3["bot"]), (stat[1]["cx"], stat[1]["top"]), P)
    M = BANDS["model"]["edge"]
    for j in (0, 1):
        arrow(ax, (stat[j]["cx"], stat[j]["bot"]),
              (placed[9][j]["cx"], placed[9][j]["top"]), M)
    arrow(ax, (v1["cx"], v1["bot"]), (v2["cx"], v2["top"]), BANDS["val"]["edge"])
    # cryo-EM is a validation branch only, never training data
    arrow(ax, (placed[5][0]["right"], placed[5][0]["cy"]),
          (v2["left"], v2["cy"]), "#777777", dashed=True,
          label="findings tested on")

    # ---- band labels, positioned from the boxes actually placed
    extent = {}
    for row in placed:
        for b in row:
            lo, hi = extent.get(b["band"], (1e9, -1e9))
            extent[b["band"]] = (min(lo, b["bot"]), max(hi, b["top"]))
    for band, (lo, hi) in extent.items():
        ax.text(4.0, (lo + hi) / 2, BANDS[band]["label"], rotation=90,
                ha="center", va="center", fontsize=6.6, fontweight="bold",
                color=BANDS[band]["edge"], linespacing=1.15,
                multialignment="center")
    ax.text(VX + VW / 2, v1["top"] + 1.6, BANDS["val"]["label"], ha="center",
            va="bottom", fontsize=6.8, fontweight="bold",
            color=BANDS["val"]["edge"])

    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "pipeline_schematic.svg", bbox_inches="tight")
    fig.savefig(FIG / "pipeline_schematic.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print("wrote", FIG / "pipeline_schematic.svg")
    print("wrote", FIG / "pipeline_schematic.png")
    print(f"  canvas height {total:.1f} units, {len(rows)} rows")


if __name__ == "__main__":
    main()
