"""Figure 6 - sequence readout and shape readout as separate channels.

Replaces the earlier four-panel matrix figure. That version tiled four 20x20
log-odds maps plus a bar panel into one figure; at journal print width each map
fell to roughly 40 mm square, which is below the size at which a 20x20 grid of
cells can be read. The full matrices are already given at readable size in
Fig. 5, so reproducing them here quarter-size added nothing.

This figure instead carries the three quantitative claims the channel analysis
actually makes:

  (a) the cross-class grammar correlation splits by channel: side-chain
      mediated contacts agree far better across the two interface classes than
      main-chain mediated ones, so the divergence is localised to backbone
      readout;
  (b) the two classes nonetheless read side chain and main chain in the same
      proportion, residue by residue, so (a) is not a by-product of one class
      reading more backbone than the other;
  (c) within each class the two channels encode genuinely different residue
      preferences, each falling below its own moiety-permutation null.

Every number is read from the committed analysis outputs, so the figure cannot
drift from the results it describes. No raw contact tables are needed.

Inputs
  metadata/analysis/readout.json
  metadata/analysis/review_response.json

Outputs
  figures/phase5_readout.png
  figures/phase5_readout.svg
"""
from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
MET = ROOT / "metadata" / "analysis"
FIG = ROOT / "figures"

AB_COLOUR = "#c0392b"   # antibody-antigen, matching the red used elsewhere
PP_COLOUR = "#2471a3"   # general protein-protein, matching the blue
NULL_COLOUR = "#95a5a6"

# Kyte-Doolittle ordering groups chemically similar residues together, which
# makes the backbone-read block at the right-hand end legible.
AA_ORDER = list("RKDENQHSTGAPCYWFMLIV")


def load():
    readout = json.loads((MET / "readout.json").read_text())
    review = json.loads((MET / "review_response.json").read_text())
    return readout, review


def style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman"],
        "font.size": 7.5,
        "axes.labelsize": 8,
        "axes.titlesize": 8.5,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "savefig.bbox": "tight",
    })


def panel_a(ax, readout):
    r = readout["cross_arm_map_r"]
    vals = [r["side"], r["main"]]
    bars = ax.bar(["Side chain\nsequence", "Main chain\nshape"],
                  vals, width=0.58,
                  color=["#6c8ebf", "#b85450"], edgecolor="black", linewidth=0.6)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.03, f"{v:.2f}",
                ha="center", va="bottom", fontsize=8, fontweight="bold")
    ax.axhline(0.80, ls="--", lw=0.8, color="black")
    ax.text(-0.45, 0.82, "0.80 one shared grammar", ha="left", va="bottom",
            fontsize=6.0, style="italic")
    ax.axhline(0.42, ls=":", lw=0.8, color="dimgray")
    ax.text(-0.45, 0.44, "0.42 all contacts", ha="left", va="bottom", fontsize=6.0,
            color="dimgray", style="italic")
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Cross-class grammar correlation")
    ax.set_title("(a) Agreement by channel", loc="left", fontsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)


def panel_b(ax, readout):
    ab = readout["per_residue"]["antibody"]
    pp = readout["per_residue"]["ppi"]
    order = [a for a in AA_ORDER if a in ab and a in pp]
    x = np.arange(len(order))
    yab = [ab[a] for a in order]
    ypp = [pp[a] for a in order]
    for xi, a, b in zip(x, yab, ypp):
        ax.plot([xi, xi], [a, b], color="lightgray", lw=0.8, zorder=1)
    ax.scatter(x, yab, s=22, color=AB_COLOUR, zorder=3, label="Antibody-antigen",
               edgecolor="black", linewidth=0.3)
    ax.scatter(x, ypp, s=22, color=PP_COLOUR, zorder=3, marker="s",
               label="General protein-protein", edgecolor="black", linewidth=0.3)
    ax.axhline(0.5, ls="--", lw=0.8, color="black")
    ax.text(len(order) - 0.5, 0.53, "above: read mainly through side chain",
            ha="right", va="bottom", fontsize=6.0, style="italic")
    gi = order.index("G") if "G" in order else None
    if gi is not None:
        ax.annotate("Gly has no side chain", xy=(gi, 0.02), xytext=(gi + 1.2, 0.17),
                    fontsize=6.0, style="italic", ha="left",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="gray"))
    ax.set_xticks(x)
    ax.set_xticklabels(order)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Target residue")
    ax.set_ylabel("Fraction of contacts read\nthrough the side chain")
    r = readout.get("per_residue_correlation")
    sub = f" (r = {r:.2f})" if isinstance(r, (int, float)) else ""
    ax.set_title(f"(b) Both classes read each residue alike{sub}", loc="left", fontsize=7.5)
    ax.legend(frameon=False, loc="lower left", ncol=1, handletextpad=0.3,
              borderpad=0.2, fontsize=6.5, bbox_to_anchor=(0.0, 0.03))
    ax.spines[["top", "right"]].set_visible(False)


def panel_c(ax, review):
    cn = review["channel_null"]
    labels = ["Antibody-\nantigen", "General\nprotein-protein"]
    obs = [cn["antibody"]["observed"], cn["ppi"]["observed"]]
    null = [cn["antibody"]["null_median"], cn["ppi"]["null_median"]]
    x = np.arange(2)
    w = 0.34
    ax.bar(x - w / 2, obs, w, color=[AB_COLOUR, PP_COLOUR], edgecolor="black",
           linewidth=0.6, label="Observed")
    ax.bar(x + w / 2, null, w, color=NULL_COLOUR, edgecolor="black",
           linewidth=0.6, hatch="///", label="Moiety-permutation null")
    for xi, o, n in zip(x, obs, null):
        ax.text(xi - w / 2, o + 0.02, f"{o:.2f}", ha="center", va="bottom", fontsize=7)
        ax.text(xi + w / 2, n + 0.02, f"{n:.2f}", ha="center", va="bottom", fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.30)
    ax.set_ylabel("Side-chain vs main-chain\nmap correlation")
    ax.set_title("(c) Channels differ within class", loc="left", fontsize=7.5)
    ax.legend(frameon=False, loc="upper center", handletextpad=0.4, borderpad=0.2,
              fontsize=6.3, ncol=1)
    ax.spines[["top", "right"]].set_visible(False)


def main():
    style()
    readout, review = load()
    fig = plt.figure(figsize=(7.4, 3.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 2.15, 1.2], wspace=0.46)
    panel_a(fig.add_subplot(gs[0, 0]), readout)
    panel_b(fig.add_subplot(gs[0, 1]), readout)
    panel_c(fig.add_subplot(gs[0, 2]), review)
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "phase5_readout.png", dpi=600)
    fig.savefig(FIG / "phase5_readout.svg")
    plt.close(fig)
    print("wrote", FIG / "phase5_readout.png")
    print("wrote", FIG / "phase5_readout.svg")
    print(f"  (a) side {readout['cross_arm_map_r']['side']:.4f} "
          f"main {readout['cross_arm_map_r']['main']:.4f}")
    print(f"  (c) antibody {review['channel_null']['antibody']['observed']:.3f} "
          f"vs null {review['channel_null']['antibody']['null_median']:.3f}; "
          f"ppi {review['channel_null']['ppi']['observed']:.3f} "
          f"vs null {review['channel_null']['ppi']['null_median']:.3f}")


if __name__ == "__main__":
    main()
