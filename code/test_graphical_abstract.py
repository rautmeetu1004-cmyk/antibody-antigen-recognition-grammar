"""Geometry guard for the graphical abstract.

A graphical abstract is the most visible figure in a submission and the one
least likely to be proofread at full size, so its text is checked mechanically
rather than by eye. Matplotlib will happily draw one label straight through
another, and character-width estimates are not reliable enough to place
columns, so this re-renders each panel and measures the actual extents.

Fails if any two text items in a panel overlap, or if any item runs outside the
panel. Run it after editing build_graphical_abstract.py.
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "ga", HERE / "build_graphical_abstract.py")
ga = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ga)

# items that are meant to sit inside another, or are decorative overlays
ALLOWED = {("r", "0.49"), ("r", "0.13")}


def extents(ax, fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    out = []
    for t in ax.texts:
        if not t.get_text().strip():
            continue
        bb = t.get_window_extent(renderer=r)
        (x0, y0), (x1, y1) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
        out.append((t.get_text(), x0, x1, y0, y1))
    return out


def check(name, items, xlim=(0.0, 10.0)):
    problems = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i], items[j]
            if (a[0], b[0]) in ALLOWED or (b[0], a[0]) in ALLOWED:
                continue
            if a[1] < b[2] and b[1] < a[2] and a[3] < b[4] and b[3] < a[4]:
                problems.append(
                    f"    overlap: {a[0][:44]!r}  <->  {b[0][:44]!r}")
    for it in items:
        if it[2] > xlim[1] + 0.02 or it[1] < xlim[0] - 0.02:
            problems.append(
                f"    outside panel (x {it[1]:.2f} to {it[2]:.2f}): {it[0][:44]!r}")
    print(f"  {name}: {len(items)} text items, {len(problems)} problems")
    for p in problems:
        print(p)
    return problems


def main():
    tyr = ga.tyrosine_backbone(ga.fgroup("antibody"), ga.fgroup("ppi"))
    hm, diff = ga.J("heatmap.json"), ga.J("differential.json")
    rd, epi = ga.J("readout.json"), ga.J("epitope_logic.json")

    panels = [("panel a", lambda ax: ga.panel_a(ax, hm, diff)),
              ("panel b", lambda ax: ga.panel_b(ax, rd, tyr)),
              ("panel c", lambda ax: ga.panel_c(ax, epi))]

    bad = []
    for name, draw in panels:
        fig = plt.figure(figsize=(16.2, 5.9))
        gs = fig.add_gridspec(1, 3, left=0.035, right=0.985, top=0.90,
                              bottom=0.06, wspace=0.30)
        ax = fig.add_subplot(gs[0, 1])
        draw(ax)
        bad += check(name, extents(ax, fig))
        plt.close(fig)

    print()
    if bad:
        print(f"FAIL: {len(bad)} layout problems")
        return 1
    print("PASS: no overlapping or overflowing text in any panel")
    return 0


if __name__ == "__main__":
    sys.exit(main())
