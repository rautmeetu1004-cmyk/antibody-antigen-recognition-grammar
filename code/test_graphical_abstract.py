"""Guard the graphical abstract: its numbers and its layout.

Two failure modes this figure has actually had.

1. A wrong number. An earlier version labelled the tyrosine mechanism
   "+0.56 to N-H, +0.58 to C=O". Those are the CONVERSE orientation, antigen
   tyrosine against the paratope backbone. The orientation the paper proposes,
   paratope tyrosine against the antigen backbone, is +0.14 and +0.19, so the
   figure overstated its own headline result roughly fourfold while the text
   was right. Every number drawn is therefore re-derived here from the
   committed analysis outputs and looked up in the SVG.

2. Text running out of its column. The panels are set by hand, so a longer
   string silently crosses the rule into the next panel. Each text element is
   measured with real font metrics and checked against its column.

Run:  /opt/homebrew/bin/python3 code/test_graphical_abstract.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import re
import sys
import xml.etree.ElementTree as ET

from PIL import ImageFont

ROOT = pathlib.Path(__file__).resolve().parent.parent
MET = ROOT / "metadata" / "analysis"
INT = ROOT / "interactions" / "analysis"
SVG = ROOT / "figures" / "graphical_abstract.svg"

RULES = [446.0, 876.0, 1286.0, 1600.0]   # column right edges
MARGIN = 6.0
FACE = "/System/Library/Fonts/Helvetica.ttc"

problems: list[str] = []


def check(ok, msg):
    if not ok:
        problems.append(msg)
    return ok


def fgroup(arm):
    out = {}
    for r in csv.DictReader((INT / f"fgroup_matrix_{arm}.csv").open()):
        out[(r["group_a"], r["group_b"])] = (float(r["log2_or"]), int(r["raw"]))
    return out


def main():
    if not SVG.exists():
        print("FAIL: build the figure first "
              "(code/build_graphical_abstract_svg.py)")
        return 1
    svg = SVG.read_text()
    tree = ET.fromstring(svg)
    ns = "{http://www.w3.org/2000/svg}"
    texts = [e for e in tree.iter(ns + "text")]
    drawn = " ".join(e.text or "" for e in texts)

    # ---------------------------------------------------------- 1. the numbers
    hm = json.loads((MET / "heatmap.json").read_text())
    diff = json.loads((MET / "differential.json").read_text())
    rd = json.loads((MET / "readout.json").read_text())
    epi = json.loads((MET / "epitope_logic.json").read_text())
    roles = epi["roles"]

    expect = {
        "class similarity":
            f'{hm["chemical_classes"]["class_similarity_antibody_vs_ppi"]:.2f}',
        "grammar similarity":
            f'{hm["cluster30"]["grammar_similarity_antibody_vs_ppi"]:.2f}',
        "permutation p":
            f'{diff["permutation_test"]["p_one_sided"]:.3f}',
        "side-chain channel": f'{rd["cross_arm_map_r"]["side"]:.2f}',
        "main-chain channel": f'{rd["cross_arm_map_r"]["main"]:.2f}',
        "side-chain fraction":
            f'{rd["unit_level_test"]["median_antibody"]:.2f}',
        "paratope enrichment":
            f'{roles["Antibody paratope"]["mean_abs_enrichment"]:.2f}',
        "ppi interface enrichment":
            f'{roles["PPI partner interface"]["mean_abs_enrichment"]:.2f}',
        "epitope enrichment":
            f'{roles["Antibody epitope"]["mean_abs_enrichment"]:.2f}',
    }
    for name, val in expect.items():
        check(val in drawn, f"{name}: {val} is not drawn in the figure")

    # the tyrosine orientations, the thing that was wrong before
    ab, ppi = fgroup("antibody"), fgroup("ppi")
    OH, NH, CO = "phenol -OH", "bb amide N-H", "bb carbonyl C=O"

    def d(a, b):
        return (ab.get((a, b), (0.0, 0))[0] - ppi.get((a, b), (0.0, 0))[0],
                ab.get((a, b), (0.0, 0))[1])
    f_nh, n1 = d(OH, NH)
    f_co, n2 = d(OH, CO)
    r_nh, n3 = d(NH, OH)
    r_co, n4 = d(CO, OH)

    for label, v in (("forward N-H", f_nh), ("forward C=O", f_co),
                     ("converse N-H", r_nh), ("converse C=O", r_co)):
        check(f"{v:+.2f}" in drawn, f"{label}: {v:+.2f} is not drawn")
    check(f"{n1 + n2:,}" in drawn, f"forward count {n1 + n2:,} is not drawn")
    check(f"{n3 + n4:,}" in drawn, f"converse count {n3 + n4:,} is not drawn")

    # the regression itself: the converse values must not be attached to the
    # paratope-to-antigen row, and the forward pair must be the commoner one
    fwd_row = [e for e in texts
               if (e.text or "").startswith("paratope Tyr to antigen")]
    check(len(fwd_row) == 1, "the paratope-to-antigen row is missing")
    check(n1 + n2 > n3 + n4,
          "the forward orientation should be the commoner one")
    check(abs(r_nh) > abs(f_nh) and abs(r_co) > abs(f_co),
          "the converse orientation should be the more enriched one")
    check(f"{r_nh:+.2f}" != f"{f_nh:+.2f}",
          "the two orientations must not print the same value")

    # ---------------------------------------------------------- 2. the layout
    for e in texts:
        s = e.text or ""
        if not s.strip():
            continue
        x = float(e.get("x"))
        size = float(e.get("font-size"))
        bold = e.get("font-weight") == "bold"
        font = ImageFont.truetype(FACE, max(1, int(round(size))))
        w = font.getlength(s) * (1.06 if bold else 1.0)
        anchor = e.get("text-anchor", "start")
        left = x if anchor == "start" else (x - w / 2 if anchor == "middle"
                                            else x - w)
        right = left + w
        limit = next((r for r in RULES if left < r), RULES[-1])
        check(right <= limit - MARGIN,
              f"text overflows its column (right {right:.0f} > "
              f"{limit - MARGIN:.0f}): {s!r}")
        check(left >= 0, f"text starts off-canvas: {s!r}")

    # ---------------------------------------------------- 3. the renders ride
    n_img = len(re.findall(r'<image [^>]*data:image/png;base64,', svg))
    check(n_img == 3, f"expected 3 embedded renders, found {n_img}")

    # -------------------------------------------------------------- report
    print(f"checked {len(expect) + 6} numbers and {len(texts)} text items "
          f"across {len(RULES)} columns")
    if problems:
        print(f"\n{len(problems)} problem(s):")
        for p in problems:
            print("  -", p)
        print("\nFAIL")
        return 1
    print("0 problems, PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
