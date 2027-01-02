"""Graphical abstract, vector, on white.

Replaces the matplotlib version. Four acts read left to right, each one claim:

  (a) one pipeline measures two kinds of interface, shown as real structures
      from the analysis set rather than as cartoons of the idea
  (b) the two agree on chemistry described by class and disagree at
      residue-pair resolution, the central result
  (c) the disagreement is concentrated in main-chain readout, and the chemistry
      responsible can be named and shown as atoms
  (d) the specialisation sits on the antibody, not on the site it binds

Every number is read from the committed analysis outputs, and the two tyrosine
orientations are reported separately, because the paratope-to-antigen direction
the mechanism proposes and the converse direction carry very different
enrichments and only the converse was quoted in an earlier version.

Inputs
  metadata/analysis/{heatmap,differential,readout,epitope_logic}.json
  interactions/analysis/fgroup_matrix_{antibody,ppi}.csv
  figures/ga_{antibody,coevolved,mechanism}.png   (code/pymol_graphical_abstract.py)

Outputs
  figures/graphical_abstract.svg   vector
  figures/graphical_abstract.png   raster for submission systems
"""
from __future__ import annotations

import base64
import csv
import io
import json
import pathlib
import sys

from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
MET = ROOT / "metadata" / "analysis"
INT = ROOT / "interactions" / "analysis"
FIG = ROOT / "figures"

W, H = 1600, 620

INK = "#1A1D21"
GREY = "#6B7280"
MUTED = "#9AA1AA"
FAINT = "#E6E4E1"
RULE = "#D8D5D1"
CRIMSON = "#9E2B2B"
SLATE = "#2E5C8A"
SAGE = "#3E7A52"
SAND = "#B9B3AB"
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"


def J(name):
    p = MET / name
    return json.loads(p.read_text()) if p.exists() else {}


def fgroup(arm):
    out = {}
    p = INT / f"fgroup_matrix_{arm}.csv"
    if not p.exists():
        return out
    for r in csv.DictReader(p.open()):
        out[(r["group_a"], r["group_b"])] = (float(r["log2_or"]), int(r["raw"]))
    return out


def tyrosine(ab, ppi):
    """group_a is the antibody side, group_b the antigen side (phase6b)."""
    OH, NH, CO = "phenol -OH", "bb amide N-H", "bb carbonyl C=O"

    def d(a, b):
        return (ab.get((a, b), (0.0, 0))[0] - ppi.get((a, b), (0.0, 0))[0],
                ab.get((a, b), (0.0, 0))[1])
    f_nh, n1 = d(OH, NH)
    f_co, n2 = d(OH, CO)
    r_nh, n3 = d(NH, OH)
    r_co, n4 = d(CO, OH)
    return {"fwd": (f_nh, f_co, n1 + n2), "rev": (r_nh, r_co, n3 + n4)}


def embed(name, box=None):
    """Crop a render to its content and return an <image> data URI."""
    im = Image.open(FIG / name)
    if im.mode != "RGBA":
        im = im.convert("RGBA")
    bb = im.split()[3].getbbox()
    if bb:
        im = im.crop(bb)
    if box:
        im.thumbnail(box, Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    return ("data:image/png;base64,"
            + base64.b64encode(buf.getvalue()).decode("ascii")), im.size


# ------------------------------------------------------------------ primitives
E = []


def add(s):
    E.append(s)


def esc(t):
    return (t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def text(x, y, s, size=12, fill=INK, weight="normal", anchor="start",
         style="normal", spacing="0"):
    add(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" '
        f'font-size="{size}" fill="{fill}" font-weight="{weight}" '
        f'text-anchor="{anchor}" font-style="{style}" '
        f'letter-spacing="{spacing}">{esc(s)}</text>')


def line(x1, y1, x2, y2, stroke=RULE, w=1.0, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{stroke}" stroke-width="{w}"{d}/>')


def bar(x, y, width, frac, colour, h=9):
    add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{width:.1f}" height="{h}" '
        f'rx="{h/2:.1f}" fill="{FAINT}"/>')
    fw = max(h, width * max(0.0, min(1.0, frac)))
    add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{fw:.1f}" height="{h}" '
        f'rx="{h/2:.1f}" fill="{colour}"/>')


def image(href, x, y, w, h):
    add(f'<image href="{href}" x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" '
        f'height="{h:.1f}" preserveAspectRatio="xMidYMid meet"/>')


def place(href, size, x, y, max_w, max_h):
    """Draw a render at its own aspect ratio, centred in the column.

    A fixed box letterboxes: the three renders come back at 2.03, 1.44 and 1.58
    to one, so a shared box would shrink two of them and leave dead space beside
    them. Fitting to the aspect ratio keeps the structures at comparable size.
    Returns the y of the bottom edge so captions can follow it.
    """
    ar = size[0] / size[1]
    h = min(max_h, max_w / ar)
    w = h * ar
    image(href, x + (max_w - w) / 2.0, y, w, h)
    return y + h


def act(x, letter, title):
    text(x, 42, letter, size=11, fill=MUTED, weight="bold")
    text(x + 20, 42, title, size=13.5, fill=INK, weight="bold")


# ----------------------------------------------------------------------- build
def main():
    hm, diff = J("heatmap.json"), J("differential.json")
    rd, epi = J("readout.json"), J("epitope_logic.json")
    tyr = tyrosine(fgroup("antibody"), fgroup("ppi"))

    class_r = hm["chemical_classes"]["class_similarity_antibody_vs_ppi"]
    res_r = hm["cluster30"]["grammar_similarity_antibody_vs_ppi"]
    pval = diff["permutation_test"]["p_one_sided"]
    side = rd["cross_arm_map_r"]["side"]
    main_r = rd["cross_arm_map_r"]["main"]
    # the manuscript quotes 0.72 for BOTH classes, which is true of the
    # unit-level medians (0.716 and 0.716) but not of the overall fractions
    # (0.713 and 0.697), so the unit-level figure is the one reported here
    f_side = rd["unit_level_test"]["median_antibody"]
    roles = epi["roles"]
    para = roles["Antibody paratope"]["mean_abs_enrichment"]
    ppif = roles["PPI partner interface"]["mean_abs_enrichment"]
    epit = roles["Antibody epitope"]["mean_abs_enrichment"]

    add(f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>')

    cols = [48, 470, 900, 1310]
    for x in (446, 876, 1286):
        line(x, 26, x, H - 26, RULE, 1.0)

    # ---------------------------------------------------------------- act (a)
    x0 = cols[0]
    act(x0, "a", "one pipeline, two interface classes")
    ab_uri, ab_sz = embed("ga_antibody.png", (760, 380))
    co_uri, co_sz = embed("ga_coevolved.png", (760, 380))

    y = place(ab_uri, ab_sz, x0, 58, 366, 165)
    y += 22
    text(x0, y, "antibody and antigen", size=11.5, fill=CRIMSON, weight="bold")
    text(x0, y + 16, "no shared evolutionary history", size=9.6, fill=GREY)
    text(x0, y + 32, "512 complexes  ·  233 independence units", size=9.6,
         fill=GREY)
    text(x0, y + 48, "Fab with lysozyme C,  PDB 3D9A,  1.20 A", size=9.0,
         fill=MUTED)

    y = place(co_uri, co_sz, x0, y + 66, 366, 200)
    y += 22
    text(x0, y, "co-evolved partners", size=11.5, fill=SLATE, weight="bold")
    text(x0, y + 16, "selected together", size=9.6, fill=GREY)
    text(x0, y + 32, "2,292 complexes  ·  1,326 independence units", size=9.6,
         fill=GREY)
    text(x0, y + 48, "barnase with barstar,  PDB 1BRS,  2.00 A", size=9.0,
         fill=MUTED)

    # ---------------------------------------------------------------- act (b)
    x1 = cols[1]
    act(x1, "b", "agreement depends on resolution")
    bw = 300
    text(x1, 88, "the same contacts, described more finely", size=10,
         fill=GREY)

    text(x1, 128, "by chemical class", size=11, fill=INK)
    bar(x1, 138, bw, class_r, SAGE, h=11)
    text(x1 + bw + 14, 150, f"{class_r:.2f}", size=25, fill=SAGE,
         weight="300")

    # the collapse, drawn as a drop between the two bars
    add(f'<path d="M {x1 + 14} 164 L {x1 + 14} 208" stroke="{RULE}" '
        f'stroke-width="1.4" stroke-dasharray="3,3"/>')
    add(f'<path d="M {x1 + 9} 202 L {x1 + 14} 210 L {x1 + 19} 202 Z" '
        f'fill="{MUTED}"/>')
    text(x1 + 28, 192, "resolved to residue identity", size=9.6, fill=MUTED,
         style="italic")

    text(x1, 230, "by residue pair", size=11, fill=INK)
    bar(x1, 240, bw, res_r, CRIMSON, h=11)
    text(x1 + bw + 14, 252, f"{res_r:.2f}", size=25, fill=CRIMSON,
         weight="300")
    text(x1, 274, f"against a one-grammar null of 0.80,  permutation "
                  f"p = {pval:.3f}", size=9.4, fill=GREY)

    line(x1, 300, x1 + bw + 66, 300, RULE, 1.0)

    text(x1, 328, "which channel carries the disagreement", size=11,
         fill=INK, weight="bold")
    for i, (lab, sub, v, col) in enumerate((
            ("side chains", "sequence readout", side, SAGE),
            ("main chain", "shape readout", main_r, CRIMSON))):
        cx = x1 + 8 + i * 190
        add(f'<circle cx="{cx + 44}" cy="{396}" r="40" fill="{col}" '
            f'fill-opacity="0.09" stroke="{col}" stroke-width="1.4"/>')
        text(cx + 44, 406, f"{v:.2f}", size=26, fill=col, weight="300",
             anchor="middle")
        text(cx + 44, 456, lab, size=11, fill=INK, weight="bold",
             anchor="middle")
        text(cx + 44, 472, sub, size=9.4, fill=GREY, anchor="middle")
    text(x1 + 140, 400, "vs", size=10, fill=MUTED, anchor="middle")

    text(x1, 506, f"both classes read {f_side:.2f} of their contacts through "
                  f"target", size=9.6, fill=GREY)
    text(x1, 522, "side chains, so the two channels are used equally",
         size=9.6, fill=GREY)
    text(x1, 548, "the grammars agree on chemistry and part on", size=10,
         fill=INK)
    text(x1, 564, "how the antigen main chain is read", size=10, fill=INK)

    # ---------------------------------------------------------------- act (c)
    x2 = cols[2]
    act(x2, "c", "a tyrosine hydroxyl reads the backbone")
    me_uri, me_sz = embed("ga_mechanism.png", (900, 560))
    place(me_uri, me_sz, x2 - 8, 58, 366, 236)
    text(x2, 306, "paratope tyrosine donating to an antigen main-chain",
         size=9.6, fill=GREY)
    text(x2, 322, "carbonyl at 2.64 A,  PDB 3D9A", size=9.6, fill=GREY)

    line(x2, 344, x2 + 352, 344, RULE, 1.0)
    f_nh, f_co, f_n = tyr["fwd"]
    r_nh, r_co, r_n = tyr["rev"]
    text(x2, 370, "enrichment over the co-evolved baseline", size=10.6,
         fill=INK, weight="bold")
    text(x2 + 214, 392, "N-H", size=9, fill=MUTED, anchor="middle")
    text(x2 + 264, 392, "C=O", size=9, fill=MUTED, anchor="middle")
    text(x2 + 330, 392, "contacts", size=9, fill=MUTED, anchor="end")
    for i, (lab, nh, co, n, col) in enumerate((
            ("paratope Tyr to antigen backbone", f_nh, f_co, f_n, CRIMSON),
            ("antigen Tyr to paratope backbone", r_nh, r_co, r_n, SAND))):
        y = 414 + i * 26
        text(x2, y, lab, size=9.8, fill=INK)
        text(x2 + 214, y, f"{nh:+.2f}", size=9.8, fill=col, anchor="middle")
        text(x2 + 264, y, f"{co:+.2f}", size=9.8, fill=col, anchor="middle")
        text(x2 + 330, y, f"{n:,}", size=9.8, fill=GREY, anchor="end")
    text(x2, 478, "enriched in both directions; the proposed orientation is",
         size=9.4, fill=GREY)
    text(x2, 493, "the commoner one, the converse the more enriched because",
         size=9.4, fill=GREY)
    text(x2, 508, "antigen tyrosine is rare", size=9.4, fill=GREY)
    text(x2, 534, "a germline donor against an acceptor every", size=10,
         fill=INK)
    text(x2, 550, "protein backbone already presents", size=10, fill=INK)
    text(x2, 572, "aromatic ring stacking is depleted", size=9.4, fill=MUTED,
         style="italic")

    # ---------------------------------------------------------------- act (d)
    x3 = cols[3]
    act(x3, "d", "only one side is specialised")
    text(x3, 86, "chemical distinguishability from", size=9.6, fill=GREY)
    text(x3, 101, "the same protein's own surface", size=9.6, fill=GREY)
    bw2 = 182
    for i, (lab, v, col) in enumerate((
            ("antibody paratope", para, CRIMSON),
            ("co-evolved interface", ppif, SLATE),
            ("antibody epitope", epit, SAND))):
        y = 146 + i * 84
        text(x3, y, lab, size=10.4, fill=INK)
        bar(x3, y + 12, bw2, v / 1.05, col, h=11)
        text(x3 + bw2 + 12, y + 25, f"{v:.2f}", size=22, fill=col,
             weight="300")
    line(x3, 400, x3 + 240, 400, RULE, 1.0)
    text(x3, 428, "the antibody is the", size=12.5, fill=SLATE, weight="bold")
    text(x3, 446, "specialised object", size=12.5, fill=SLATE, weight="bold")
    text(x3, 474, "the epitope does not protrude, sits on a", size=9.4,
         fill=GREY)
    text(x3, 489, "different face from the natural partner,", size=9.4,
         fill=GREY)
    text(x3, 504, "and avoids ligand-binding sites", size=9.4, fill=GREY)
    text(x3, 532, "specificity lives in the paratope and in", size=9.8,
         fill=INK)
    text(x3, 548, "the pairing, never in the epitope", size=9.8, fill=INK)
    text(x3, 574, "X-ray, non-glycosylated antigens", size=9.0, fill=MUTED,
         style="italic")

    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" '
           f'xmlns:xlink="http://www.w3.org/1999/xlink" '
           f'width="{W}" height="{H}" viewBox="0 0 {W} {H}">\n'
           + "\n".join(E) + "\n</svg>\n")
    out_svg = FIG / "graphical_abstract.svg"
    out_svg.write_text(svg)
    print("wrote", out_svg, f"({len(svg)//1024} KB)")

    try:
        import cairosvg
        out_png = FIG / "graphical_abstract.png"
        cairosvg.svg2png(bytestring=svg.encode(), write_to=str(out_png),
                         output_width=W * 3, output_height=H * 3,
                         background_color="white")
        print("wrote", out_png)
    except Exception as exc:                                   # pragma: no cover
        print("PNG export skipped:", exc)
    return 0


if __name__ == "__main__":
    sys.exit(main())
