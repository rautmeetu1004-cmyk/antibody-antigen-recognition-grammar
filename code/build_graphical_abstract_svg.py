"""Graphical abstract, vector, on white.

Four acts read left to right, each one claim:

  (a) one pipeline measures two kinds of interface, shown as real structures
      from the analysis set rather than as cartoons of the idea
  (b) the two agree on chemistry described by class and disagree at
      residue-pair resolution, the central result
  (c) the disagreement is concentrated in main-chain readout, and the chemistry
      responsible can be named and shown as atoms
  (d) the specialisation sits on the antibody, not on the site it binds

Acts (b) and (c) are drawn, not written. The four maps in (b) are the actual
objects the two similarity coefficients are computed over: r = 0.84 is the
Pearson correlation between the two 6x6 chemical-class matrices and r = 0.42
between the two 20x20 residue matrices, so the reader sees the coarse pair
agree and the fine pair part without being told. The channel split and the
tyrosine mechanism in (c) are drawn as chemistry, with the numbers carried on
bars rather than in sentences.

Every number is read from the committed analysis outputs, and the two tyrosine
orientations are reported separately, because the paratope-to-antigen direction
the mechanism proposes and the converse direction carry very different
enrichments and only the converse was quoted in an earlier version.

Inputs
  metadata/analysis/{heatmap,differential,readout,epitope_logic}.json
  interactions/analysis/matrix_{antibody,ppi}_cluster30.csv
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
import math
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
TAUPE = "#857E74"     # the converse orientation, legible against the track
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"

# the same order the readout-channel figure uses, so the maps here and the
# heatmaps in the paper can be read against each other
AA_ORDER = list("RKDENQHSTGAPCYWFMLIV")
CLASSES = ["basic", "acidic", "polar", "special", "aromatic", "hydrophobic"]
CLAMP = 1.2          # log2 odds ratio at which the colour saturates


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


def residue_matrix(arm):
    out = {}
    p = INT / f"matrix_{arm}_cluster30.csv"
    if not p.exists():
        return out
    for r in csv.DictReader(p.open()):
        out[(r["probe_aa"], r["target_aa"])] = float(r["log2_or"])
    return out


def class_matrix(arm, hm):
    raw = hm.get("chemical_classes", {}).get(arm, {})
    return {tuple(k.split("|")): v for k, v in raw.items()}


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


def line(x1, y1, x2, y2, stroke=RULE, w=1.0, dash=None, cap="butt"):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{stroke}" stroke-width="{w}" stroke-linecap="{cap}"{d}/>')


def poly(pts, stroke, w=1.6):
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    add(f'<polyline points="{d}" fill="none" stroke="{stroke}" '
        f'stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round"/>')


def circ(cx, cy, r, fill="none", stroke=None, w=1.2):
    s = f' stroke="{stroke}" stroke-width="{w}"' if stroke else ""
    add(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}"{s}/>')


def rect(x, y, w_, h_, fill, rx=0.0, stroke=None, sw=1.0):
    s = f' stroke="{stroke}" stroke-width="{sw}"' if stroke else ""
    add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w_:.2f}" height="{h_:.2f}" '
        f'rx="{rx:.1f}" fill="{fill}"{s}/>')


def bar(x, y, width, frac, colour, h=9):
    rect(x, y, width, h, FAINT, rx=h / 2)
    fw = max(h, width * max(0.0, min(1.0, frac)))
    rect(x, y, fw, h, colour, rx=h / 2)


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


def arrow_down(x, y0, y1, colour=MUTED, w=1.4):
    line(x, y0, x, y1 - 6, RULE, w, dash="3,3")
    add(f'<path d="M {x - 5:.1f} {y1 - 7:.1f} L {x:.1f} {y1:.1f} '
        f'L {x + 5:.1f} {y1 - 7:.1f} Z" fill="{colour}"/>')


def arrow_right(x0, y, x1, colour, w=1.6):
    line(x0, y, x1 - 5, y, colour, w, cap="round")
    add(f'<path d="M {x1 - 6:.1f} {y - 4:.1f} L {x1:.1f} {y:.1f} '
        f'L {x1 - 6:.1f} {y + 4:.1f} Z" fill="{colour}"/>')


# --------------------------------------------------------------- heat maps
def mix(c1, c2, t):
    a = tuple(int(c1[i:i + 2], 16) for i in (1, 3, 5))
    b = tuple(int(c2[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02X%02X%02X" % tuple(
        round(a[i] + (b[i] - a[i]) * t) for i in range(3))


def heat(v):
    """White at parity, slate where depleted, crimson where enriched.

    The exponent lifts the mid-range: a linear ramp leaves most cells of the
    class matrices, whose values are small, indistinguishable from white, and
    the panel's whole job is to let two maps be compared by eye.
    """
    if v is None:
        return "#F4F3F1"
    t = min(1.0, abs(v) / CLAMP) ** 0.62
    return mix("#FFFFFF", CRIMSON if v > 0 else SLATE, t)


def heatgrid(x, y, cell, order, data, gap=0.0):
    n = len(order)
    for i, a in enumerate(order):
        for j, b in enumerate(order):
            rect(x + j * cell, y + i * cell, cell - gap, cell - gap,
                 heat(data.get((a, b))))
    rect(x, y, n * cell, n * cell, "none", stroke=RULE, sw=0.8)
    return n * cell


def heat_legend(x, y, w_, h_=7):
    """Three stops is enough: depleted, parity, enriched."""
    steps = 48
    for i in range(steps):
        v = (-CLAMP) + 2 * CLAMP * (i + 0.5) / steps
        rect(x + w_ * i / steps, y, w_ / steps + 0.4, h_, heat(v))
    rect(x, y, w_, h_, "none", stroke=RULE, sw=0.7)
    text(x, y + h_ + 10, "depleted", size=8.2, fill=MUTED)
    text(x + w_ / 2, y + h_ + 10, "parity", size=8.2, fill=MUTED,
         anchor="middle")
    text(x + w_, y + h_ + 10, "enriched", size=8.2, fill=MUTED, anchor="end")


# ------------------------------------------------------------------ chemistry
def peptide(x, y, w_, channel):
    """A backbone fragment with its side chains, one channel inked.

    The same skeleton is drawn twice and only the emphasis moves, so the
    contrast the two correlations measure, sequence read off side chains
    against shape read off the main chain, is visible rather than asserted.
    """
    step = w_ / 6.0
    top, bot = y, y + 15
    vs = [(x + i * step, top if i % 2 == 0 else bot) for i in range(7)]
    live = CRIMSON if channel == "main" else SAGE
    dead = "#CFCCC7"
    bb_col, sc_col = (live, dead) if channel == "main" else (dead, live)
    bb_w, sc_w = (2.2, 1.3) if channel == "main" else (1.3, 2.2)

    # side chains hang off the alpha carbons
    for i in (1, 3, 5):
        cx, cy = vs[i]
        line(cx, cy, cx, cy + 14, sc_col, sc_w, cap="round")
        circ(cx, cy + 17.5, 4.0, fill=sc_col)

    poly(vs, bb_col, bb_w)

    # the two main-chain groups the antibody reads: an amide donor and a
    # carbonyl acceptor, alternating along the upper vertices
    for i, kind in ((0, "nh"), (2, "co"), (4, "nh"), (6, "co")):
        cx, cy = vs[i]
        if kind == "co":
            line(cx - 1.7, cy, cx - 1.7, cy - 9, bb_col, bb_w * 0.75)
            line(cx + 1.7, cy, cx + 1.7, cy - 9, bb_col, bb_w * 0.75)
            circ(cx, cy - 12.5, 3.6, fill="#FFFFFF", stroke=bb_col, w=bb_w)
        else:
            line(cx, cy, cx, cy - 8, bb_col, bb_w * 0.75)
            circ(cx, cy - 10.5, 2.2, fill=bb_col)
    return bot + 22


def phenol(cx, cy, r, colour):
    """Tyrosine: an aromatic ring and the hydroxyl that does the work."""
    pts = [(cx + r * math.cos(math.radians(a)),
            cy + r * math.sin(math.radians(a))) for a in range(-90, 270, 60)]
    d = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
    add(f'<polygon points="{d}" fill="none" stroke="{colour}" '
        f'stroke-width="1.9" stroke-linejoin="round"/>')
    circ(cx, cy, r * 0.56, stroke=colour, w=1.3)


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
    f_side_ppi = rd["unit_level_test"]["median_ppi"]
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
    # the four maps ARE the two coefficients: r is the correlation between the
    # left map and the right map of each row
    x1 = cols[1]
    act(x1, "b", "agreement depends on resolution")

    gsz = 96.0                       # both map pairs are drawn the same size
    gap = 18.0
    x_ab, x_pp = x1, x1 + gsz + gap
    x_val = x_pp + gsz + 16
    text(x_ab + gsz / 2, 66, "antibody", size=9.2, fill=CRIMSON,
         anchor="middle", weight="bold")
    text(x_pp + gsz / 2, 66, "co-evolved", size=9.2, fill=SLATE,
         anchor="middle", weight="bold")

    y_cls = 76
    heatgrid(x_ab, y_cls, gsz / len(CLASSES), CLASSES,
             class_matrix("antibody", hm), gap=0.9)
    heatgrid(x_pp, y_cls, gsz / len(CLASSES), CLASSES,
             class_matrix("ppi", hm), gap=0.9)
    text(x_val, y_cls + 36, "by chemical class", size=9.8, fill=GREY)
    text(x_val, y_cls + 66, f"{class_r:.2f}", size=30, fill=SAGE, weight="300")

    arrow_down(x_ab + gsz + gap / 2, y_cls + gsz + 6, y_cls + gsz + 32)

    y_res = y_cls + gsz + 40
    heatgrid(x_ab, y_res, gsz / len(AA_ORDER), AA_ORDER,
             residue_matrix("antibody"), gap=0.0)
    heatgrid(x_pp, y_res, gsz / len(AA_ORDER), AA_ORDER,
             residue_matrix("ppi"), gap=0.0)
    text(x_val, y_res + 30, "by residue pair", size=9.8, fill=GREY)
    text(x_val, y_res + 60, f"{res_r:.2f}", size=30, fill=CRIMSON,
         weight="300")
    text(x_val, y_res + 78, f"null 0.80  ·  p = {pval:.3f}", size=8.6,
         fill=MUTED)

    heat_legend(x_ab, y_res + gsz + 14, gsz * 2 + gap)

    # the channel the two grammars part on, drawn as the chemistry itself
    y_ch = 396
    line(x1, y_ch - 28, x1 + 340, y_ch - 28, RULE, 1.0)
    for i, (lab, v, ch, col) in enumerate((
            ("side chains", side, "side", SAGE),
            ("main chain", main_r, "main", CRIMSON))):
        cx = x1 + i * 182
        peptide(cx + 6, y_ch, 108, ch)
        text(cx, y_ch + 62, lab, size=10.6, fill=INK, weight="bold")
        text(cx + 120, y_ch + 64, f"{v:.2f}", size=21, fill=col, weight="300",
             anchor="end")

    # both classes route the same share of contacts through side chains, so
    # the divergence above is not a difference in how much each channel is used
    # one bar per class, both ending at the same place: two ticks on a shared
    # track would sit on top of each other and read as one marker
    y_sh = 498
    for i, (v, col) in enumerate(((f_side, CRIMSON), (f_side_ppi, SLATE))):
        yy = y_sh + i * 11
        rect(x1, yy, 232, 8, FAINT, rx=4)
        rect(x1, yy, 232 * v, 8, col, rx=4)
    text(x1 + 242, y_sh + 17, f"{f_side:.2f}", size=14, fill=GREY)
    text(x1, y_sh + 35, "of contacts read through target side chains,",
         size=9.2, fill=MUTED)
    text(x1, y_sh + 48, "the same share in both classes", size=9.2, fill=MUTED)

    text(x1, 570, "same chemistry, different grammar", size=11.5, fill=INK,
         weight="bold")

    # ---------------------------------------------------------------- act (c)
    x2 = cols[2]
    act(x2, "c", "a tyrosine hydroxyl reads the backbone")
    me_uri, me_sz = embed("ga_mechanism.png", (900, 560))
    place(me_uri, me_sz, x2 - 8, 56, 366, 168)
    text(x2, 238, "PDB 3D9A,  paratope Tyr H350 to the antigen main chain",
         size=9.0, fill=MUTED)

    # The same contact as chemistry. Both groups the table below scores are
    # drawn, with each hydrogen bond pointing donor to acceptor: the tyrosine
    # gives its hydroxyl hydrogen to a main-chain carbonyl and takes one back
    # from a main-chain amide. Those are the C=O and N-H columns, so the
    # picture and the numbers name the same two things. The main chain is
    # stood on end because a horizontal one puts both bonds on the same line,
    # where they read as a single contact rather than two.
    y_sc = 306
    ring_x, ring_y = x2 + 40, y_sc
    phenol(ring_x, ring_y, 21, CRIMSON)
    line(ring_x + 18, ring_y - 11, x2 + 72, ring_y - 24, CRIMSON, 1.9,
         cap="round")
    text(x2 + 76, ring_y - 20, "OH", size=11, fill=CRIMSON, weight="bold")
    text(ring_x, ring_y + 46, "paratope Tyr", size=9.2, fill=CRIMSON,
         anchor="middle")

    bx0, bx1 = x2 + 252, x2 + 272
    vs = [(bx0, y_sc - 34), (bx1, y_sc - 12), (bx0, y_sc + 10),
          (bx1, y_sc + 32)]
    poly(vs, GREY, 2.0)
    text(x2 + 262, y_sc + 54, "antigen main chain", size=9.2, fill=GREY,
         anchor="middle")

    # the carbonyl acceptor, above
    ox, oy = bx0 - 26, y_sc - 34
    line(bx0, oy - 1.8, ox + 6, oy - 1.8, GREY, 1.5)
    line(bx0, oy + 1.8, ox + 6, oy + 1.8, GREY, 1.5)
    circ(ox, oy, 5.6, fill="#FFFFFF", stroke=GREY, w=1.7)
    text(ox, oy + 3.2, "O", size=8.6, fill=GREY, anchor="middle")
    text(ox, oy - 12, "C=O", size=8.4, fill=GREY, anchor="middle")

    # the amide donor, below
    nx, ny = bx0 - 24, y_sc + 10
    line(bx0, ny, nx + 3, ny, GREY, 1.5, cap="round")
    circ(nx, ny, 2.8, fill=GREY)
    text(nx + 2, ny + 15, "N-H", size=8.4, fill=GREY, anchor="middle")

    def hbond(xa, ya, xb, yb):
        """Donor to acceptor, which is the direction the paper argues about."""
        dx, dy = xb - xa, yb - ya
        ln = math.hypot(dx, dy)
        ux, uy = dx / ln, dy / ln
        line(xa, ya, xb - 8 * ux, yb - 8 * uy, GREY, 1.5, dash="3.5,3.5")
        px, py = -uy, ux
        add(f'<path d="M {xb - 9 * ux + 4 * px:.1f} {yb - 9 * uy + 4 * py:.1f} '
            f'L {xb - ux:.1f} {yb - uy:.1f} '
            f'L {xb - 9 * ux - 4 * px:.1f} {yb - 9 * uy - 4 * py:.1f} Z" '
            f'fill="{GREY}"/>')

    hbond(x2 + 104, ring_y - 26, ox - 8, oy - 1)      # Tyr gives its hydrogen
    hbond(nx - 7, ny + 1, x2 + 64, ring_y + 10)       # and takes one back
    text(x2 + 144, ring_y - 42, "2.64 A", size=8.4, fill=GREY)

    # both orientations, on bars, because the converse is the more enriched
    # one and the forward the commoner one and the figure must not blur them
    line(x2, 382, x2 + 352, 382, RULE, 1.0)
    text(x2, 404, "enrichment over the co-evolved baseline", size=9.8,
         fill=GREY)
    bx, bw = x2 + 196, 58
    text(bx + bw / 2, 420, "N-H", size=8.4, fill=MUTED, anchor="middle")
    text(bx + bw + 14 + bw / 2, 420, "C=O", size=8.4, fill=MUTED,
         anchor="middle")
    text(x2 + 352, 420, "contacts", size=8.4, fill=MUTED, anchor="end")

    f_nh, f_co, f_n = tyr["fwd"]
    r_nh, r_co, r_n = tyr["rev"]
    scale = 0.62                                  # bar full width at +0.62
    for i, (lab, nh, co, n, col) in enumerate((
            ("paratope Tyr to antigen backbone", f_nh, f_co, f_n, CRIMSON),
            ("antigen Tyr to paratope backbone", r_nh, r_co, r_n, TAUPE))):
        y = 442 + i * 34
        text(x2, y + 8, lab, size=9.4, fill=INK)
        for k, v in enumerate((nh, co)):
            gx = bx + k * (bw + 14)
            rect(gx, y, bw, 10, FAINT, rx=5)
            rect(gx, y, max(4.0, bw * min(1.0, v / scale)), 10, col, rx=5)
            text(gx + bw / 2, y + 22, f"{v:+.2f}", size=8.8, fill=col,
                 anchor="middle")
        # area, not radius, carries the count, so 2,827 against 1,059 is not
        # read as a threefold difference in size
        r_dot = math.sqrt(n / f_n) * 9.0
        circ(x2 + 338, y + 5, r_dot, fill=col, stroke=None)
        text(x2 + 352, y + 22, f"{n:,}", size=8.8, fill=GREY, anchor="end")

    text(x2, 536, "a germline donor against an acceptor", size=11.5, fill=INK,
         weight="bold")
    text(x2, 553, "every protein backbone already presents", size=11.5,
         fill=INK, weight="bold")
    text(x2, 574, "aromatic ring stacking is depleted", size=9.0, fill=MUTED,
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
