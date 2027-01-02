"""PyMOL renders for the graphical abstract.

Three images, each a structure that is actually in the analysis set, so the
artwork shows the corpus rather than a generic illustration:

  ga_antibody.png    3D9A, 1.20 A, Fab against lysozyme C. An antibody reading a
                     surface it has no evolutionary history with.
  ga_coevolved.png   1BRS, 2.00 A, barnase with barstar. The canonical
                     co-evolved pair, shown the same way for comparison.
  ga_mechanism.png   3D9A close-up, paratope Tyr H350 hydroxyl donating to the
                     lysozyme main-chain carbonyl at 2.64 A. This is the
                     orientation the paper proposes as the mechanism, paratope
                     tyrosine reading the antigen backbone, not the converse.

Backgrounds are transparent so the composition can place them on white.

Run:  AA_STUDY_ROOT="$PWD" pymol -cq code/pymol_graphical_abstract.py
Out:  figures/ga_antibody.png, ga_coevolved.png, ga_mechanism.png
"""
import os

from pymol import cmd

ROOT = os.environ.get("AA_STUDY_ROOT", os.getcwd())
FIG = os.path.join(ROOT, "figures")
CACHE = os.environ.get("AA_PDB_CACHE", os.path.join(ROOT, "pdb_antibody"))

CRIMSON = [0.620, 0.169, 0.169]
SLATE = [0.180, 0.361, 0.541]
SAGE = [0.290, 0.486, 0.349]
STONE = [0.812, 0.796, 0.776]
PALEBLUE = [0.600, 0.718, 0.827]


def base():
    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("specular", 0.15)
    cmd.set("ambient", 0.22)
    cmd.set("direct", 0.55)
    cmd.set("cartoon_sampling", 14)
    cmd.set("surface_quality", 1)
    cmd.set("transparency_mode", 2)
    for name, rgb in (("ga_crimson", CRIMSON), ("ga_slate", SLATE),
                      ("ga_sage", SAGE), ("ga_stone", STONE),
                      ("ga_paleblue", PALEBLUE)):
        cmd.set_color(name, rgb)


def load(pdb):
    local = os.path.join(CACHE, pdb + ".pdb")
    if os.path.exists(local):
        cmd.load(local, pdb)
    else:
        cmd.set("fetch_path", CACHE if os.path.isdir(CACHE) else ".")
        cmd.fetch(pdb, async_=0, type="pdb")
    cmd.remove("solvent or hydro")
    cmd.remove("not polymer")
    return cmd.count_atoms(pdb)


def complex_view(pdb, binder_sel, target_sel, binder_col, target_col, out,
                 width=1500, height=1500):
    """Binder as outlined cartoon, target as a pale surface it does not control."""
    base()
    n = load(pdb)
    print("  %s atoms %d" % (pdb, n))
    cmd.hide("everything")
    cmd.create("binder", binder_sel)
    cmd.create("target", target_sel)
    cmd.delete(pdb)

    cmd.show("cartoon", "binder")
    cmd.color(binder_col, "binder")
    cmd.show("surface", "target")
    cmd.color(target_col, "target")
    cmd.set("transparency", 0.12, "target")

    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_gain", 0.12)
    cmd.set("ray_trace_color", "grey30")
    cmd.orient("binder or target")
    # complete=1 guarantees the whole complex is inside the frame, so the two
    # overview panels come back at comparable scale instead of one being clipped
    cmd.zoom("binder or target", 4.0, complete=1)
    cmd.ray(width, height)
    path = os.path.join(FIG, out)
    cmd.png(path, dpi=300)
    print("  wrote", path)


def mechanism_view(out, width=1600, height=1000):
    """The paratope tyrosine hydroxyl reaching the antigen main chain."""
    base()
    load("3D9A")
    cmd.hide("everything")

    tyr = "chain H and resi 350"
    bb = "chain C and resi 700"
    env = "chain C and resi 695-705"

    # Opaque cartoons only. Transparent cartoon plus ray_trace_mode 0 produces
    # black interior faces in PyMOL, and the distant domains add nothing here,
    # so the view is cut back to the neighbourhood of the bond instead.
    # An explicit residue window rather than a distance shell: a plain "within"
    # selection also catches a loop that is close in space but visually detached,
    # which renders as a fragment floating in the corner of the panel.
    cmd.select("near", "chain C and resi 690-706")
    cmd.select("near", "near or (chain H and resi 344-356)")
    cmd.show("cartoon", "near and chain C")
    cmd.color("ga_stone", "near and chain C")
    cmd.show("cartoon", "near and chain H")
    cmd.color("ga_crimson", "near and chain H")
    cmd.set("two_sided_lighting", 1)
    cmd.set("ray_interior_color", "grey80")
    cmd.set("cartoon_transparency", 0.0)

    cmd.show("sticks", tyr + " and not name N+C+O")
    cmd.color("ga_crimson", tyr)
    cmd.show("sticks", env + " and name N+CA+C+O")
    cmd.color("ga_stone", env + " and name N+CA+C+O")
    cmd.color("red", env + " and name O")
    cmd.color("firebrick", tyr + " and name OH")
    # heavier than a normal figure: at graphical-abstract size the
    # tyrosine has to read as the subject of the panel
    cmd.set("stick_radius", 0.17)

    cmd.distance("hb", tyr + " and name OH", bb + " and name O")
    cmd.color("grey20", "hb")
    cmd.hide("labels", "hb")
    cmd.set("dash_gap", 0.22)
    cmd.set("dash_width", 4.0)
    cmd.set("dash_radius", 0.055)

    cmd.set("ray_trace_mode", 0)
    cmd.orient("near")
    # small buffer = tight crop; this frames the hydroxyl, the dashed
    # bond and the acceptor carbonyl, which is the whole point of the panel
    cmd.zoom(tyr + " or " + bb, 2.4)
    cmd.turn("y", -12)
    cmd.ray(width, height)
    path = os.path.join(FIG, out)
    cmd.png(path, dpi=300)
    print("  wrote", path)


if __name__ == "pymol" or __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    print("antibody-antigen 3D9A")
    complex_view("3D9A", "chain H+L", "chain C",
                 "ga_crimson", "ga_stone", "ga_antibody.png")
    print("co-evolved 1BRS")
    complex_view("1BRS", "chain A", "chain D",
                 "ga_slate", "ga_paleblue", "ga_coevolved.png")
    print("mechanism close-up")
    mechanism_view("ga_mechanism.png")
    print("done")
