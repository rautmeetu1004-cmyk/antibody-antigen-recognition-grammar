"""add20 - descriptor correlation structure and importance spread for the separability model (3.8).

Grounds the manuscript's in-depth reading of the classifier: (a) how concentrated or distributed
the permutation-importance profile is, (b) how redundant the sixteen descriptors are among
themselves, and (c) the signed point-biserial direction of each descriptor against the class
label. Reads the same committed tables as add16 (corpus_manifest.csv, interface_geometry.csv,
interface_inventory.csv); writes metadata/analysis/classifier_correlation.json. Fully reproducible,
no structural corpus needed.
"""
from __future__ import annotations
import sys, json, pathlib
import numpy as np

CODE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(CODE))
from add16_classifier_baselines import load, INV, GEO

ROOT = CODE.parent
OUT = ROOT / "metadata/analysis/classifier_correlation.json"
NAMES = INV + GEO


def main():
    X, y, groups, extra = load()
    X = np.asarray(X, float); y = np.asarray(y)
    # point-biserial (Pearson with the 0/1 class; +1 = higher in PPI/co-evolved, -1 = higher in antibody)
    pb = {nm: float(np.corrcoef(X[:, j], y)[0, 1]) for j, nm in enumerate(NAMES)}
    # inter-descriptor correlation structure
    C = np.corrcoef(X.T)
    iu = np.triu_indices(len(NAMES), 1)
    offdiag = C[iu]
    pairs = sorted(
        ((NAMES[a], NAMES[b], float(C[a, b])) for a, b in zip(*iu)),
        key=lambda t: -abs(t[2]))
    out = {
        "n_interfaces": int(len(y)),
        "n_descriptors": len(NAMES),
        "point_biserial_vs_ppi_label": pb,
        "interdescriptor_mean_abs_r": round(float(np.mean(np.abs(offdiag))), 3),
        "interdescriptor_max_abs_r": round(float(np.max(np.abs(offdiag))), 3),
        "frac_pairs_abs_r_below_0.2": round(float(np.mean(np.abs(offdiag) < 0.2)), 3),
        "leading_pair_r": {"f_aromatic~f_apolar_apolar":
                           round(float(C[NAMES.index("f_aromatic"), NAMES.index("f_apolar_apolar")]), 3)},
        "strongest_correlated_pairs": [{"a": a, "b": b, "r": round(r, 3)} for a, b, r in pairs[:6]],
    }
    OUT.write_text(json.dumps(out, indent=1))
    print("wrote", OUT.name)
    print("mean|r|=%.3f  frac<0.2=%.0f%%  lead-pair r=%.2f" % (
        out["interdescriptor_mean_abs_r"], 100 * out["frac_pairs_abs_r_below_0.2"],
        out["leading_pair_r"]["f_aromatic~f_apolar_apolar"]))
    for nm, r in sorted(pb.items(), key=lambda t: -abs(t[1]))[:6]:
        print(f"  {nm:24s} r={r:+.3f}")


if __name__ == "__main__":
    main()
