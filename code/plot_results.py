"""Draw the figure that shows our SURFNET re-implementation reproduces
Laskowski (1995), Figure 3: in endothiapepsin (PDB 3ER5) the H-189
inhibitor "is sitting in the largest of the gaps", with "only the middle
part of the inhibitor ... located within the active site, its two ends
poking out into free space."

Reads the structure from data/ and the results written by
demo_endothiapepsin.py from outputs/, and writes
outputs/figure_reproduction.png with three panels:

  A  2-D projection of the protein backbone (grey), the gap spheres of the
     largest cleft (blue), and the inhibitor atoms (orange = inside the
     largest cleft, open circle = outside it). The analogue of Fig. 3.
  B  Volumes of the 20 largest clefts; cleft 0 (blue) dwarfs the rest.
  C  Fraction of each inhibitor residue's atoms inside the largest cleft,
     N- to C-terminus: high in the middle, low at both ends.

Run (from the project root):
    python3 code/plot_results.py [pdb_path] [output_dir]
Defaults: data/3er5.pdb and outputs/. Requires numpy and matplotlib.
"""
from __future__ import annotations

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")  # no display needed
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_pdb import parse_pdb, get_working_atoms  # noqa: E402

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INHIBITOR_CHAIN_ID = "I"

BLUE = "#257de0"      # largest cleft
ORANGE = "#f47230"    # inhibitor atoms inside the cleft
GREY = "#b8b8b8"      # protein / other clefts
INK = "#191919"
INK_2 = "#666666"


def _read_csv(path: str) -> list:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def _covered(points: np.ndarray, centers: np.ndarray, radii: np.ndarray) -> np.ndarray:
    d2 = ((points[:, None, :] - centers[None, :, :]) ** 2).sum(axis=2)
    return (d2 <= radii[None, :] ** 2).any(axis=1)


def main(pdb_path: str, output_dir: str) -> str:
    for name in ("cleft_summary.csv", "inhibitor_coverage.csv", "largest_cleft_spheres.csv"):
        if not os.path.exists(os.path.join(output_dir, name)):
            raise SystemExit(f"{name} not found in {output_dir}: run code/demo_endothiapepsin.py first.")

    clefts = _read_csv(os.path.join(output_dir, "cleft_summary.csv"))
    residues = _read_csv(os.path.join(output_dir, "inhibitor_coverage.csv"))
    sph = np.array([[float(r["x"]), float(r["y"]), float(r["z"]), float(r["radius"])]
                    for r in _read_csv(os.path.join(output_dir, "largest_cleft_spheres.csv"))])
    centers, radii = sph[:, :3], sph[:, 3]

    atoms = get_working_atoms(parse_pdb(pdb_path))
    ca = [a for a in atoms if a.chain_id != INHIBITOR_CHAIN_ID and a.name.strip() == "CA"]
    ca.sort(key=lambda a: (a.resseq, a.icode))
    ca_xyz = np.array([a.coord for a in ca])
    inh_xyz = np.array([a.coord for a in atoms if a.chain_id == INHIBITOR_CHAIN_ID])
    inside = _covered(inh_xyz, centers, radii)

    # Viewing plane: of the protein's three principal axes, keep the two
    # along which the inhibitor is most spread out, so the extended peptide
    # lies flat in the picture (as in the paper's figure) and both of its
    # ends are visible leaving the cleft.
    origin = ca_xyz.mean(axis=0)
    _, _, vt = np.linalg.svd(ca_xyz - origin, full_matrices=False)
    inh_spread = ((inh_xyz - origin) @ vt.T).std(axis=0)
    keep = np.argsort(inh_spread)[::-1][:2]
    proj = lambda p: (p - origin) @ vt[keep].T  # noqa: E731

    fig = plt.figure(figsize=(15, 5.4), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1])

    # ---- Panel A: structural view -------------------------------------------
    ax = fig.add_subplot(gs[0])
    p_ca = proj(ca_xyz)
    ax.plot(p_ca[:, 0], p_ca[:, 1], color=GREY, lw=1.0, zorder=1, label="Endothiapepsin backbone (Cα)")
    p_c = proj(centers)
    for (x, y), r in zip(p_c, radii):
        ax.add_patch(Circle((x, y), r, facecolor=BLUE, edgecolor="none", alpha=0.04, zorder=2))
    ax.scatter([], [], s=120, color=BLUE, alpha=0.5, label=f"Largest cleft ({len(radii)} gap spheres)")
    p_i = proj(inh_xyz)
    ax.scatter(p_i[inside, 0], p_i[inside, 1], s=22, color=ORANGE, edgecolor="white", lw=0.6,
               zorder=4, label=f"Inhibitor atom inside cleft ({inside.sum()})")
    ax.scatter(p_i[~inside, 0], p_i[~inside, 1], s=22, facecolor="white", edgecolor=INK, lw=1.0,
               zorder=4, label=f"Inhibitor atom outside cleft ({(~inside).sum()})")
    ax.set_aspect("equal")
    ax.set_xlabel("Projection axis 1 (Å)", color=INK_2)
    ax.set_ylabel("Projection axis 2 (Å)", color=INK_2)
    ax.set_title("A   3ER5: H-189 inhibitor sits in the largest gap", loc="left", color=INK)
    ax.legend(loc="lower left", fontsize=8, frameon=False)

    # ---- Panel B: cleft volumes -----------------------------------------------
    ax = fig.add_subplot(gs[1])
    top = clefts[:20]
    vols = [float(c["volume_A3"]) for c in top]
    colors = [BLUE] + [GREY] * (len(top) - 1)
    ax.bar(range(len(top)), vols, color=colors, width=0.8, edgecolor="white", linewidth=1)
    ax.annotate(f"{vols[0]:,.0f} Å³\ncontains {float(top[0]['contains_inhibitor_fraction']):.0%} of inhibitor atoms",
                (0, vols[0]), xytext=(2.0, vols[0] * 0.85), fontsize=9, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK_2, lw=0.8))
    if len(vols) > 1:
        ax.text(1, vols[1], f"{vols[1]:,.0f}", ha="center", va="bottom", fontsize=8, color=INK_2)
    ax.set_xticks(range(len(top)))
    ax.set_xticklabels([c["rank"] for c in top], fontsize=8, color=INK_2)
    ax.set_xlabel("Cleft rank (largest first)", color=INK_2)
    ax.set_ylabel("Cleft volume (Å³)", color=INK_2)
    ax.set_title(f"B   Top 20 of {len(clefts)} clefts by volume", loc="left", color=INK)

    # ---- Panel C: per-residue coverage ---------------------------------------
    ax = fig.add_subplot(gs[2])
    frac = [float(r["fraction_covered"]) for r in residues]
    labels = [f"{r['resname']}\n{r['resseq']}" for r in residues]
    ax.bar(range(len(frac)), frac, color=ORANGE, width=0.8, edgecolor="white", linewidth=1)
    for i, r in enumerate(residues):
        ax.text(i, frac[i] + 0.02, f"{r['atoms_covered']}/{r['atoms_total']}", ha="center",
                va="bottom", fontsize=7.5, color=INK_2)
    ax.set_xticks(range(len(frac)))
    ax.set_xticklabels(labels, fontsize=8, color=INK_2)
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Inhibitor residue (N- → C-terminus)", color=INK_2)
    ax.set_ylabel("Atoms inside largest cleft", color=INK_2)
    ax.set_title("C   Middle buried, both ends poke out", loc="left", color=INK)

    for a in fig.axes:
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            a.spines[side].set_color(GREY)
        a.tick_params(colors=INK_2)
    for a in fig.axes[1:]:
        a.yaxis.grid(True, color="#eeeeee", lw=0.8)
        a.set_axisbelow(True)

    fig.suptitle("Reproduction of Laskowski (1995) SURFNET, Fig. 3 — endothiapepsin (PDB 3ER5)",
                 color=INK, fontsize=13)
    out_path = os.path.join(output_dir, "figure_reproduction.png")
    fig.savefig(out_path, dpi=150, facecolor="white")
    plt.close(fig)
    rel = os.path.relpath(os.path.abspath(out_path), PROJECT_ROOT)
    print(f"Wrote {out_path if rel.startswith('..') else rel}")
    return out_path


if __name__ == "__main__":
    pdb = sys.argv[1] if len(sys.argv) > 1 else os.path.join(PROJECT_ROOT, "data", "3er5.pdb")
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(PROJECT_ROOT, "outputs")
    main(pdb, out_dir)
