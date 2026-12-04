"""End-to-end demonstration against Laskowski's 1995 SURFNET paper's own
flagship example: Figure 3, PDB 3ER5 (endothiapepsin, chain E, bound to
the H-189 inhibitor peptide, chain I), which the paper uses to show that
"the inhibitor is sitting in the largest of the gaps" SURFNET finds.

This reruns our from-scratch pipeline on the exact same structure and
checks that same claim quantitatively: is the inhibitor actually inside
the largest cleft our own gap-sphere/cleft-clustering code finds?

Run (from the project root, i.e. the folder holding code/, data/, outputs/):
    python3 code/demo_endothiapepsin.py [pdb_path] [output_dir]

Defaults: pdb_path = data/3er5.pdb, output_dir = outputs/

Writes to output_dir:
    cleft_summary.csv          one row per cleft (rank, n_spheres, volume)
    inhibitor_coverage.csv     per-residue coverage of the inhibitor
    largest_cleft_spheres.csv  center/radius of every gap sphere in cleft 0
    results_summary.txt        a copy of the console report
    clefts_ply/cleft_XX.ply    surface meshes of the top 20 clefts
    view_in_pymol.pml          PyMOL script loading the PDB + cleft meshes
"""
from __future__ import annotations

import csv
import os
import sys

from read_pdb import parse_pdb, get_working_atoms
from spatial_grid import build_spatial_grid
from gap_spheres import find_gap_spheres
from clefts import find_clefts_with_volumes
from ply_export import write_clefts

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDB_PATH = os.path.join(PROJECT_ROOT, "data", "3er5.pdb")
DEFAULT_OUTPUT_DIR = os.path.join(PROJECT_ROOT, "outputs")
# 3ER5 has two chains: E is the endothiapepsin enzyme itself, I is the
# full H-189 inhibitor peptide (PRO-HIS-PRO-PHE-HIS-STA-VAL-ILE-HIS-LYS --
# STA, statine, is just the one non-standard residue in it). Splitting by
# resname alone would leave the inhibitor's other 9 (standard-named)
# residues mixed into the "protein" atom set.
INHIBITOR_CHAIN_ID = "I"
TOP_N_CLEFTS = 20


def atom_is_covered(atom, cleft_spheres: list) -> bool:
    """Whether `atom`'s center lies within at least one gap sphere of
    `cleft_spheres`."""
    for sphere in cleft_spheres:
        dx = atom.x - sphere.center[0]
        dy = atom.y - sphere.center[1]
        dz = atom.z - sphere.center[2]
        if dx * dx + dy * dy + dz * dz <= sphere.radius ** 2:
            return True
    return False


def inhibitor_coverage_fraction(cleft_spheres: list, inhibitor_atoms: list) -> float:
    """Fraction of inhibitor atoms covered by `cleft_spheres` -- a direct,
    quantitative stand-in for the paper's claim that "the inhibitor is
    sitting in the largest of the gaps"."""
    if not inhibitor_atoms:
        return 0.0
    covered = sum(1 for a in inhibitor_atoms if atom_is_covered(a, cleft_spheres))
    return covered / len(inhibitor_atoms)


def _show(path: str) -> str:
    """Path as printed in the log: relative to the project folder when it is
    inside it (so logs don't depend on where the project lives), else as-is."""
    rel = os.path.relpath(os.path.abspath(path), PROJECT_ROOT)
    return path if rel.startswith("..") else rel


class _Tee:
    """Print to the console and also keep a copy for results_summary.txt."""
    def __init__(self):
        self.lines = []

    def __call__(self, msg: str = "") -> None:
        print(msg, flush=True)
        self.lines.append(msg)


def main(pdb_path: str, output_dir: str) -> float:
    log = _Tee()
    os.makedirs(output_dir, exist_ok=True)

    log(f"Parsing {_show(pdb_path)} ...")
    structure = parse_pdb(pdb_path)
    working = get_working_atoms(structure)  # waters dropped by default

    protein_atoms = [a for a in working if a.chain_id != INHIBITOR_CHAIN_ID]
    inhibitor_atoms = [a for a in working if a.chain_id == INHIBITOR_CHAIN_ID]
    # Residue order within chain I, to report per-residue coverage in the
    # same N-to-C order the paper's figure and caption describe.
    inhibitor_atoms.sort(key=lambda a: (a.resseq, a.icode))
    log(f"protein atoms: {len(protein_atoms)}, inhibitor (chain {INHIBITOR_CHAIN_ID}) atoms: {len(inhibitor_atoms)}")

    log("Building spatial grid over protein atoms only "
        "(inhibitor excluded, so its binding cavity shows up as empty space) ...")
    grid = build_spatial_grid(protein_atoms)

    log("Finding gap spheres ...")
    spheres = find_gap_spheres(grid, protein_atoms)
    log(f"  {len(spheres)} gap spheres found")

    log("Clustering into clefts ...")
    clefts = find_clefts_with_volumes(spheres, voxel_size=0.75)
    log(f"  {len(clefts)} clefts found")
    for i, c in enumerate(clefts[:TOP_N_CLEFTS]):
        log(f"    cleft {i:>2}: {len(c.spheres):>4} spheres, volume={c.volume:>8.1f} A^3")

    largest = clefts[0]
    coverage = inhibitor_coverage_fraction(largest.spheres, inhibitor_atoms)
    log(f"\nFraction of inhibitor atoms inside the LARGEST cleft's gap spheres: {coverage:.0%}")
    log("Laskowski 1995 (Figure 3 caption) reports: \"the inhibitor is sitting in the "
        "largest of the gaps ... only the middle part of the inhibitor is located "
        "within the active site, its two ends poking out into free space.\"")

    log("\nPer-residue coverage (N-terminus -> C-terminus), chain I (H-189 inhibitor):")
    by_residue: dict = {}
    for a in inhibitor_atoms:
        by_residue.setdefault((a.resseq, a.resname.strip()), []).append(a)
    residue_rows = []
    for (resseq, resname), atoms_in_res in sorted(by_residue.items()):
        covered = sum(1 for a in atoms_in_res if atom_is_covered(a, largest.spheres))
        residue_rows.append((resseq, resname, covered, len(atoms_in_res)))
        log(f"  {resseq:>2} {resname:<4} {covered}/{len(atoms_in_res)} atoms inside largest cleft")

    # --- machine-readable results, consumed by plot_results.py -------------
    with open(os.path.join(output_dir, "cleft_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "n_spheres", "volume_A3", "contains_inhibitor_fraction"])
        for i, c in enumerate(clefts):
            w.writerow([i, len(c.spheres), f"{c.volume:.2f}",
                        f"{inhibitor_coverage_fraction(c.spheres, inhibitor_atoms):.4f}"])

    with open(os.path.join(output_dir, "inhibitor_coverage.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["resseq", "resname", "atoms_covered", "atoms_total", "fraction_covered"])
        for resseq, resname, covered, total in residue_rows:
            w.writerow([resseq, resname, covered, total, f"{covered / total:.4f}"])

    with open(os.path.join(output_dir, "largest_cleft_spheres.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["x", "y", "z", "radius"])
        for sph in largest.spheres:
            w.writerow([f"{sph.center[0]:.3f}", f"{sph.center[1]:.3f}", f"{sph.center[2]:.3f}",
                        f"{sph.radius:.3f}"])

    ply_dir = os.path.join(output_dir, "clefts_ply")
    os.makedirs(ply_dir, exist_ok=True)
    paths = write_clefts(clefts[:TOP_N_CLEFTS], ply_dir, voxel_size=0.75)
    log(f"\nWrote the top {len(paths)} clefts (by volume) as PLY files to {_show(ply_dir)}")

    pml_path = os.path.join(output_dir, "view_in_pymol.pml")
    with open(pml_path, "w") as fh:
        fh.write(f"load {os.path.abspath(pdb_path)}, 3er5\n")
        fh.write("hide everything\nshow cartoon, chain E\nshow sticks, chain I\n")
        fh.write("color grey80, chain E\ncolor yellow, chain I and elem C\n")
        fh.write(f"load {os.path.abspath(paths[0])}, largest_cleft\n")
        fh.write("orient chain I\n")
    log(f"View in PyMOL with:  pymol {_show(pml_path)}")

    verdict = "PASS" if coverage > 0.5 else "FAIL"
    log(f"\n{verdict}: {coverage:.0%} of inhibitor atoms lie inside the largest cleft "
        f"(threshold for reproducing the paper's claim: >50%).")

    with open(os.path.join(output_dir, "results_summary.txt"), "w") as fh:
        fh.write("\n".join(log.lines) + "\n")

    if coverage <= 0.5:
        raise SystemExit(
            f"Expected most of the inhibitor to sit inside the largest cleft, matching the "
            f"paper's own claim, but only {coverage:.0%} of its atoms were covered.")
    return coverage


if __name__ == "__main__":
    pdb = sys.argv[1] if len(sys.argv) > 1 else PDB_PATH
    out_dir = sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUTPUT_DIR
    main(pdb, out_dir)
