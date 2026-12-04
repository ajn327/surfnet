"""RunProject.py -- reproduce Laskowski (1995) SURFNET, Figure 3, end to end.

The claim tested: a simple pairwise sphere-generation program (SURFNET's
gap spheres) can map the cavities of a protein and locate where its
substrate binds -- here, the largest cleft it finds in endothiapepsin is
the one the H-189 inhibitor occupies, with the inhibitor's ends outside.

USAGE (from this folder, the one that contains code/, data/ and outputs/):

    python RunProject.py

No arguments are needed. Everything the run generates is written to
outputs/; nothing is written anywhere else. outputs/ may start empty (or
be emptied at any time) -- re-running this script regenerates every file.

WHAT IS RUN, IN ORDER
---------------------
Step 1.  code/demo_endothiapepsin.py   (about 1 minute)
         Reads data/3er5.pdb (endothiapepsin, chain E, with the H-189
         inhibitor, chain I). Removes waters and the inhibitor, then runs
         our from-scratch SURFNET pipeline on the protein alone:
             read_pdb.py       parse the PDB file, assign van der Waals radii
             spatial_grid.py   bin atoms into cubes for fast neighbor lookup
             gap_spheres.py    place a "gap sphere" between every atom pair
                               and shrink it until it touches no other atom
             clefts.py         merge overlapping gap spheres into clefts and
                               compute each cleft's volume
             density_field.py  Gaussian density used to build each cleft's
             marching_cubes.py   surface mesh (and so its volume)
             ply_export.py     write the cleft surfaces as .ply meshes
         It then measures how much of the (removed) inhibitor lies inside
         the largest cleft. Outputs: cleft_summary.csv,
         inhibitor_coverage.csv, largest_cleft_spheres.csv,
         results_summary.txt, clefts_ply/cleft_00.ply ... cleft_19.ply,
         view_in_pymol.pml.

Step 2.  code/plot_results.py           (a few seconds)
         Reads data/3er5.pdb and the CSV files from step 1 and draws
         outputs/figure_reproduction.png, the figure that demonstrates the
         reproduction: the inhibitor sits in the largest cleft, and only its
         middle is inside it while both ends poke out -- the paper's claim.

The scripts can also be run one at a time by hand, in the same order:
    python code/demo_endothiapepsin.py
    python code/plot_results.py

See readme.txt for a full description of every script and output.
"""
from __future__ import annotations

import os
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
CODE_DIR = os.path.join(ROOT, "code")
DATA_PDB = os.path.join(ROOT, "data", "3er5.pdb")
OUTPUT_DIR = os.path.join(ROOT, "outputs")

sys.path.insert(0, CODE_DIR)

import demo_endothiapepsin  # noqa: E402

try:
    import plot_results  # noqa: E402  (needs numpy + matplotlib)
except ModuleNotFoundError as exc:
    raise SystemExit(
        f"Missing Python package '{exc.name}'. Set up the environment first, e.g.:\n"
        "    python3 -m venv venv\n"
        "    source venv/bin/activate        (Windows: venv\\Scripts\\activate)\n"
        "    pip install -r requirements.txt\n"
        "    python RunProject.py\n"
        "or, with conda:  conda env create -f environment.yml && conda activate surfnet")


def main() -> None:
    if not os.path.exists(DATA_PDB):
        raise SystemExit(f"Input structure not found: {DATA_PDB}")
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    t0 = time.time()
    print("=" * 72)
    print("STEP 1/2  SURFNET cleft detection on 3ER5  (code/demo_endothiapepsin.py)")
    print("=" * 72)
    demo_endothiapepsin.main(DATA_PDB, OUTPUT_DIR)

    print()
    print("=" * 72)
    print("STEP 2/2  Reproduction figure  (code/plot_results.py)")
    print("=" * 72)
    plot_results.main(DATA_PDB, OUTPUT_DIR)

    print(f"\nDone in {time.time() - t0:.0f} s. All outputs are in {os.path.relpath(OUTPUT_DIR)}")


if __name__ == "__main__":
    main()
