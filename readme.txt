SURFNET REPRODUCTION -- Laskowski (1995), Figure 3 (endothiapepsin, PDB 3ER5)
============================================================================

Paper: R. A. Laskowski, "SURFNET: a program for visualizing molecular
surfaces, cavities, and intermolecular interactions", J. Mol. Graph. 13
(1995) 323-330.

The claim reproduced
--------------------
The paper's central claim is that a simple pairwise sphere-generation
procedure is enough to map the cavities of a protein, or of the space
between a protein and its substrate: place a probe sphere between every
pair of atoms, shrink it until it touches no other atom, and the spheres
that survive outline the protein's clefts, pockets and binding sites. No
knowledge of where the ligand binds, and no more elaborate surface
geometry, is needed.

Figure 3 of the paper is its showcase for this. It runs SURFNET on
endothiapepsin bound to the H-189 inhibitor (PDB 3ER5) and states that "the
inhibitor is sitting in the largest of the gaps" found in the protein, and
that "only the middle part of the inhibitor is located within the active
site, its two ends poking out into free space."

This project re-implements the SURFNET gap-sphere algorithm from scratch in
plain Python, runs it on the enzyme with the inhibitor removed, and tests
the claim quantitatively:
  1. the pairwise spheres alone map the protein's cavities: 6785 gap
     spheres merge into 110 distinct clefts, each with a volume and a 3-D
     surface;
  2. that map is meaningful: the largest cleft it finds is the one the
     inhibitor really occupies, even though the program never saw the
     inhibitor; and
  3. the map is detailed enough to match the inhibitor's shape: its middle
     residues are inside the cleft while its two ends are not.


FOLDER LAYOUT
-------------
  runProject.py      Runs the whole reproduction (see "QUICK START").
  readme.txt         This file.
  environment.yml    Conda environment file (Python 3.12 + requirements.txt).
  requirements.txt   Pinned Python packages: numpy 2.5.5, matplotlib 3.11.2.
  code/              All source code (described script by script below).
  data/3er5.pdb      Input: the 3ER5 crystal structure from the RCSB PDB.
                     Chain E = endothiapepsin, chain I = H-189 inhibitor.
  outputs/           Starts empty. Every file runProject.py generates goes
                     here, and nowhere else.
  3er5_clefts.blend  3er5 pdb file converted to .ply uploaded to blender along
                     with the top 20 largest clefts the surfnet program 
                     produced. The clefts are set to wireframe in the viewport 
                     and the h189 inhibitor is manually shaded teal for 
                     visibility. This file was used to produce screenshots for
                     the final presentation.



SETTING UP THE PYTHON ENVIRONMENT
---------------------------------
The SURFNET pipeline itself uses only the Python standard library. The
figure script needs numpy and matplotlib. Use either:

    conda env create -f environment.yml
    conda activate surfnet

or, with Python 3.12 (the version the project was tested with):

    python3 -m venv venv
    source venv/bin/activate          (Windows: venv\Scripts\activate)
    pip install -r requirements.txt

(On Ubuntu/Debian, "pip install" outside a virtual environment is refused
with an "externally-managed-environment" error, so use one of the two
options above rather than installing into the system Python.)

If the packages are missing, runProject.py stops immediately with a
message saying which one, and how to install it.


QUICK START
-----------
From this folder (the one containing code/, data/ and outputs/), type:

    python runProject.py

No arguments are needed. It takes about one minute and prints its progress.
It ends with the lines

    PASS: 63% of inhibitor atoms lie inside the largest cleft (threshold for
    reproducing the paper's claim: >50%).
    ...
    Wrote .../outputs/figure_reproduction.png
    Done in 50 s. All outputs are in .../outputs

To check that the run regenerates everything, delete the outputs and run it
again; the same files come back, with the same results:

    rm -rf outputs/*          (Windows: del /s /q outputs\*)
    python runProject.py

runProject.py runs two scripts, in this order:
    Step 1  code/demo_endothiapepsin.py   finds the clefts, writes the data
    Step 2  code/plot_results.py          draws the reproduction figure
They can also be run by hand, in the same order, from this folder:
    python code/demo_endothiapepsin.py
    python code/plot_results.py


THE SCRIPTS IN code/, ONE BY ONE
--------------------------------
There are two scripts you run (demo_endothiapepsin.py and plot_results.py)
and seven library modules that they import. The library modules have no
command-line behavior of their own; running them directly does nothing.

1) code/demo_endothiapepsin.py -- STEP 1: run SURFNET on 3ER5

   Command:
       python code/demo_endothiapepsin.py [pdb_path] [output_dir]
   Defaults: pdb_path = data/3er5.pdb, output_dir = outputs/
   Example (same as the defaults):
       python code/demo_endothiapepsin.py data/3er5.pdb outputs

   What it does:
     a. Reads data/3er5.pdb, drops waters, and splits the atoms into the
        protein (chain E, 2389 atoms) and the inhibitor (chain I, 91 atoms).
     b. Runs SURFNET on the protein ONLY, so the place where the inhibitor
        sat is empty space that the algorithm must find on its own.
     c. Places a gap sphere between every pair of nearby protein atoms
        and shrinks it until it touches no other atom (6785 spheres with
        radius 1-4 A survive).
     d. Merges overlapping spheres into clefts (110 clefts) and computes
        each cleft's volume from a marching-cubes surface; ranks clefts
        from largest to smallest.
     e. Puts the inhibitor back and counts how many of its atoms lie
        inside the gap spheres of the largest cleft, overall and per
        residue.

   Console output: the 20 largest clefts with their sphere counts and
   volumes, the inhibitor coverage (63%), a per-residue table, and a
   final PASS line. It prints FAIL and exits with an error if 50% or less
   of the inhibitor is inside the largest cleft.

   Files written to outputs/:
     results_summary.txt
         A copy of everything the script printed. The key result.
     cleft_summary.csv
         One row per cleft (110 rows), largest first. Columns:
           rank                         0 = largest cleft
           n_spheres                    gap spheres in the cleft
           volume_A3                    cleft volume in cubic Angstroms
           contains_inhibitor_fraction  fraction of the inhibitor's 91
                                        atoms inside this cleft
         Expect rank 0: 2462 spheres, ~3506 A^3, 0.63; the next largest
         cleft is only ~750 A^3 and contains none of the inhibitor. This
         is the "largest of the gaps" half of the paper's claim.
     inhibitor_coverage.csv
         One row per inhibitor residue, N- to C-terminus (PRO1 ... LYS10).
         Columns: resseq, resname, atoms_covered, atoms_total,
         fraction_covered (atoms inside the largest cleft). Expect
         residues 4-7 (PHE, HIS, STA, VAL) at 100%, and the ends low
         (PRO1 43%, HIS9 10%, LYS10 0%). This is the "middle inside, two
         ends poking out" half of the claim.
     largest_cleft_spheres.csv
         x, y, z (Angstroms, PDB coordinate frame) and radius of every
         gap sphere in the largest cleft. Used by plot_results.py.
     clefts_ply/cleft_00.ply ... cleft_19.ply
         Surface meshes (ASCII PLY triangle meshes) of the 20 largest
         clefts, cleft_00 being the largest, in the same coordinate frame
         as the PDB file. These are the equivalent of the paper's 3-D
         cleft surfaces and can be opened in PyMOL, Chimera, MeshLab or
         Blender on top of the structure.
     view_in_pymol.pml
         A PyMOL script that loads data/3er5.pdb (protein as cartoon,
         inhibitor as sticks) and cleft_00.ply. Open it with
             pymol outputs/view_in_pymol.pml
         to see the 3-D picture corresponding to the paper's Figure 3.

2) code/plot_results.py -- STEP 2: draw the reproduction figure

   Command (run after step 1):
       python code/plot_results.py [pdb_path] [output_dir]
   Defaults: data/3er5.pdb and outputs/.
   Reads data/3er5.pdb plus cleft_summary.csv, inhibitor_coverage.csv and
   largest_cleft_spheres.csv from outputs/. If those CSV files are not
   there it stops and says to run step 1 first.

   Console output: "Wrote .../outputs/figure_reproduction.png"

   File written: outputs/figure_reproduction.png, three panels:
     A  "H-189 inhibitor sits in the largest gap": the protein backbone
        (grey C-alpha trace) flattened onto a 2-D plane, the gap spheres of
        the largest cleft (blue), and the inhibitor atoms -- filled orange
        if inside the largest cleft, open black circles if outside. The
        orange atoms run along the middle of the blue cleft, and the open
        circles sit at both ends of the peptide, outside the protein.
        This is the 2-D analogue of the paper's Figure 3.
     B  "Top 20 of 110 clefts by volume": bar chart of cleft volumes.
        The largest cleft (blue, ~3506 A^3) is almost five times larger
        than the next one and is the only one holding the inhibitor.
     C  "Middle buried, both ends poke out": fraction of each inhibitor
        residue's atoms inside the largest cleft, N- to C-terminus, with
        the atom counts above each bar. Central residues PHE4-VAL7 are
        fully inside; the end residues are partly or entirely outside.
   Panels B and C together reproduce the two statements in the paper's
   Figure 3 caption.

3) code/read_pdb.py -- library: reading the structure
   Parses PDB-format files (ATOM/HETATM, MODEL, CRYST1, alternate
   locations), infers each atom's element, and gives it a Bondi van der
   Waals radius. get_working_atoms() returns the atoms used for the
   calculation: one model, one alternate location per atom, waters
   removed.

4) code/spatial_grid.py -- library: fast neighbor search
   Bins atoms (or gap spheres) into a grid of cubes so that "which atoms
   are within distance r of this point" only looks at nearby cubes,
   instead of every atom in the protein.

5) code/gap_spheres.py -- library: the SURFNET gap spheres
   The core of SURFNET. For each pair of atoms close enough to matter, it
   places a sphere midway between their surfaces, touching both; then
   shrinks it until it overlaps no other atom. Spheres smaller than 1 A
   are discarded and larger than 4 A are capped at 4 A.

6) code/clefts.py -- library: grouping spheres into clefts
   Merges overlapping gap spheres into connected groups ("clefts") with a
   union-find, computes each cleft's volume (exact for single spheres,
   marching-cubes surface for the rest), and sorts clefts largest first.

7) code/density_field.py -- library: Gaussian density
   Turns spheres into a smooth 3-D density field (one Gaussian per sphere),
   the field from which SURFNET draws its contour surfaces.

8) code/marching_cubes.py -- library: surfaces and volumes
   The marching-cubes algorithm: samples the density field on a 3-D grid,
   builds the triangle surface where it crosses the contour level, and
   computes the volume enclosed by that surface.

9) code/ply_export.py -- library: writing meshes
   Writes cleft surfaces to ASCII .ply files (the clefts_ply/ outputs).


HOW THE OUTPUTS REPRODUCE THE PAPER
-----------------------------------
The paper's claim is that pairwise gap spheres alone map a protein's
cavities, and its Figure 3 shows that map for endothiapepsin: a 3-D picture
of the clefts, with the largest one wrapped around the inhibitor. The cleft
meshes in outputs/clefts_ply/ are the map our pairwise-sphere program
produced, and they rebuild that picture in Blender.

Importing the clefts into Blender (version 4.0 or later):
  1. Run "python runProject.py" so outputs/clefts_ply/ exists.
  2. Open Blender. Optionally delete the default cube, camera and light
     (select them, press X).
  3. File > Import > Stanford PLY (.ply).
  4. Go to outputs/clefts_ply/, select all of cleft_00.ply ... cleft_19.ply
     (press A in the file browser, or shift-click), and leave every import
     option at its default (Scale 1.0, Forward Axis Y, Up Axis Z).
  5. Click "Import PLY". Each file becomes its own object, named
     cleft_00 ... cleft_19.

The imported clefts do not need to be moved, rotated or scaled. Every
vertex in the .ply files is written in the original Angstrom coordinates of
data/3er5.pdb, and Blender's default PLY import keeps those coordinates
as they are. So all 20 clefts land in their correct positions relative to 
each other, just as they sit in the protein. Because the protein is about 
50 A across and not centered on the origin, press Home (View > Frame All) 
in the 3-D viewport to bring them into view.

What to look for:
  - cleft_00 (the largest, 3506 A^3) is a long groove running through the
    middle of the group of clefts. This is the active-site cleft between
    the enzyme's two lobes, where the paper shows the inhibitor sitting.
  - cleft_01 ... cleft_19 are much smaller pockets spread around it
    (cleft_01 is only ~750 A^3). Colouring cleft_00 differently (Material
    Properties > New > Base Color) makes it stand out, as in the paper.
  - The groove is open at both ends. That is where the inhibitor's two
    ends "poke out into free space", as the paper describes.

The volumes, the inhibitor coverage and the per-residue breakdown that
back these observations up are in results_summary.txt,
cleft_summary.csv, inhibitor_coverage.csv and figure_reproduction.png
(see the script descriptions above).

Exact numbers can differ slightly from the paper's because the original
SURFNET's default parameters (sphere radius limits, grid spacing, contour
level) are not published; the ones used here are documented in the source
(gap_spheres.py, marching_cubes.py, density_field.py). The run is fully
deterministic: re-running gives identical numbers.
