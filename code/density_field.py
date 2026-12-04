from __future__ import annotations

import math

from spatial_grid import query_nearby


# ---------------------------------------------------------------------------
# Tunable defaults
# ---------------------------------------------------------------------------

# "Blobbiness" constant k in the per-atom Gaussian. Chosen so that a
# contribution is ~1e-7 (numerically negligible) by 3x the atom's own
# radius -- see default_cutoff_radius()'s DEFAULT_CUTOFF_FACTOR, which
# relies on this falloff being that sharp to stay correct.
DEFAULT_BLOBBINESS = 2.0

# Multiplier on the largest atom radius in a structure, used by
# default_cutoff_radius() to pick a single global search radius that is
# guaranteed to catch every atom's non-negligible contribution.
DEFAULT_CUTOFF_FACTOR = 3.0


# ---------------------------------------------------------------------------
# Per-atom contribution
# ---------------------------------------------------------------------------

def gaussian_contribution(x: float, y: float, z: float, atom,
                           blobbiness: float = DEFAULT_BLOBBINESS) -> float:
    """The classic "blobby surface" contribution of a single atom to an
    implicit molecular density field at (x, y, z):

        exp(-k * (|p - center|^2 / radius^2 - 1))

    This equals exactly 1 at the atom's van der Waals surface (distance
    == radius), exp(k) at its center, and decays smoothly outward --
    the formulation used in Blinn's blobby model and Grant & Pickup-
    style Gaussian molecular surfaces. An isosurface later extracted at
    value 1 approximates the union of atomic spheres.
    """
    dx = x - atom.x
    dy = y - atom.y
    dz = z - atom.z
    d2 = dx * dx + dy * dy + dz * dz
    r2 = atom.radius * atom.radius
    return math.exp(-blobbiness * (d2 / r2 - 1.0))


# ---------------------------------------------------------------------------
# Field evaluation
# ---------------------------------------------------------------------------

def default_cutoff_radius(atoms: list, factor: float = DEFAULT_CUTOFF_FACTOR) -> float:
    """Return a single global search radius, derived from the largest
    atom radius in `atoms`, that is safe to pass as `cutoff_radius` to
    evaluate_density() for *any* point and *any* atom in this list.

    Meant to be called once by the caller (e.g. before a marching-cubes
    sweep that will call evaluate_density() at many points), not per
    point -- it is an O(n) scan over `atoms`, which would defeat the
    purpose of the spatial grid if repeated per query.
    """
    return max(atom.radius for atom in atoms) * factor


def evaluate_density(grid, x: float, y: float, z: float, cutoff_radius: float,
                      mode: str = "sum",
                      blobbiness: float = DEFAULT_BLOBBINESS) -> float:
    """Evaluate the implicit molecular density field at (x, y, z).

    Only atoms within `cutoff_radius` of the point are considered (via
    spatial_grid.query_nearby), rather than scanning every atom in the
    structure -- correct because `cutoff_radius` is expected to be
    derived from the largest atom's radius (see default_cutoff_radius),
    which guarantees every atom's non-negligible contribution falls
    within range; no further per-atom cutoff check is needed.

    `mode`:
      "sum" (default) -- add every nearby atom's contribution, giving a
          smooth blended surface where atoms overlap.
      "max" -- take the largest single contribution, giving a sharp
          union of individual atomic spheres with no extra bulge at
          overlaps.

    Returns 0.0 if no atoms are within `cutoff_radius`.
    """
    if mode not in ("sum", "max"):
        raise ValueError(f"unknown mode {mode!r}")

    atoms = query_nearby(grid, x, y, z, cutoff_radius)
    if not atoms:
        return 0.0

    contributions = [gaussian_contribution(x, y, z, atom, blobbiness) for atom in atoms]
    return sum(contributions) if mode == "sum" else max(contributions)
