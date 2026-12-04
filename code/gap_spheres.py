from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional

from spatial_grid import SpatialGrid, query_nearby


# ---------------------------------------------------------------------------
# Tunable defaults
# ---------------------------------------------------------------------------

# Angstroms. No publicly documented default exists for the original
# SURFNET program; these match the min/max radius range used by other
# implementations of the same "gap sphere" technique (e.g. Schrodinger's
# cavity-detection tooling).
DEFAULT_MIN_RADIUS = 1.0
DEFAULT_MAX_RADIUS = 4.0


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class GapSphere:
    """A SURFNET-style "gap sphere": the largest sphere that fits in the
    gap between a pair of atoms (atom_a, atom_b) without overlapping the
    van der Waals surface of any other atom, clamped to
    [min_radius, max_radius]. `atom_a`/`atom_b` are the pair that
    originally defined the sphere's position -- if a third atom forced
    it to shrink, the sphere may no longer be exactly tangent to either
    one.
    """
    center: tuple
    radius: float
    atom_a: object
    atom_b: object


# ---------------------------------------------------------------------------
# Parameter defaults
# ---------------------------------------------------------------------------

def default_distance_cutoff(max_atom_radius: float, max_radius: float = DEFAULT_MAX_RADIUS) -> float:
    """A safe upper bound on atom-pair center distance worth considering
    for gap spheres: two atoms farther apart than this cannot produce a
    gap sphere within `max_radius`, so pairs beyond it are never useful
    candidates.

    Derived from the geometry rather than a published constant (none is
    publicly documented for the original SURFNET): the tangent-sphere
    radius is g0 = (d - r_a - r_b) / 2, so d = r_a + r_b + 2*g0; bounding
    both atom radii and g0 by `max_atom_radius`/`max_radius` gives this.
    """
    return 2 * max_radius + 2 * max_atom_radius


def max_atom_radius_in_grid(grid: SpatialGrid) -> float:
    """The largest atom radius present anywhere in `grid`. Needed to pick
    a safe neighbor-search radius when checking a trial gap sphere for
    intrusions -- see compute_gap_sphere()."""
    return max(atom.radius for cell in grid.cells.values() for atom in cell)


# ---------------------------------------------------------------------------
# Single-pair gap sphere
# ---------------------------------------------------------------------------

def compute_gap_sphere(atom_a, atom_b, grid: SpatialGrid, max_atom_radius: float,
                        min_radius: float = DEFAULT_MIN_RADIUS,
                        max_radius: float = DEFAULT_MAX_RADIUS) -> Optional[GapSphere]:
    """Compute the gap sphere for one atom pair, or None if no valid gap
    exists (the atoms already touch/overlap, the trial center falls
    inside another atom, or the shrunk radius is below min_radius).

    Procedure: start with the unique sphere tangent to both atom_a and
    atom_b, centered on the line between them (closed form -- "placed
    directly between the two atoms", per SURFNET's own description).
    Then, holding that center fixed, shrink the radius against every
    other atom found nearby via the spatial grid: a sphere already
    tangent to two atoms has no freedom left to recenter without losing
    tangency to one of them, so "shrunk until it no longer intersects
    any atom" (SURFNET's own phrasing) is implemented as a radius-only
    reduction at a fixed center. Finally clamp to max_radius (a very
    large gap is treated as open space at the molecular surface, not
    discarded) and discard if the result falls below min_radius.
    """
    d = math.dist(atom_a.coord, atom_b.coord)
    if d <= atom_a.radius + atom_b.radius:
        return None  # atoms already touch/overlap -- no gap here

    g0 = (d - atom_a.radius - atom_b.radius) / 2.0
    t = atom_a.radius + g0
    ax, ay, az = atom_a.coord
    bx, by, bz = atom_b.coord
    ux, uy, uz = (bx - ax) / d, (by - ay) / d, (bz - az) / d
    center = (ax + ux * t, ay + uy * t, az + uz * t)

    search_radius = g0 + max_atom_radius
    candidates = query_nearby(grid, center[0], center[1], center[2], search_radius)

    g = g0
    for atom_k in candidates:
        if atom_k is atom_a or atom_k is atom_b:
            continue
        g_k = math.dist(center, atom_k.coord) - atom_k.radius
        if g_k < g:
            g = g_k

    if g <= 0:
        return None  # the trial center already sits inside another atom

    if g > max_radius:
        g = max_radius  # clamp: treat as open space, not a discard

    if g < min_radius:
        return None  # gap too small to be meaningful

    return GapSphere(center=center, radius=g, atom_a=atom_a, atom_b=atom_b)


# ---------------------------------------------------------------------------
# Pair generation
# ---------------------------------------------------------------------------

def find_gap_spheres(grid: SpatialGrid, atoms_a: list, atoms_b: Optional[list] = None,
                      distance_cutoff: Optional[float] = None,
                      min_radius: float = DEFAULT_MIN_RADIUS,
                      max_radius: float = DEFAULT_MAX_RADIUS) -> list:
    """Find all gap spheres between pairs drawn from atoms_a and atoms_b.

    `grid` must be a SpatialGrid built over every atom that should be
    checked for intrusion -- typically the full working atom list for
    the structure -- since a gap sphere must avoid ALL atoms, not just
    the pair that generated it. `atoms_a`/`atoms_b` are typically
    (sub)lists of the atoms already in `grid`.

    `atoms_b=None` (default): internal-cavity mode, matching SURFNET's
        "Atom Set 2 left blank" behavior -- pairs are formed within
        atoms_a itself, self-pairs excluded, each unordered pair
        considered exactly once.
    `atoms_b=<list>`: interface mode, matching SURFNET's "Atom Set 1" /
        "Atom Set 2" -- pairs are formed one atom from atoms_a and one
        from atoms_b. If the two lists overlap, the same physical gap
        can be found twice (once per ordering) -- pass atoms_b=None
        instead if atoms_a and atoms_b are meant to be the same set.
    """
    if not atoms_a:
        raise ValueError("cannot find gap spheres: atoms_a is empty")

    internal_mode = atoms_b is None
    if internal_mode:
        atoms_b = atoms_a
    elif not atoms_b:
        return []  # no partners to pair with

    max_radius_in_grid = max_atom_radius_in_grid(grid)
    if distance_cutoff is None:
        distance_cutoff = default_distance_cutoff(max_radius_in_grid, max_radius)

    atoms_b_ids = {id(a) for a in atoms_b}
    index_in_a = {id(a): i for i, a in enumerate(atoms_a)} if internal_mode else {}

    spheres = []
    for i, atom_i in enumerate(atoms_a):
        x, y, z = atom_i.coord
        for candidate in query_nearby(grid, x, y, z, distance_cutoff):
            if id(candidate) not in atoms_b_ids or candidate is atom_i:
                continue
            if internal_mode and index_in_a[id(candidate)] <= i:
                continue  # each unordered pair considered exactly once
            sphere = compute_gap_sphere(atom_i, candidate, grid, max_radius_in_grid,
                                         min_radius=min_radius, max_radius=max_radius)
            if sphere is not None:
                spheres.append(sphere)
    return spheres
