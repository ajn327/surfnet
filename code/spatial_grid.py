from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional


# ---------------------------------------------------------------------------
# Tunable defaults
# ---------------------------------------------------------------------------

DEFAULT_CUBE_SIZE = 5.0   # Angstroms; matches the original design notes.
DEFAULT_MARGIN = 1e-6     # epsilon pad; see compute_padded_bounding_box()


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class SpatialGrid:
    """Uniform 3D spatial hash grid over a flat list of Atoms. Divides
    space into cubes of edge length `cube_size`; each occupied cube is a
    key in `cells` mapping to the list of atoms whose center falls
    inside it. A cube with no atoms is simply absent from `cells` -- no
    separate index/counter bookkeeping is needed, since a Python dict is
    already a hash table keyed by its (hashable) tuple keys.

    Every atom passed to build_spatial_grid() appears in exactly one
    cell (its cube of residence); sum(len(v) for v in cells.values())
    always equals the number of atoms the grid was built from.
    """
    cube_size: float
    origin: tuple               # (x0, y0, z0): padded min corner
    dims: tuple                 # (nx, ny, nz): cube counts per axis
    cells: dict = field(default_factory=dict)   # (i, j, k) -> list[Atom]

    @property
    def max_corner(self) -> tuple:
        """The padded max corner implied by origin + dims * cube_size."""
        x0, y0, z0 = self.origin
        nx, ny, nz = self.dims
        return (
            x0 + nx * self.cube_size,
            y0 + ny * self.cube_size,
            z0 + nz * self.cube_size,
        )

    @property
    def n_atoms(self) -> int:
        """Total number of atoms stored across all cells."""
        return sum(len(v) for v in self.cells.values())


# ---------------------------------------------------------------------------
# Bounding box
# ---------------------------------------------------------------------------

def compute_padded_bounding_box(
    atoms: list,
    padding: Optional[float] = None,
    margin: float = DEFAULT_MARGIN,
) -> tuple:
    """Return (min_corner, max_corner), each an (x, y, z) tuple, enclosing
    every atom's full sphere (center +/- radius), padded by a small extra
    margin to avoid floating-point edge cases where an atom sits exactly
    on what would otherwise be a cube boundary.

    `padding`: Angstroms added to every side beyond the raw center-only
        extent. Defaults to the largest per-atom radius in `atoms`, so the
        box always contains every atom's full van der Waals sphere --
        later steps (Gaussian field sampling) will probe points out there,
        not just at atom centers.

    `margin`: a tiny epsilon pad applied on top of `padding`. Without it,
        an atom sitting exactly on the padded max corner could compute a
        cube index one past the last valid cube.
    """
    if not atoms:
        raise ValueError("cannot compute a bounding box from an empty atom list")

    if padding is None:
        padding = max(a.radius for a in atoms)

    xs = [a.x for a in atoms]
    ys = [a.y for a in atoms]
    zs = [a.z for a in atoms]

    pad = padding + margin
    min_corner = (min(xs) - pad, min(ys) - pad, min(zs) - pad)
    max_corner = (max(xs) + pad, max(ys) + pad, max(zs) + pad)
    return min_corner, max_corner


# ---------------------------------------------------------------------------
# Grid construction
# ---------------------------------------------------------------------------

def cube_index_for_point(point: tuple, origin: tuple, cube_size: float) -> tuple:
    """Map a world-space (x, y, z) point to its integer (i, j, k) cube
    coordinate, using floor division on each axis -- i.e. a half-open
    [k*cube_size, (k+1)*cube_size) convention, so a point exactly on a
    boundary belongs to the upper cube. Performs no bounds checking: the
    returned index may be negative or fall outside an existing grid's
    `dims` (this is expected and safe -- callers look it up via
    `grid.cells.get(idx, [])`, which simply returns no atoms for an
    index that doesn't correspond to an occupied cube)."""
    x0, y0, z0 = origin
    x, y, z = point
    return (
        math.floor((x - x0) / cube_size),
        math.floor((y - y0) / cube_size),
        math.floor((z - z0) / cube_size),
    )


def build_spatial_grid(
    atoms: list,
    cube_size: float = DEFAULT_CUBE_SIZE,
    padding: Optional[float] = None,
    margin: float = DEFAULT_MARGIN,
) -> SpatialGrid:
    """Bucket a flat list of Atoms (as produced by get_working_atoms())
    into a uniform spatial hash grid, for near-constant-time neighbor
    queries via query_nearby().

    Raises ValueError if `atoms` is empty: there is no bounding box to
    build a grid over, and an empty/degenerate grid would silently mask
    an upstream problem (e.g. a filter in get_working_atoms() that
    dropped every atom) rather than surfacing it.
    """
    if not atoms:
        raise ValueError("cannot build a spatial grid from an empty atom list")

    min_corner, max_corner = compute_padded_bounding_box(
        atoms, padding=padding, margin=margin
    )
    extents = tuple(max_corner[a] - min_corner[a] for a in range(3))
    # max(1, ...) guards the degenerate case of a single atom / zero-extent
    # axis: ceil(0 / cube_size) would otherwise be 0, leaving no cube at
    # all for the atom to land in.
    dims = tuple(max(1, math.ceil(extents[a] / cube_size)) for a in range(3))

    grid = SpatialGrid(cube_size=cube_size, origin=min_corner, dims=dims, cells={})
    for atom in atoms:
        idx = cube_index_for_point(atom.coord, grid.origin, cube_size)
        grid.cells.setdefault(idx, []).append(atom)
    return grid


# ---------------------------------------------------------------------------
# Neighbor queries
# ---------------------------------------------------------------------------

def query_nearby(
    grid: SpatialGrid,
    x: float,
    y: float,
    z: float,
    radius: float,
    exact: bool = True,
) -> list:
    """Return every atom in `grid` within `radius` of (x, y, z).

    Algorithm: convert the query sphere's own axis-aligned bounding box
    -- (x,y,z) +/- radius on each axis -- into a range of candidate cube
    indices, clamp that range to the grid's `dims` (so a very large
    radius, or a query point far outside the structure, does not try to
    iterate an unbounded range of cubes that are guaranteed to be
    empty), then concatenate the atom lists of every candidate cube.

    Cube-range iteration naturally yields a *box* of candidates (every
    atom in the swept cubes), not just the atoms within the true query
    sphere -- a candidate near a box corner can be up to ~1.73x farther
    away than `radius`. By default (`exact=True`) this box is reduced to
    a true sphere by an exact squared-distance filter. Pass
    `exact=False` to skip that filter and get the faster, box-shaped
    superset instead -- only safe when the caller applies its own
    distance-based weighting/cutoff anyway (e.g. a Gaussian that already
    decays with distance).
    """
    lo = cube_index_for_point((x - radius, y - radius, z - radius), grid.origin, grid.cube_size)
    hi = cube_index_for_point((x + radius, y + radius, z + radius), grid.origin, grid.cube_size)

    lo = tuple(max(0, lo[a]) for a in range(3))
    hi = tuple(min(grid.dims[a] - 1, hi[a]) for a in range(3))
    # If the query lies entirely outside the grid on some axis, lo > hi
    # on that axis; range(lo, hi + 1) is then empty, so the loop below
    # naturally yields no candidates -- no special-case branch needed.

    candidates = []
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            for k in range(lo[2], hi[2] + 1):
                candidates.extend(grid.cells.get((i, j, k), []))

    if not exact:
        return candidates

    r2 = radius * radius
    return [a for a in candidates if (a.x - x) ** 2 + (a.y - y) ** 2 + (a.z - z) ** 2 <= r2]
