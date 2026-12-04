from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional

from spatial_grid import build_spatial_grid, query_nearby
from marching_cubes import DEFAULT_VOXEL_SIZE, march_density_field, mesh_volume


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class Cleft:
    """A connected cluster of overlapping gap spheres -- SURFNET's own
    term for this -- together with the volume of their union."""
    spheres: list
    volume: float


@dataclass
class _SphereAtom:
    """Adapter so a GapSphere (center + radius) can be fed straight into
    spatial_grid/density_field/marching_cubes, all of which duck-type on
    .x/.y/.z/.coord/.radius (the same shape as read_pdb.Atom)."""
    x: float
    y: float
    z: float
    radius: float

    @property
    def coord(self) -> tuple:
        return (self.x, self.y, self.z)


def _as_pseudo_atom(sphere) -> _SphereAtom:
    x, y, z = sphere.center
    return _SphereAtom(x, y, z, sphere.radius)


# ---------------------------------------------------------------------------
# Union-find
# ---------------------------------------------------------------------------

class _UnionFind:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[ra] = rb


# ---------------------------------------------------------------------------
# Clustering
# ---------------------------------------------------------------------------

def find_clefts(gap_spheres: list) -> list:
    """Group gap spheres into connected clusters ("clefts"): two spheres
    are in the same cleft if they overlap (center distance <= sum of
    their radii), matching SURFNET's own description of merging
    overlapping gap spheres. Uses the spatial grid to avoid an O(n^2)
    scan over every pair of spheres, the same pattern find_gap_spheres()
    uses for atom pairs.

    Returns a list of clefts, each a list of GapSphere -- every input
    sphere appears in exactly one cleft.
    """
    if not gap_spheres:
        return []

    pseudo_atoms = [_as_pseudo_atom(s) for s in gap_spheres]
    grid = build_spatial_grid(pseudo_atoms)
    max_radius = max(pa.radius for pa in pseudo_atoms)
    index_by_id = {id(pa): i for i, pa in enumerate(pseudo_atoms)}

    uf = _UnionFind(len(gap_spheres))
    for i, pa in enumerate(pseudo_atoms):
        # Any sphere farther than this can't possibly overlap sphere i,
        # since no other sphere's radius exceeds max_radius.
        search_radius = pa.radius + max_radius
        for candidate in query_nearby(grid, pa.x, pa.y, pa.z, search_radius):
            j = index_by_id[id(candidate)]
            if j <= i:
                continue  # skip self and pairs already considered from j's side
            if math.dist(pa.coord, candidate.coord) <= pa.radius + candidate.radius:
                uf.union(i, j)

    clusters = {}
    for i, sphere in enumerate(gap_spheres):
        clusters.setdefault(uf.find(i), []).append(sphere)
    return list(clusters.values())


# ---------------------------------------------------------------------------
# Per-cleft volume
# ---------------------------------------------------------------------------

def cleft_mesh(cleft: list, voxel_size: float = DEFAULT_VOXEL_SIZE) -> list:
    """Triangle mesh of a cleft's sphere union, always via marching
    cubes (even for a single sphere) -- unlike cleft_volume()'s fast
    analytic path, this is for visualization/export, where actual
    geometry is the point, not just a number.

    Reuses the exact same atom-Gaussian machinery as
    marching_cubes.march_density_field(), treating each gap sphere as a
    pseudo-atom. Uses mode="max" rather than the "sum" default used for
    real atoms: "max" makes the isosurface trace exactly the union of
    the spheres (each one's own Gaussian equals 1 exactly at its own
    radius, so the max of several equals 1 exactly at the union's
    boundary); "sum" would let overlapping spheres' contributions add
    up and inflate the apparent volume beyond the true geometric union.
    """
    pseudo_atoms = [_as_pseudo_atom(s) for s in cleft]
    grid = build_spatial_grid(pseudo_atoms)
    return march_density_field(pseudo_atoms, grid, voxel_size=voxel_size, mode="max")


def cleft_volume(cleft: list, voxel_size: float = DEFAULT_VOXEL_SIZE) -> float:
    """Volume of the union of a cleft's gap spheres.

    A single isolated sphere is handled exactly via the analytic sphere
    volume formula -- most clefts in a typical structure are small or
    singleton, so this avoids paying for a full marching-cubes grid on
    every one of them. Multi-sphere clefts go through cleft_mesh().
    """
    if len(cleft) == 1:
        r = cleft[0].radius
        return (4.0 / 3.0) * math.pi * r ** 3

    return mesh_volume(cleft_mesh(cleft, voxel_size=voxel_size))


def find_clefts_with_volumes(gap_spheres: list, voxel_size: float = DEFAULT_VOXEL_SIZE) -> list:
    """Find clefts and compute each one's volume, returned largest first
    -- matching SURFNET's own documented behavior of ranking clefts by
    size."""
    clefts = find_clefts(gap_spheres)
    result = [Cleft(spheres=c, volume=cleft_volume(c, voxel_size=voxel_size)) for c in clefts]
    result.sort(key=lambda c: c.volume, reverse=True)
    return result
