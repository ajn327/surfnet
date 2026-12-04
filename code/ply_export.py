from __future__ import annotations

import os

from clefts import Cleft, DEFAULT_VOXEL_SIZE, cleft_mesh


def write_ply(triangles: list, path: str) -> None:
    """Write a triangle soup (each triangle a tuple of 3 (x, y, z)
    vertex positions, the format marching_cubes.march()/cleft_mesh()
    produce) to an ASCII PLY file, for viewing in an external tool like
    PyMOL alongside the original .pdb.

    Each triangle's 3 corners are written as 3 separate vertices with
    no shared-vertex deduplication across triangles -- simpler, and
    still a fully valid PLY file; any PLY reader handles a vertex list
    with duplicate positions without issue.
    """
    n_faces = len(triangles)
    n_vertices = n_faces * 3

    with open(path, "w") as fh:
        fh.write("ply\n")
        fh.write("format ascii 1.0\n")
        fh.write(f"element vertex {n_vertices}\n")
        fh.write("property float x\n")
        fh.write("property float y\n")
        fh.write("property float z\n")
        fh.write(f"element face {n_faces}\n")
        fh.write("property list uchar int vertex_indices\n")
        fh.write("end_header\n")

        for triangle in triangles:
            for vertex in triangle:
                fh.write(f"{vertex[0]:.6f} {vertex[1]:.6f} {vertex[2]:.6f}\n")

        for face_index in range(n_faces):
            base = face_index * 3
            fh.write(f"3 {base} {base + 1} {base + 2}\n")


def write_cleft_ply(cleft: list, path: str, voxel_size: float = DEFAULT_VOXEL_SIZE) -> None:
    """Build one cleft's mesh (clefts.cleft_mesh) and write it straight
    to a PLY file."""
    write_ply(cleft_mesh(cleft, voxel_size=voxel_size), path)


def write_clefts(clefts: list, output_dir: str, voxel_size: float = DEFAULT_VOXEL_SIZE,
                  name_prefix: str = "cleft") -> list:
    """Write each cleft to its own PLY file in `output_dir`, named
    "<name_prefix>_00.ply", "<name_prefix>_01.ply", ... in the given
    order (so passing the output of find_clefts_with_volumes() names
    the largest cleft first). Accepts either raw clefts (list of
    GapSphere) or Cleft objects. Returns the list of file paths
    written, in that same order.
    """
    os.makedirs(output_dir, exist_ok=True)
    width = max(2, len(str(max(0, len(clefts) - 1))))

    paths = []
    for i, cleft in enumerate(clefts):
        spheres = cleft.spheres if isinstance(cleft, Cleft) else cleft
        filename = f"{name_prefix}_{i:0{width}d}.ply"
        path = os.path.join(output_dir, filename)
        write_cleft_ply(spheres, path, voxel_size=voxel_size)
        paths.append(path)
    return paths
