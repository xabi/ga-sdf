#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = [
#     "numpy>=1.26",
#     "fast-simplification>=0.1.7",
# ]
# ///
"""
Fast Quadric Error Metric (QEM) mesh decimation for binary STL files produced by GaSdf.

Welds duplicate Marching Cubes vertices, runs Garland-Heckbert QEM edge collapse
(C++ fast-simplification), recomputes exact face normals, and writes a compact
binary STL.

Examples:
    uv run scripts/decimate.py output/compact_hx_schwartz_d_0p1_cutaway.stl --faces 200000
    uv run scripts/decimate.py output/regen_nozzle_0p25.stl --ratio 0.05 -o output/regen_nozzle_light.stl
"""

from __future__ import annotations

import argparse
import os
import struct
import time
import numpy as np
import fast_simplification


STL_DTYPE = np.dtype([
    ("normal", "<f4", (3,)),
    ("verts", "<f4", (3, 3)),
    ("attr", "<u2"),
])


def read_binary_stl(path: str) -> np.ndarray:
    """Read a binary STL into a (N, 3, 3) float32 array of triangle vertices."""
    with open(path, "rb") as f:
        header = f.read(80)
        if len(header) < 80:
            raise ValueError(f"Invalid STL (too short): {path}")
        (n_tris,) = struct.unpack("<I", f.read(4))
        expected_size = 84 + n_tris * 50
        actual_size = os.path.getsize(path)
        if actual_size != expected_size:
            raise ValueError(
                f"{path} does not look like a binary STL "
                f"(size={actual_size}, expected={expected_size} for {n_tris} tris)"
            )
        raw = np.fromfile(f, dtype=STL_DTYPE, count=n_tris)
    return np.ascontiguousarray(raw["verts"], dtype=np.float32)


def write_binary_stl(path: str, points: np.ndarray, faces: np.ndarray) -> None:
    """Write indexed (points, faces) to a compact IEEE-754 binary STL."""
    pts = np.asarray(points, dtype=np.float32)
    tri_idx = np.asarray(faces, dtype=np.int64)
    tri_verts = pts[tri_idx]  # (M, 3, 3)

    e1 = tri_verts[:, 1, :] - tri_verts[:, 0, :]
    e2 = tri_verts[:, 2, :] - tri_verts[:, 0, :]
    normals = np.cross(e1, e2)
    lens = np.linalg.norm(normals, axis=1, keepdims=True)
    np.divide(normals, np.where(lens > 1e-12, lens, 1.0), out=normals)

    out = np.empty(len(tri_idx), dtype=STL_DTYPE)
    out["normal"] = normals.astype(np.float32, copy=False)
    out["verts"] = tri_verts
    out["attr"] = 0

    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "wb") as f:
        hdr = bytearray(80)
        tag = b"GaSdf decimated binary STL"
        hdr[: len(tag)] = tag
        f.write(hdr)
        f.write(struct.pack("<I", len(tri_idx)))
        out.tofile(f)


def weld_vertices(tri_verts: np.ndarray, tol: float = 1e-5) -> tuple[np.ndarray, np.ndarray]:
    """Weld duplicate vertices (e.g. from block-sparse Marching Cubes) into (points, faces)."""
    flat = tri_verts.reshape(-1, 3)
    # Quantize to integer grid at tolerance `tol` for exact & fast welding across block halos
    q = np.rint(flat / tol).astype(np.int64)
    # View each 3x int64 row as an opaque 24-byte key for fast 1D np.unique
    keys = np.ascontiguousarray(q).view(np.dtype((np.void, q.dtype.itemsize * 3))).ravel()
    _, first_idx, inv = np.unique(keys, return_index=True, return_inverse=True)
    points = np.ascontiguousarray(flat[first_idx], dtype=np.float32)
    faces = np.ascontiguousarray(inv.reshape(-1, 3), dtype=np.int32)

    # Drop any degenerate triangles collapsed by welding
    valid = (faces[:, 0] != faces[:, 1]) & (faces[:, 1] != faces[:, 2]) & (faces[:, 2] != faces[:, 0])
    if not np.all(valid):
        faces = np.ascontiguousarray(faces[valid], dtype=np.int32)
    return points, faces


def decimate_stl(
    input_path: str,
    output_path: str,
    *,
    target_faces: int | None = None,
    ratio: float | None = None,
    aggressiveness: int = 7,
    weld_tol: float = 1e-4,
    verbose: bool = True,
) -> tuple[int, int]:
    t0 = time.perf_counter()
    tri_verts = read_binary_stl(input_path)
    n_in = len(tri_verts)
    in_mb = os.path.getsize(input_path) / (1024**2)

    t1 = time.perf_counter()
    points, faces = weld_vertices(tri_verts, tol=weld_tol)
    t2 = time.perf_counter()

    if target_faces is not None:
        if target_faces >= len(faces):
            reduction = 0.0
        else:
            reduction = 1.0 - (target_faces / len(faces))
    elif ratio is not None:
        if not (0.0 < ratio < 1.0):
            raise ValueError(f"--ratio must be in (0, 1), got {ratio}")
        reduction = 1.0 - ratio
    else:
        reduction = 0.90  # default: keep 10% of faces

    if reduction > 0.0:
        pts_out, faces_out = fast_simplification.simplify(
            points,
            faces,
            target_reduction=float(reduction),
            agg=int(aggressiveness),
            verbose=False,
        )
    else:
        pts_out, faces_out = points, faces

    t3 = time.perf_counter()
    write_binary_stl(output_path, pts_out, faces_out)
    t4 = time.perf_counter()

    out_mb = os.path.getsize(output_path) / (1024**2)
    if verbose:
        pct = 100.0 * len(faces_out) / max(n_in, 1)
        print(
            f"Decimate : {os.path.basename(input_path)} → {os.path.basename(output_path)}\n"
            f"  Faces  : {n_in:,} → {len(faces_out):,} ({pct:.1f}%)  [welded verts: {len(points):,} → {len(pts_out):,}]\n"
            f"  Size   : {in_mb:.1f} MB → {out_mb:.1f} MB ({in_mb / max(out_mb, 1e-6):.1f}× smaller)\n"
            f"  Timing : read={t1-t0:.2f}s  weld={t2-t1:.2f}s  qem={t3-t2:.2f}s  write={t4-t3:.2f}s  total={t4-t0:.2f}s"
        )
    return n_in, len(faces_out)


def main() -> None:
    ap = argparse.ArgumentParser(description="Fast QEM decimation for GaSdf binary STL files.")
    ap.add_argument("input", help="Input binary .stl file")
    ap.add_argument("-o", "--output", default=None, help="Output .stl path (default: <input>_decimated.stl)")
    grp = ap.add_mutually_exclusive_group()
    grp.add_argument("-f", "--faces", type=int, default=None, help="Target triangle count (e.g. 200000)")
    grp.add_argument("-r", "--ratio", type=float, default=None, help="Fraction of faces to KEEP in (0, 1) (e.g. 0.05)")
    ap.add_argument("--agg", type=int, default=7, help="QEM aggressiveness 1..10 (default: 7, lower=higher quality)")
    ap.add_argument("--tol", type=float, default=1e-4, help="Vertex weld tolerance in mm (default: 1e-4)")
    args = ap.parse_args()

    out_path = args.output
    if out_path is None:
        root, ext = os.path.splitext(args.input)
        out_path = f"{root}_decimated{ext or '.stl'}"

    decimate_stl(
        args.input,
        out_path,
        target_faces=args.faces,
        ratio=args.ratio,
        aggressiveness=args.agg,
        weld_tol=args.tol,
    )


if __name__ == "__main__":
    main()
