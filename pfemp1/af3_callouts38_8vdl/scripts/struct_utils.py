#!/usr/bin/env python3
"""Pure-Python structure parsing, Horn quaternion Kabsch alignment, and spatial-grid distance helpers."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Iterable

Point3 = tuple[float, float, float]
Mat3 = tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]


def parse_cif_atoms(
    cif_path: Path | str,
    chains: set[str] | None = None,
) -> dict[str, dict[int, list[tuple[str, Point3, float]]]]:
    """Parse heavy ATOM/HETATM records from an mmCIF file into {chain: {resnum: [(atom_name, xyz, bfac), ...]}}."""
    text = Path(cif_path).read_text() if not isinstance(cif_path, str) or "\n" not in cif_path else cif_path
    return parse_cif_text(text, chains=chains)


def parse_cif_text(
    text: str,
    chains: set[str] | None = None,
) -> dict[str, dict[int, list[tuple[str, Point3, float]]]]:
    """Parse heavy ATOM records from mmCIF text."""
    cols: dict[str, int] = {}
    in_loop = False
    in_data = False
    out: dict[str, dict[int, list[tuple[str, Point3, float]]]] = {}

    for line in text.splitlines():
        if line.startswith("_atom_site."):
            if not in_loop:
                in_loop = True
                cols = {}
            cols[line.strip().split(".", 1)[1].split()[0]] = len(cols)
            continue
        if in_loop and not in_data:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            in_data = True
        if in_data:
            if line.startswith("#") or line.startswith("_") or line.startswith("loop_"):
                break
            f = line.split()
            if len(f) <= cols.get("Cartn_z", 0):
                continue
            if f[cols["group_PDB"]] != "ATOM":
                continue
            elem = f[cols["type_symbol"]] if "type_symbol" in cols else ""
            atom_name = f[cols["label_atom_id"]]
            if elem == "H" or (not elem and atom_name.startswith("H")):
                continue
            cid = f[cols["auth_asym_id"]] if "auth_asym_id" in cols else f[cols["label_asym_id"]]
            if chains is not None and cid not in chains:
                continue
            rid_s = f[cols["auth_seq_id"]] if "auth_seq_id" in cols else f[cols["label_seq_id"]]
            try:
                rid = int(rid_s)
            except ValueError:
                continue
            xyz = (float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]), float(f[cols["Cartn_z"]]))
            bfac = float(f[cols["B_iso_or_equiv"]]) if "B_iso_or_equiv" in cols else 0.0
            out.setdefault(cid, {}).setdefault(rid, []).append((atom_name, xyz, bfac))
    return out


def parse_pdb_text(
    text: str,
    chains: set[str] | None = None,
) -> dict[str, dict[int, list[tuple[str, Point3, float]]]]:
    """Parse heavy ATOM records from PDB text into {chain: {resnum: [(atom_name, xyz, bfac), ...]}}."""
    out: dict[str, dict[int, list[tuple[str, Point3, float]]]] = {}
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        cid = line[21]
        if chains is not None and cid not in chains:
            continue
        atom_name = line[12:16].strip()
        elem = line[76:78].strip() if len(line) >= 78 else ""
        if elem == "H" or (not elem and atom_name.startswith("H")):
            continue
        rid = int(line[22:26])
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        bfac = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 0.0
        out.setdefault(cid, {}).setdefault(rid, []).append((atom_name, xyz, bfac))
    return out


def parse_pdb_atoms(
    pdb_path: Path,
    chains: set[str] | None = None,
) -> dict[str, dict[int, list[tuple[str, Point3, float]]]]:
    """Parse heavy ATOM records from a PDB file."""
    return parse_pdb_text(pdb_path.read_text(), chains=chains)


def extract_ca_and_plddt(
    atoms_by_chain: dict[str, dict[int, list[tuple[str, Point3, float]]]],
    chain_id: str,
) -> tuple[dict[int, Point3], dict[int, float]]:
    """Return ({resnum: ca_xyz}, {resnum: ca_bfactor}) for one chain."""
    ca: dict[int, Point3] = {}
    plddt: dict[int, float] = {}
    for rid, alist in atoms_by_chain.get(chain_id, {}).items():
        for atom_name, xyz, bfac in alist:
            if atom_name == "CA":
                ca[rid] = xyz
                plddt[rid] = bfac
                break
    return ca, plddt


def extract_heavy_by_res(
    atoms_by_chain: dict[str, dict[int, list[tuple[str, Point3, float]]]],
    chain_id: str,
) -> dict[int, list[Point3]]:
    """Return {resnum: [xyz, ...]} of all heavy atoms in one chain."""
    return {
        rid: [xyz for _, xyz, _ in alist]
        for rid, alist in atoms_by_chain.get(chain_id, {}).items()
    }


def _jacobi_max_eigvec_4x4(a: list[list[float]]) -> list[float]:
    """Jacobi eigensolver for a 4x4 real symmetric matrix; returns eigenvector for largest eigenvalue."""
    m = [row[:] for row in a]
    v = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]

    for _ in range(80):
        # Find largest off-diagonal element
        p, q = 0, 1
        max_val = abs(m[0][1])
        for i in range(4):
            for j in range(i + 1, 4):
                val = abs(m[i][j])
                if val > max_val:
                    max_val = val
                    p, q = i, j
        if max_val < 1e-15:
            break

        app = m[p][p]
        aqq = m[q][q]
        apq = m[p][q]
        tau = (aqq - app) / (2.0 * apq)
        t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c

        m[p][p] = app - t * apq
        m[q][q] = aqq + t * apq
        m[p][q] = 0.0
        m[q][p] = 0.0

        for r in range(4):
            if r != p and r != q:
                mrp = m[r][p]
                mrq = m[r][q]
                m[r][p] = m[p][r] = c * mrp - s * mrq
                m[r][q] = m[q][r] = s * mrp + c * mrq

        for r in range(4):
            vrp = v[r][p]
            vrq = v[r][q]
            v[r][p] = c * vrp - s * vrq
            v[r][q] = s * vrp + c * vrq

    best_idx = max(range(4), key=lambda i: m[i][i])
    return [v[r][best_idx] for r in range(4)]


def kabsch_align(mobile: list[Point3], target: list[Point3]) -> tuple[Mat3, Point3, float]:
    """Compute proper rotation R and translation t minimizing sum ||R*m_i + t - t_i||^2."""
    n = len(mobile)
    if n == 0 or n != len(target):
        raise ValueError(f"kabsch_align requires equal non-empty lists, got {len(mobile)} and {len(target)}")

    mx = sum(p[0] for p in mobile) / n
    my = sum(p[1] for p in mobile) / n
    mz = sum(p[2] for p in mobile) / n
    tx = sum(p[0] for p in target) / n
    ty = sum(p[1] for p in target) / n
    tz = sum(p[2] for p in target) / n

    # Cross-covariance S = sum m'_i (t'_i)^T
    sxx = sxy = sxz = syx = syy = syz = szx = szy = szz = 0.0
    for (x1, y1, z1), (x2, y2, z2) in zip(mobile, target):
        ax, ay, az = x1 - mx, y1 - my, z1 - mz
        bx, by, bz = x2 - tx, y2 - ty, z2 - tz
        sxx += ax * bx
        sxy += ax * by
        sxz += ax * bz
        syx += ay * bx
        syy += ay * by
        syz += ay * bz
        szx += az * bx
        szy += az * by
        szz += az * bz

    # Horn's 4x4 symmetric matrix K for quaternion (qw, qx, qy, qz)
    k_mat = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    qw, qx, qy, qz = _jacobi_max_eigvec_4x4(k_mat)

    r_mat: Mat3 = (
        (1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - qz * qw), 2.0 * (qx * qz + qy * qw)),
        (2.0 * (qx * qy + qz * qw), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - qx * qw)),
        (2.0 * (qx * qz - qy * qw), 2.0 * (qy * qz + qx * qw), 1.0 - 2.0 * (qx * qx + qy * qy)),
    )

    rmx = r_mat[0][0] * mx + r_mat[0][1] * my + r_mat[0][2] * mz
    rmy = r_mat[1][0] * mx + r_mat[1][1] * my + r_mat[1][2] * mz
    rmz = r_mat[2][0] * mx + r_mat[2][1] * my + r_mat[2][2] * mz
    t_vec: Point3 = (tx - rmx, ty - rmy, tz - rmz)

    sq_err = 0.0
    for (x1, y1, z1), (x2, y2, z2) in zip(mobile, target):
        px = r_mat[0][0] * x1 + r_mat[0][1] * y1 + r_mat[0][2] * z1 + t_vec[0]
        py = r_mat[1][0] * x1 + r_mat[1][1] * y1 + r_mat[1][2] * z1 + t_vec[1]
        pz = r_mat[2][0] * x1 + r_mat[2][1] * y1 + r_mat[2][2] * z1 + t_vec[2]
        sq_err += (px - x2) ** 2 + (py - y2) ** 2 + (pz - z2) ** 2

    return r_mat, t_vec, math.sqrt(sq_err / n)


def apply_transform(pts: Iterable[Point3], r_mat: Mat3, t_vec: Point3) -> list[Point3]:
    """Apply rigid transformation (R, t) to a sequence of 3D points."""
    r0, r1, r2 = r_mat
    tx, ty, tz = t_vec
    return [
        (
            r0[0] * x + r0[1] * y + r0[2] * z + tx,
            r1[0] * x + r1[1] * y + r1[2] * z + ty,
            r2[0] * x + r2[1] * y + r2[2] * z + tz,
        )
        for (x, y, z) in pts
    ]


def ca_rmsd_paired(
    mobile_ca: dict[int, Point3],
    target_ca: dict[int, Point3],
    pairs: list[tuple[int, int]],
) -> tuple[Mat3, Point3, float, int]:
    """Superpose mobile_ca onto target_ca on paired residue numbers present in both."""
    usable = [(m_id, t_id) for m_id, t_id in pairs if m_id in mobile_ca and t_id in target_ca]
    if len(usable) < 3:
        raise ValueError(f"Too few paired CA atoms for superposition: {len(usable)}")
    m_pts = [mobile_ca[m_id] for m_id, _ in usable]
    t_pts = [target_ca[t_id] for _, t_id in usable]
    r_mat, t_vec, rmsd = kabsch_align(m_pts, t_pts)
    return r_mat, t_vec, rmsd, len(usable)


def direct_rmsd(pts_a: list[Point3], pts_b: list[Point3]) -> float:
    """Compute RMSD without superposition between two paired point lists."""
    if not pts_a or len(pts_a) != len(pts_b):
        raise ValueError("direct_rmsd requires equal non-empty lists")
    sq = sum((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 for a, b in zip(pts_a, pts_b))
    return math.sqrt(sq / len(pts_a))


class SpatialGrid:
    """Uniform 3D voxel hash for fast minimum-distance and cutoff queries."""

    def __init__(self, points: Iterable[Point3], cell_size: float = 4.5) -> None:
        self.cell_size = cell_size
        self.inv = 1.0 / cell_size
        self.cells: dict[tuple[int, int, int], list[Point3]] = {}
        self.points = list(points)
        for p in self.points:
            key = self._key(p)
            self.cells.setdefault(key, []).append(p)

    def _key(self, p: Point3) -> tuple[int, int, int]:
        return (
            math.floor(p[0] * self.inv),
            math.floor(p[1] * self.inv),
            math.floor(p[2] * self.inv),
        )

    def has_within(self, pt: Point3, cutoff: float) -> bool:
        """Return True if any indexed point is strictly within `cutoff` (< cutoff) of `pt`."""
        r = math.ceil(cutoff * self.inv)
        cx, cy, cz = self._key(pt)
        c2 = cutoff * cutoff
        x, y, z = pt
        for dx in range(-r, r + 1):
            for dy in range(-r, r + 1):
                for dz in range(-r, r + 1):
                    bucket = self.cells.get((cx + dx, cy + dy, cz + dz))
                    if not bucket:
                        continue
                    for px, py, pz in bucket:
                        if (x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2 < c2:
                            return True
        return False

    def min_dist_to_point(self, pt: Point3, max_search: float | None = None) -> float:
        """Exact minimum distance from `pt` to indexed points (falls back to scan if outside local shells)."""
        if not self.points:
            return float("nan")
        cx, cy, cz = self._key(pt)
        x, y, z = pt
        best2 = math.inf
        r = 1 if max_search is None else math.ceil(max_search * self.inv)
        for dx in range(-r, r + 1):
            for dy in range(-r, r + 1):
                for dz in range(-r, r + 1):
                    bucket = self.cells.get((cx + dx, cy + dy, cz + dz))
                    if not bucket:
                        continue
                    for px, py, pz in bucket:
                        d2 = (x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2
                        if d2 < best2:
                            best2 = d2
        if best2 <= (self.cell_size * self.cell_size if max_search is None else max_search * max_search):
            return math.sqrt(best2)
        if max_search is not None:
            return math.sqrt(best2) if best2 < math.inf else float("inf")
        # Full scan fallback when closest point is > 1 cell away
        for px, py, pz in self.points:
            d2 = (x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2
            if d2 < best2:
                best2 = d2
        return math.sqrt(best2)


def min_heavy_dist(pts_a: list[Point3], pts_b: list[Point3]) -> float:
    """Exact minimum Euclidean distance between two heavy-atom coordinate lists."""
    if not pts_a or not pts_b:
        return float("nan")
    best2 = math.inf
    for x1, y1, z1 in pts_a:
        for x2, y2, z2 in pts_b:
            d2 = (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2
            if d2 < best2:
                best2 = d2
    return math.sqrt(best2)


def median(vals: list[float]) -> float:
    """Return median of non-empty float list."""
    if not vals:
        return float("nan")
    s = sorted(vals)
    n = len(s)
    m = n // 2
    return s[m] if n % 2 == 1 else 0.5 * (s[m - 1] + s[m])


def mean(vals: list[float]) -> float:
    """Return arithmetic mean of non-empty float list."""
    return sum(vals) / len(vals) if vals else float("nan")


def stdev(vals: list[float]) -> float:
    """Return sample standard deviation (0.0 for n == 1)."""
    if not vals:
        return float("nan")
    if len(vals) == 1:
        return 0.0
    mu = mean(vals)
    return math.sqrt(sum((x - mu) ** 2 for x in vals) / (len(vals) - 1))


def _selftest() -> None:
    import random

    rng = random.Random(42)
    pts = [(rng.uniform(-20, 20), rng.uniform(-20, 20), rng.uniform(-20, 20)) for _ in range(30)]
    # Construct arbitrary proper rotation via axis-angle (1, 2, -1), angle 1.23 rad
    ax, ay, az = 1.0, 2.0, -1.0
    norm = math.sqrt(ax * ax + ay * ay + az * az)
    ux, uy, uz = ax / norm, ay / norm, az / norm
    theta = 1.23
    c, s = math.cos(theta), math.sin(theta)
    r_true: Mat3 = (
        (c + ux * ux * (1 - c), ux * uy * (1 - c) - uz * s, ux * uz * (1 - c) + uy * s),
        (uy * ux * (1 - c) + uz * s, c + uy * uy * (1 - c), uy * uz * (1 - c) - ux * s),
        (uz * ux * (1 - c) - uy * s, uz * uy * (1 - c) + ux * s, c + uz * uz * (1 - c)),
    )
    t_true: Point3 = (12.5, -7.25, 3.125)
    target = apply_transform(pts, r_true, t_true)

    r_est, t_est, rmsd = kabsch_align(pts, target)
    recovered = apply_transform(pts, r_est, t_est)
    max_err = max(math.dist(a, b) for a, b in zip(recovered, target))
    assert rmsd < 1e-12, f"Kabsch RMSD too large: {rmsd}"
    assert max_err < 1e-11, f"Max coordinate error too large: {max_err}"

    # Verify SpatialGrid against brute force
    grid = SpatialGrid(target, cell_size=4.5)
    for q in [(0.0, 0.0, 0.0), (15.0, -5.0, 2.0), target[0]]:
        d_grid = grid.min_dist_to_point(q)
        d_bf = min(math.dist(q, p) for p in target)
        assert abs(d_grid - d_bf) < 1e-12, f"SpatialGrid mismatch: {d_grid} vs {d_bf}"
        assert grid.has_within(q, 2.5) == (d_bf < 2.5)

    print(f"struct_utils selftest OK (Kabsch RMSD={rmsd:.2e}, max_coord_err={max_err:.2e})")


if __name__ == "__main__":
    _selftest()
