#!/usr/bin/env python3
"""Build 21 unsolvated intermediate HB3VAR03 (1-719) PDB seeds between open and closed states.

Pure Python 3 standard library. Superposes open onto closed on the rigid CIDRalpha1.4 core
(503-647, 694-716 CA), applies rigid-body axis-angle SLERP to NTS-DBLalpha (1-467) and the
inter-domain linker (468-501) to preserve all internal disulfides, keeps the CIDRalpha1.4 core
(502-644, 695-719) fixed to open_aligned, and interpolates the flexible hinge/EB/EBS/C-loop
segment (645-694) with SHAKE-style CA bond/clash projection and exact local (N-CA-C) residue
frame reconstruction. Strips hydrogens so GROMACS pdb2gmx -ignh rebuilds clean protonation.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS_DIR))
import check_smd_geometry as csg  # noqa: E402

CORE_FIT_RES: list[int] = list(range(503, 648)) + list(range(694, 717))
EB_EBS_RES: list[int] = list(range(648, 679))
MORPH_RES: list[int] = list(range(645, 695))
DBL_RES: list[int] = list(range(1, 468))
LINKER_RES: list[int] = list(range(468, 502))
FIXED_CORE_RES: list[int] = list(range(502, 645)) + list(range(695, 720))

CANONICAL_DISULFIDES: tuple[tuple[int, int], ...] = (
    (72, 257),
    (93, 136),
    (109, 127),
    (182, 281),
    (310, 435),
    (324, 359),
    (333, 356),
    (340, 467),
    (363, 464),
    (470, 489),
    (474, 479),
    (526, 614),
    (542, 553),
    (596, 608),
    (605, 719),
    (612, 710),
)


Vec3 = tuple[float, float, float]
Mat3 = list[list[float]]


def _is_hydrogen(atom_name: str, element: str) -> bool:
    if element.upper() == "H":
        return True
    an = atom_name.strip()
    if an.startswith("H"):
        return True
    if len(an) >= 2 and an[0].isdigit() and an[1] == "H":
        return True
    return False


def load_heavy_pdb(pdb_path: Path, frame_idx: int = 0) -> dict[int, dict[str, object]]:
    """Return {resnum: {'resname': str, 'atoms': [(atom_name, elem, (x,y,z)), ...], 'map': {name: xyz}}} for frame_idx."""
    target_lines: list[str] = []
    cur_lines: list[str] = []
    model_idx = 0
    saw_model = False
    for line in pdb_path.read_text().splitlines():
        if line.startswith("MODEL"):
            saw_model = True
            cur_lines = []
        elif line.startswith("ENDMDL"):
            if model_idx == frame_idx:
                target_lines = cur_lines
                break
            model_idx += 1
            cur_lines = []
        elif line.startswith("ATOM"):
            cur_lines.append(line)
    if not saw_model:
        if frame_idx != 0:
            raise SystemExit(f"Requested frame {frame_idx}, but {pdb_path} is a single-model PDB")
        target_lines = cur_lines
    elif not target_lines:
        raise SystemExit(f"Frame index {frame_idx} out of range in {pdb_path} (found {model_idx} frames)")

    residues: dict[int, dict[str, object]] = {}
    for line in target_lines:
        an = line[12:16].strip()
        elem = line[76:78].strip() if len(line) >= 78 else ""
        if _is_hydrogen(an, elem):
            continue
        resname = line[17:20].strip()
        resnum = int(line[22:26])
        xyz: Vec3 = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if not elem:
            elem = "".join(ch for ch in an if ch.isalpha())[:1]
        entry = residues.setdefault(resnum, {"resname": resname, "atoms": [], "map": {}})
        entry["atoms"].append((an, elem, xyz))  # type: ignore[union-attr]
        entry["map"][an] = xyz  # type: ignore[index]
    if len(residues) != 719:
        raise SystemExit(f"Expected 719 residues in {pdb_path} frame {frame_idx}, found {len(residues)}")
    return residues


def _v_sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _v_add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _v_scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def _v_dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _v_cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _v_norm(a: Vec3) -> float:
    return math.sqrt(_v_dot(a, a))


def _v_unit(a: Vec3) -> Vec3:
    n = _v_norm(a)
    if n < 1e-12:
        return (1.0, 0.0, 0.0)
    return (a[0] / n, a[1] / n, a[2] / n)


def _dist(a: Vec3, b: Vec3) -> float:
    return _v_norm(_v_sub(a, b))


def _mat_mul(a: Mat3, b: Mat3) -> Mat3:
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _mat_t(a: Mat3) -> Mat3:
    return [[a[j][i] for j in range(3)] for i in range(3)]


def _mat_vec(a: Mat3, v: Vec3) -> Vec3:
    return (
        a[0][0] * v[0] + a[0][1] * v[1] + a[0][2] * v[2],
        a[1][0] * v[0] + a[1][1] * v[1] + a[1][2] * v[2],
        a[2][0] * v[0] + a[2][1] * v[1] + a[2][2] * v[2],
    )


def _apply_rt(pt: Vec3, rot: Mat3, cp: list[float] | Vec3, cq: list[float] | Vec3) -> Vec3:
    pc = (pt[0] - cp[0], pt[1] - cp[1], pt[2] - cp[2])
    pr = _mat_vec(rot, pc)
    return (pr[0] + cq[0], pr[1] + cq[1], pr[2] + cq[2])


def rot_to_axis_angle(rot: Mat3) -> tuple[Vec3, float]:
    tr = max(-1.0, min(1.0, (rot[0][0] + rot[1][1] + rot[2][2] - 1.0) / 2.0))
    ang = math.acos(tr)
    if ang < 1e-8:
        return (1.0, 0.0, 0.0), 0.0
    if abs(math.pi - ang) < 1e-4:
        # Handle near-180 deg rotation safely from diagonal
        xx = max(0.0, (rot[0][0] + 1.0) / 2.0)
        yy = max(0.0, (rot[1][1] + 1.0) / 2.0)
        zz = max(0.0, (rot[2][2] + 1.0) / 2.0)
        if xx >= yy and xx >= zz:
            ax = (math.sqrt(xx), rot[0][1] / (2.0 * math.sqrt(xx)), rot[0][2] / (2.0 * math.sqrt(xx)))
        elif yy >= zz:
            ax = (rot[0][1] / (2.0 * math.sqrt(yy)), math.sqrt(yy), rot[1][2] / (2.0 * math.sqrt(yy)))
        else:
            ax = (rot[0][2] / (2.0 * math.sqrt(zz)), rot[1][2] / (2.0 * math.sqrt(zz)), math.sqrt(zz))
        return _v_unit(ax), ang
    s = 2.0 * math.sin(ang)
    ax = ((rot[2][1] - rot[1][2]) / s, (rot[0][2] - rot[2][0]) / s, (rot[1][0] - rot[0][1]) / s)
    return _v_unit(ax), ang


def axis_angle_to_rot(ax: Vec3, ang: float) -> Mat3:
    ux, uy, uz = _v_unit(ax)
    c, s = math.cos(ang), math.sin(ang)
    t = 1.0 - c
    return [
        [c + ux * ux * t, ux * uy * t - uz * s, ux * uz * t + uy * s],
        [uy * ux * t + uz * s, c + uy * uy * t, uy * uz * t - ux * s],
        [uz * ux * t - uy * s, uz * uy * t + ux * s, c + uz * uz * t],
    ]


def slerp_rot(r_a: Mat3, r_b: Mat3, lam: float) -> Mat3:
    r_rel = _mat_mul(r_b, _mat_t(r_a))
    ax, ang = rot_to_axis_angle(r_rel)
    return _mat_mul(axis_angle_to_rot(ax, lam * ang), r_a)


def residue_frame(res_map: dict[str, Vec3]) -> Mat3:
    """Right-handed orthonormal frame whose columns are [e1, e2, e3] from (N, CA, C)."""
    n_xyz = res_map["N"]
    ca_xyz = res_map["CA"]
    c_xyz = res_map["C"]
    e1 = _v_unit(_v_sub(c_xyz, ca_xyz))
    v_n = _v_sub(n_xyz, ca_xyz)
    e3 = _v_unit(_v_cross(e1, v_n))
    e2 = _v_cross(e3, e1)
    return [
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ]


def _ca_com(ca: dict[int, Vec3], r_lo: int, r_hi: int) -> Vec3:
    n = r_hi - r_lo + 1
    return (
        sum(ca[r][0] for r in range(r_lo, r_hi + 1)) / n,
        sum(ca[r][1] for r in range(r_lo, r_hi + 1)) / n,
        sum(ca[r][2] for r in range(r_lo, r_hi + 1)) / n,
    )


def compute_metrics(
    frame_res: dict[int, dict[str, object]],
    open_ca: dict[int, Vec3],
    closed_ca: dict[int, Vec3],
) -> dict[str, float]:
    ca = {r: frame_res[r]["map"]["CA"] for r in range(1, 720)}  # type: ignore[index]

    d1 = _dist(_ca_com(ca, 659, 664), _ca_com(ca, 702, 709)) / 10.0
    d2 = _dist(_ca_com(ca, 665, 670), _ca_com(ca, 573, 580)) / 10.0
    d3 = _dist(_ca_com(ca, 652, 657), _ca_com(ca, 665, 670)) / 10.0
    d4 = _dist(_ca_com(ca, 652, 657), _ca_com(ca, 672, 677)) / 10.0
    s_epi = (d2 + d3) - (d1 + d4)

    da = _dist(_ca_com(ca, 655, 668), _ca_com(ca, 702, 709)) / 10.0
    db = _dist(_ca_com(ca, 655, 668), _ca_com(ca, 573, 580)) / 10.0
    xi_core = da - db
    d_dbl = _dist(_ca_com(ca, 320, 365), _ca_com(ca, 573, 580)) / 10.0

    # Rigid-core aligned RMSD of 648-678 to open and closed
    def core_rmsd(ref_ca: dict[int, Vec3]) -> float:
        rot, cp, cq = csg._kabsch_rotation(
            [ca[r] for r in CORE_FIT_RES],
            [ref_ca[r] for r in CORE_FIT_RES],
        )
        sq = 0.0
        for r in EB_EBS_RES:
            pr = _apply_rt(ca[r], rot, cp, cq)
            sq += _dist(pr, ref_ca[r]) ** 2
        return math.sqrt(sq / len(EB_EBS_RES))

    adj_dists = [_dist(ca[r], ca[r + 1]) for r in range(1, 719)]
    min_adj = min(adj_dists)
    max_adj = max(adj_dists)
    seam_467 = _dist(ca[467], ca[468])
    seam_501 = _dist(ca[501], ca[502])
    seam_644 = _dist(ca[644], ca[645])
    seam_694 = _dist(ca[694], ca[695])

    min_nl = 999.0
    for r1 in range(645, 695):
        p1 = ca[r1]
        for r2 in range(1, 720):
            if abs(r1 - r2) < 3:
                continue
            d = _dist(p1, ca[r2])
            if d < min_nl:
                min_nl = d

    min_dbl_eb = min(_dist(ca[r1], ca[r2]) for r1 in DBL_RES for r2 in EB_EBS_RES)

    n_ss_ok = 0
    for r1, r2 in CANONICAL_DISULFIDES:
        sg1 = frame_res[r1]["map"]["SG"]  # type: ignore[index]
        sg2 = frame_res[r2]["map"]["SG"]  # type: ignore[index]
        d_ss = _dist(sg1, sg2)
        if 1.85 <= d_ss <= 2.15:
            n_ss_ok += 1

    return {
        "s_epi_nm": s_epi,
        "xi_core_nm": xi_core,
        "d_dbl_ch1_nm": d_dbl,
        "rmsd_open_a": core_rmsd(open_ca),
        "rmsd_closed_a": core_rmsd(closed_ca),
        "min_adj_ca_a": min_adj,
        "max_adj_ca_a": max_adj,
        "seam_467_468_a": seam_467,
        "seam_501_502_a": seam_501,
        "seam_644_645_a": seam_644,
        "seam_694_695_a": seam_694,
        "min_nl_ca_a": min_nl,
        "min_dbl_eb_ca_a": min_dbl_eb,
        "n_disulfides_ok": n_ss_ok,
    }


def format_pdb_lines(frame_res: dict[int, dict[str, object]]) -> list[str]:
    lines: list[str] = []
    serial = 1
    for r in range(1, 720):
        entry = frame_res[r]
        resname = str(entry["resname"])
        for an, elem, (x, y, z) in entry["atoms"]:  # type: ignore[attr-defined]
            an_fmt = f"{an:<4s}" if len(an) == 4 else f" {an:<3s}"
            lines.append(
                f"ATOM  {serial:5d} {an_fmt} {resname:>3s} A{r:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}\n"
            )
            serial += 1
    lines.append("TER\n")
    return lines


def project_morph_cas(ca: dict[int, Vec3], n_iter: int = 60) -> None:
    """Gentle SHAKE-style CA projection strictly on cysteine-free seam windows and 645..694."""
    active_edges: list[int] = sorted(set(list(range(467, 470)) + list(range(497, 506)) + list(range(641, 698))))
    fixed_nodes = {467, 470, 497, 506, 641, 698}
    for _ in range(n_iter):
        # 1. Adjacent bond lengths across cysteine-free seam windows and flexible loop/helix span
        for r in active_edges:
            r2 = r + 1
            p1, p2 = ca[r], ca[r2]
            dv = _v_sub(p2, p1)
            d = _v_norm(dv)
            if d < 1e-6:
                dv = (1.0, 0.0, 0.0)
                d = 1.0
            target = None
            if d < 3.65:
                target = 3.72
            elif d > 3.95:
                target = 3.88
            if target is None:
                continue
            corr = _v_scale(dv, (target - d) / d)
            fix1 = r in fixed_nodes
            fix2 = r2 in fixed_nodes
            if not fix1 and not fix2:
                ca[r] = _v_sub(p1, _v_scale(corr, 0.5))
                ca[r2] = _v_add(p2, _v_scale(corr, 0.5))
            elif fix1 and not fix2:
                ca[r2] = _v_add(p2, corr)
            elif not fix1 and fix2:
                ca[r] = _v_sub(p1, corr)

        # 2. Non-local CA-CA repulsion for 645..694 against all 1..719 (|i-j| >= 3)
        for r1 in MORPH_RES:
            p1 = ca[r1]
            for r2 in range(1, 720):
                if abs(r1 - r2) < 3:
                    continue
                if r2 in MORPH_RES and r2 < r1:
                    continue
                p2 = ca[r2]
                dv = _v_sub(p2, p1)
                d2 = _v_dot(dv, dv)
                if d2 < 3.60 * 3.60:
                    d = math.sqrt(d2) if d2 > 1e-12 else 1.0
                    u = _v_scale(dv, 1.0 / d) if d2 > 1e-12 else (1.0, 0.0, 0.0)
                    push = 3.65 - d
                    if r2 in MORPH_RES:
                        ca[r1] = _v_sub(ca[r1], _v_scale(u, 0.5 * push))
                        ca[r2] = _v_add(ca[r2], _v_scale(u, 0.5 * push))
                    else:
                        ca[r1] = _v_sub(ca[r1], _v_scale(u, push))


def enforce_disulfides(frame_res: dict[int, dict[str, object]]) -> float:
    """Symmetrically nudge any canonical disulfide SG-SG pair outside [1.95, 2.10] A to 2.03 A."""
    max_nudge = 0.0
    for r1, r2 in CANONICAL_DISULFIDES:
        sg1: Vec3 = frame_res[r1]["map"]["SG"]  # type: ignore[index]
        sg2: Vec3 = frame_res[r2]["map"]["SG"]  # type: ignore[index]
        dv = _v_sub(sg2, sg1)
        d = _v_norm(dv)
        if 1.95 <= d <= 2.10:
            continue
        adj = abs(2.03 - d)
        if adj > max_nudge:
            max_nudge = adj
        u = _v_scale(dv, 1.0 / d) if d > 1e-8 else (1.0, 0.0, 0.0)
        shift = 0.5 * (2.03 - d)
        new_sg1 = _v_sub(sg1, _v_scale(u, shift))
        new_sg2 = _v_add(sg2, _v_scale(u, shift))
        for r, new_sg in ((r1, new_sg1), (r2, new_sg2)):
            frame_res[r]["map"]["SG"] = new_sg  # type: ignore[index]
            atoms_list = frame_res[r]["atoms"]  # type: ignore[assignment]
            frame_res[r]["atoms"] = [
                (an, el, new_sg if an == "SG" else xyz)
                for an, el, xyz in atoms_list  # type: ignore[attr-defined]
            ]
    return max_nudge


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--open_pdb", type=Path, required=True)
    ap.add_argument("--closed_pdb", type=Path, required=True)
    ap.add_argument("--open_frame", type=int, default=0, help="0-indexed frame to read from --open_pdb")
    ap.add_argument("--closed_frame", type=int, default=0, help="0-indexed frame to read from --closed_pdb")
    ap.add_argument("--n_windows", type=int, default=21)
    ap.add_argument("--only_window", type=str, default=None, help="If set (e.g. w11), write only that single seed PDB")
    ap.add_argument("--out_dir", type=Path, required=True)
    args = ap.parse_args()

    op_raw = load_heavy_pdb(args.open_pdb, frame_idx=args.open_frame)
    cl = load_heavy_pdb(args.closed_pdb, frame_idx=args.closed_frame)

    # Superpose open onto closed using rigid CIDRalpha1.4 core CAs
    rot0, cp0, cq0 = csg._kabsch_rotation(
        [op_raw[r]["map"]["CA"] for r in CORE_FIT_RES],  # type: ignore[index]
        [cl[r]["map"]["CA"] for r in CORE_FIT_RES],  # type: ignore[index]
    )
    op: dict[int, dict[str, object]] = {}
    for r in range(1, 720):
        atoms_new = [(an, el, _apply_rt(xyz, rot0, cp0, cq0)) for an, el, xyz in op_raw[r]["atoms"]]  # type: ignore[attr-defined]
        op[r] = {
            "resname": op_raw[r]["resname"],
            "atoms": atoms_new,
            "map": {an: xyz for an, _, xyz in atoms_new},
        }

    def block_xform(rng: list[int]) -> tuple[Vec3, float, list[float], list[float]]:
        rm, cp, cq = csg._kabsch_rotation(
            [op[r]["map"]["CA"] for r in rng],  # type: ignore[index]
            [cl[r]["map"]["CA"] for r in rng],  # type: ignore[index]
        )
        ax, ang = rot_to_axis_angle(rm)
        return ax, ang, cp, cq

    def slerp_pt(pt: Vec3, info: tuple[Vec3, float, list[float], list[float]], lam: float) -> Vec3:
        ax, ang, cp, cq = info
        rl = axis_angle_to_rot(ax, lam * ang)
        cm = [cp[i] + lam * (cq[i] - cp[i]) for i in range(3)]
        return _apply_rt(pt, rl, cp, cm)

    xf_dbl = block_xform(DBL_RES)
    xf_lnk = block_xform(LINKER_RES)
    xf_eb = block_xform(list(range(648, 662)))
    xf_ebs = block_xform(list(range(664, 679)))

    # Precompute local residue rotations for all 1..719
    res_rot_op = {r: residue_frame(op[r]["map"]) for r in range(1, 720)}  # type: ignore[arg-type]
    res_rot_cl = {r: residue_frame(cl[r]["map"]) for r in range(1, 720)}  # type: ignore[arg-type]

    op_ca = {r: op[r]["map"]["CA"] for r in range(1, 720)}  # type: ignore[index]
    cl_ca = {r: cl[r]["map"]["CA"] for r in range(1, 720)}  # type: ignore[index]

    def _block_local_interp(r: int, info: tuple[Vec3, float, list[float], list[float]], lam: float) -> Vec3:
        ax, ang, cp, cq = info
        r_full = axis_angle_to_rot(ax, ang)
        rt_full = _mat_t(r_full)
        p_op_loc = _v_sub(op_ca[r], tuple(cp))  # type: ignore[arg-type]
        p_cl_loc = _mat_vec(rt_full, _v_sub(cl_ca[r], tuple(cq)))  # type: ignore[arg-type]
        p_loc = tuple((1.0 - lam) * p_op_loc[i] + lam * p_cl_loc[i] for i in range(3))
        rl = axis_angle_to_rot(ax, lam * ang)
        cm = tuple(cp[i] + lam * (cq[i] - cp[i]) for i in range(3))
        return _v_add(_mat_vec(rl, p_loc), cm)

    def _slerp_inv_pt(pt: Vec3, info: tuple[Vec3, float, list[float], list[float]], lam: float) -> Vec3:
        # Inverse-SLERP from closed (lam=1) back to lam
        ax, ang, cp, cq = info
        rl_inv = axis_angle_to_rot(ax, (lam - 1.0) * ang)
        cm = [cp[i] + lam * (cq[i] - cp[i]) for i in range(3)]
        return _apply_rt(pt, rl_inv, cq, cm)

    def _slerp_hinge_pt(r: int, lam: float) -> Vec3:
        return tuple((1.0 - lam) * op_ca[r][i] + lam * cl_ca[r][i] for i in range(3))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    morph_lines: list[str] = []
    rows: list[dict[str, object]] = []
    global_max_ss_nudge = 0.0

    print(
        f"{'win':4s} {'lam':>4s} | {'s_epi':>7s} {'xi':>6s} {'d_dbl':>5s} | "
        f"{'r_op':>5s} {'r_cl':>5s} | {'adj_min/max':>11s} | {'s467/501/644/694':>19s} | {'NL':>4s} {'DBL_EB':>6s} {'SS':>2s} {'nSS':>4s}"
    )
    print("-" * 114)

    if args.only_window is not None:
        valid_ids = [f"w{i + 1:02d}" for i in range(args.n_windows)]
        if args.only_window not in valid_ids:
            raise SystemExit(f"--only_window {args.only_window} not in {valid_ids}")
        target_indices = [valid_ids.index(args.only_window)]
    else:
        target_indices = list(range(args.n_windows))

    for idx in target_indices:
        lam = idx / (args.n_windows - 1) if args.n_windows > 1 else 0.0
        win_id = f"w{idx + 1:02d}"

        if idx == 0:
            frame_res = {
                r: {"resname": op[r]["resname"], "atoms": list(op[r]["atoms"]), "map": dict(op[r]["map"])}  # type: ignore[arg-type]
                for r in range(1, 720)
            }
            ss_nudge = 0.0
        elif idx == args.n_windows - 1:
            frame_res = {
                r: {"resname": cl[r]["resname"], "atoms": list(cl[r]["atoms"]), "map": dict(cl[r]["map"])}  # type: ignore[arg-type]
                for r in range(1, 720)
            }
            ss_nudge = 0.0
        else:
            frame_res = {}
            # 1. Rigid-body SLERP on all three disulfide-bearing blocks (1-467, 468-501, fixed CIDR core)
            for r in DBL_RES:
                atoms_new = [(an, el, slerp_pt(xyz, xf_dbl, lam)) for an, el, xyz in op[r]["atoms"]]  # type: ignore[attr-defined]
                frame_res[r] = {"resname": op[r]["resname"], "atoms": atoms_new, "map": {an: xyz for an, _, xyz in atoms_new}}

            for r in LINKER_RES:
                atoms_new = [(an, el, slerp_pt(xyz, xf_lnk, lam)) for an, el, xyz in op[r]["atoms"]]  # type: ignore[attr-defined]
                frame_res[r] = {"resname": op[r]["resname"], "atoms": atoms_new, "map": {an: xyz for an, _, xyz in atoms_new}}

            for r in FIXED_CORE_RES:
                atoms_new = list(op[r]["atoms"])  # type: ignore[arg-type]
                frame_res[r] = {"resname": op[r]["resname"], "atoms": atoms_new, "map": {an: xyz for an, _, xyz in atoms_new}}

            # 2. Build CA work dictionary and interpolate flexible morph region (645-694)
            ca_work: dict[int, Vec3] = {r: frame_res[r]["map"]["CA"] for r in range(1, 720) if r in frame_res}  # type: ignore[index]
            old_ca = dict(ca_work)
            for r in MORPH_RES:
                if 648 <= r <= 661:
                    ca_work[r] = _block_local_interp(r, xf_eb, lam)
                elif 664 <= r <= 678:
                    ca_work[r] = _block_local_interp(r, xf_ebs, lam)
                elif r in (662, 663):
                    w = 0.67 if r == 662 else 0.33
                    p1 = _block_local_interp(r, xf_eb, lam)
                    p2 = _block_local_interp(r, xf_ebs, lam)
                    ca_work[r] = tuple(w * p1[i] + (1.0 - w) * p2[i] for i in range(3))
                else:
                    ca_work[r] = _slerp_hinge_pt(r, lam)

            project_morph_cas(ca_work, n_iter=60)

            # 3. Rigidly translate only cysteine-free seam residues whose CA shifted
            seam_shift_res = list(range(468, 470)) + list(range(498, 506)) + list(range(642, 645)) + list(range(695, 698))
            for r in seam_shift_res:
                delta = _v_sub(ca_work[r], old_ca[r])
                atoms_new = [(an, el, _v_add(xyz, delta)) for an, el, xyz in frame_res[r]["atoms"]]  # type: ignore[attr-defined]
                frame_res[r] = {
                    "resname": frame_res[r]["resname"],
                    "atoms": atoms_new,
                    "map": {an: xyz for an, _, xyz in atoms_new},
                }

            # 4. Reconstruct flexible 645-694 heavy atoms in SLERPed local (N-CA-C) residue frames
            src_dict = op if lam < 0.5 else cl
            for r in MORPH_RES:
                src_res = src_dict[r]
                src_rot = res_rot_op[r] if lam < 0.5 else res_rot_cl[r]
                src_ca = op_ca[r] if lam < 0.5 else cl_ca[r]
                target_rot = slerp_rot(res_rot_op[r], res_rot_cl[r], lam)
                target_ca = ca_work[r]
                src_rot_t = _mat_t(src_rot)
                atoms_new = []
                for an, el, xyz in src_res["atoms"]:  # type: ignore[attr-defined]
                    v_loc = _mat_vec(src_rot_t, _v_sub(xyz, src_ca))
                    p_new = _v_add(_mat_vec(target_rot, v_loc), target_ca)
                    atoms_new.append((an, el, p_new))
                frame_res[r] = {
                    "resname": src_res["resname"],
                    "atoms": atoms_new,
                    "map": {an: xyz for an, _, xyz in atoms_new},
                }

            ss_nudge = enforce_disulfides(frame_res)
            if ss_nudge > global_max_ss_nudge:
                global_max_ss_nudge = ss_nudge

        m = compute_metrics(frame_res, op_ca, cl_ca)
        assert m["n_disulfides_ok"] == 16, f"{win_id}: expected 16 disulfides OK, got {m['n_disulfides_ok']}"

        pdb_lines = format_pdb_lines(frame_res)
        (args.out_dir / f"{win_id}.pdb").write_text(f"REMARK {win_id} lam={lam:.4f} s_epi={m['s_epi_nm']:+.4f} nm\n" + "".join(pdb_lines) + "END\n")
        morph_lines.append(f"MODEL     {idx + 1:4d}\n")
        morph_lines.extend(pdb_lines)
        morph_lines.append("ENDMDL\n")

        row: dict[str, object] = {"win_id": win_id, "lam": round(lam, 4)}
        for k, v in m.items():
            row[k] = int(v) if k == "n_disulfides_ok" else round(v, 4)
        rows.append(row)

        print(
            f"{win_id:4s} {lam:4.2f} | {m['s_epi_nm']:+7.3f} {m['xi_core_nm']:+6.3f} {m['d_dbl_ch1_nm']:5.3f} | "
            f"{m['rmsd_open_a']:5.2f} {m['rmsd_closed_a']:5.2f} | "
            f"{m['min_adj_ca_a']:4.2f}/{m['max_adj_ca_a']:5.2f}A | "
            f"{m['seam_467_468_a']:4.2f}/{m['seam_501_502_a']:4.2f}/{m['seam_644_645_a']:4.2f}/{m['seam_694_695_a']:4.2f} | "
            f"{m['min_nl_ca_a']:4.2f} {m['min_dbl_eb_ca_a']:6.2f} {int(m['n_disulfides_ok']):2d} {ss_nudge:4.2f}"
        )

    if args.only_window is None:
        (args.out_dir / "morph_21f.pdb").write_text("".join(morph_lines) + "END\n")
        csv_path = args.out_dir / "manual_windows_21.csv"
        with csv_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\nMax disulfide SG-SG nudge across all frames: {global_max_ss_nudge:.3f} A")
        print(f"Wrote {args.n_windows} seed PDBs, morph_21f.pdb, and {csv_path.name} in {args.out_dir}")
    else:
        print(f"\nMax disulfide SG-SG nudge: {global_max_ss_nudge:.3f} A")
        print(f"Wrote single seed PDB {args.out_dir / (args.only_window + '.pdb')}")


if __name__ == "__main__":
    main()
