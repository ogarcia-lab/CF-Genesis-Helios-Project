#!/usr/bin/env python3
"""Extract medoid starting structures for DP4_14464 single-site RBFE from 20 ns MD.

Reads _inbox/md_trajs/pilot5_20ns/DP4_14464__cidra1_4_pepseq_468_719/02-MD/prod_protein_201f.pdb,
evaluates frames 20..200 (2-20 ns, 100 ps/frame), filters to frames where all 5 core CIDRalpha1.4
disulfides lie within [1.90, 2.15] A and B:S94.OG -- A:F656.N <= 3.5 A, selects the interface
medoid (pairwise CA RMSD over Chain A 181..211 + Chain B 1..103 after Kabsch superposition on
Chain A EB/EBS 181..211), trims Chain A to the folded core (35..252), renumbers Chain A by +467
to native HB3VAR03 502..719 numbering, and writes:
  - pfemp1/md/FEP/single_site_rbfe/inputs/dp4_14464_core_start.pdb
  - pfemp1/md/FEP/single_site_rbfe/inputs/dp4_14464_free_start.pdb

Pure Python 3 stdlib (no numpy required).
"""

import argparse
import math
import os
import sys

CORE_DISULFIDES_A = [(59, 147), (75, 86), (129, 141), (138, 252), (145, 243)]
EB_EBS_A = set(range(181, 212))  # HB3VAR03 648..678
CORE_A_START = 35                # HB3VAR03 502
CORE_A_END = 252                 # HB3VAR03 719
HB3_OFFSET = 467


def parse_models(pdb_path):
    """Return list of (model_idx, atom_lines, atom_dict)."""
    models = []
    lines = []
    atoms = {}
    cur_idx = 0
    in_model = False
    with open(pdb_path, "r") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                in_model = True
                parts = line.split()
                cur_idx = int(parts[1]) - 1 if len(parts) > 1 and parts[1].isdigit() else len(models)
                lines = []
                atoms = {}
            elif line.startswith("ENDMDL"):
                if lines:
                    models.append((cur_idx, lines, atoms))
                lines = []
                atoms = {}
                in_model = False
            elif line.startswith("ATOM"):
                ch = line[21].strip()
                ri = int(line[22:26].strip())
                rn = line[17:20].strip()
                an = line[12:16].strip()
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                lines.append(line)
                atoms[(ch, ri, an)] = (x, y, z, rn)
    if not in_model and lines:
        models.append((0, lines, atoms))
    return models


def dist(p, q):
    return math.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2)


# --- Pure-Python 3x3 Jacobi eigendecomposition & Kabsch superposition ---

def mat_vec(M, v):
    return [M[i][0] * v[0] + M[i][1] * v[1] + M[i][2] * v[2] for i in range(3)]


def mat_mul(A, B):
    return [
        [sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def mat_T(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def jacobi_sym3(A, max_iter=50, tol=1e-12):
    """Eigenvalues & orthonormal eigenvectors (columns of V) for symmetric 3x3 A."""
    M = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(max_iter):
        # Find largest off-diagonal
        p, q = 0, 1
        max_off = abs(M[0][1])
        for i, j in ((0, 2), (1, 2)):
            if abs(M[i][j]) > max_off:
                max_off = abs(M[i][j])
                p, q = i, j
        if max_off < tol:
            break
        app, aqq, apq = M[p][p], M[q][q], M[p][q]
        tau = (aqq - app) / (2.0 * apq)
        t = math.copysign(1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau)), tau)
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        M[p][p] = app - t * apq
        M[q][q] = aqq + t * apq
        M[p][q] = 0.0
        M[q][p] = 0.0
        for r in range(3):
            if r != p and r != q:
                mrp, mrq = M[r][p], M[r][q]
                M[r][p] = M[p][r] = c * mrp - s * mrq
                M[r][q] = M[q][r] = s * mrp + c * mrq
        for r in range(3):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq
    evals = [M[0][0], M[1][1], M[2][2]]
    # Sort descending by eigenvalue
    order = sorted(range(3), key=lambda i: evals[i], reverse=True)
    evals = [evals[i] for i in order]
    V_sorted = [[V[r][i] for i in order] for r in range(3)]
    return evals, V_sorted


def kabsch_transform(P_fit, Q_fit):
    """Return (centroid_P, centroid_Q, R) minimizing || R (p - cP) - (q - cQ) ||^2."""
    n = len(P_fit)
    cP = [sum(p[k] for p in P_fit) / n for k in range(3)]
    cQ = [sum(q[k] for q in Q_fit) / n for k in range(3)]
    # Covariance H = (P - cP)^T (Q - cQ)
    H = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(P_fit, Q_fit):
        px, py, pz = p[0] - cP[0], p[1] - cP[1], p[2] - cP[2]
        qx, qy, qz = q[0] - cQ[0], q[1] - cQ[1], q[2] - cQ[2]
        H[0][0] += px * qx; H[0][1] += px * qy; H[0][2] += px * qz
        H[1][0] += py * qx; H[1][1] += py * qy; H[1][2] += py * qz
        H[2][0] += pz * qx; H[2][1] += pz * qy; H[2][2] += pz * qz

    # Kabsch via quaternion (Horn's method) is cleaner and immune to degenerate singular values
    Sxx, Sxy, Sxz = H[0]
    Syx, Syy, Syz = H[1]
    Szx, Szy, Szz = H[2]
    # 4x4 symmetric matrix K (Davenport)
    K = [
        [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
        [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
        [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
        [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ]
    # 4x4 Jacobi eigendecomposition
    V = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(60):
        p, q = 0, 1
        max_off = 0.0
        for i in range(4):
            for j in range(i + 1, 4):
                if abs(K[i][j]) > max_off:
                    max_off = abs(K[i][j])
                    p, q = i, j
        if max_off < 1e-12:
            break
        app, aqq, apq = K[p][p], K[q][q], K[p][q]
        tau = (aqq - app) / (2.0 * apq)
        t = math.copysign(1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau)), tau)
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        K[p][p] = app - t * apq
        K[q][q] = aqq + t * apq
        K[p][q] = 0.0
        K[q][p] = 0.0
        for r in range(4):
            if r != p and r != q:
                krp, krq = K[r][p], K[r][q]
                K[r][p] = K[p][r] = c * krp - s * krq
                K[r][q] = K[q][r] = s * krp + c * krq
        for r in range(4):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq
    best = max(range(4), key=lambda i: K[i][i])
    w, x, y, z = V[0][best], V[1][best], V[2][best], V[3][best]
    # Rotation matrix mapping P -> Q matching H = (P - cP)^T (Q - cQ)
    R = [
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ]
    return cP, cQ, R


def interface_rmsd(P_fit, Q_fit, P_eval, Q_eval):
    cP, cQ, R = kabsch_transform(P_fit, Q_fit)
    s2 = 0.0
    for p, q in zip(P_eval, Q_eval):
        dx, dy, dz = p[0] - cP[0], p[1] - cP[1], p[2] - cP[2]
        rx = R[0][0] * dx + R[0][1] * dy + R[0][2] * dz + cQ[0]
        ry = R[1][0] * dx + R[1][1] * dy + R[1][2] * dz + cQ[1]
        rz = R[2][0] * dx + R[2][1] * dy + R[2][2] * dz + cQ[2]
        s2 += (rx - q[0]) ** 2 + (ry - q[1]) ** 2 + (rz - q[2]) ** 2
    return math.sqrt(s2 / len(P_eval))


def format_pdb_line(line, atom_serial, chain_id, resid):
    """Rewrite serial, chain, and resid columns while keeping coordinates and atom/res names."""
    return (
        f"ATOM  {atom_serial:5d}"
        + line[11:21]
        + f"{chain_id}{resid:4d}"
        + line[26:]
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--pdb",
        default="_inbox/md_trajs/pilot5_20ns/DP4_14464__cidra1_4_pepseq_468_719/02-MD/prod_protein_201f.pdb",
    )
    ap.add_argument(
        "--out_complex",
        default="pfemp1/md/FEP/single_site_rbfe/inputs/dp4_14464_core_start.pdb",
    )
    ap.add_argument(
        "--out_free",
        default="pfemp1/md/FEP/single_site_rbfe/inputs/dp4_14464_free_start.pdb",
    )
    ap.add_argument("--start_frame", type=int, default=20)
    ap.add_argument("--end_frame", type=int, default=200)
    args = ap.parse_args()

    if not os.path.isfile(args.pdb):
        sys.exit(f"Missing trajectory PDB: {args.pdb}")

    models = parse_models(args.pdb)
    print(f"Loaded {len(models)} frames from {args.pdb}")
    candidates = [m for m in models if args.start_frame <= m[0] <= args.end_frame]
    print(f"Evaluating frames {args.start_frame}..{args.end_frame} ({len(candidates)} frames)")

    # Filter frames on 5 core disulfides in [1.90, 2.15] A and B:S94.OG -- A:F656.N <= 3.5 A
    # Note: F656 in PepSeq Chain A is 656 - 467 = 189
    passing = []
    fail_ss = 0
    fail_hb = 0
    for idx, lines, atoms in candidates:
        ss_ok = True
        ss_dists = []
        for r1, r2 in CORE_DISULFIDES_A:
            k1, k2 = ("A", r1, "SG"), ("A", r2, "SG")
            if k1 not in atoms or k2 not in atoms:
                ss_ok = False
                break
            d = dist(atoms[k1][:3], atoms[k2][:3])
            ss_dists.append(d)
            if not (1.90 <= d <= 2.15):
                ss_ok = False
        if not ss_ok:
            fail_ss += 1
            continue
        ks = ("B", 94, "OG")
        kf = ("A", 189, "N")
        if ks not in atoms or kf not in atoms:
            fail_hb += 1
            continue
        d_hb = dist(atoms[ks][:3], atoms[kf][:3])
        if d_hb > 3.5:
            fail_hb += 1
            continue
        passing.append((idx, lines, atoms, ss_dists, d_hb))

    print(
        f"Filter results: {len(passing)}/{len(candidates)} passed "
        f"(failed disulfides={fail_ss}, failed S94.OG--F656.N={fail_hb})"
    )
    if not passing:
        sys.exit("ERROR: No frames passed disulfide and S94.OG--F656.N filter.")

    # Verify required CA keys
    fit_keys = [("A", r, "CA") for r in sorted(EB_EBS_A)]
    eval_keys = fit_keys + [("B", r, "CA") for r in range(1, 104)]

    fit_coords = []
    eval_coords = []
    for _, _, atoms, _, _ in passing:
        fit_coords.append([atoms[k][:3] for k in fit_keys])
        eval_coords.append([atoms[k][:3] for k in eval_keys])

    n = len(passing)
    # Pairwise RMSD matrix (symmetric)
    mean_rmsd = [0.0] * n
    for i in range(n):
        for j in range(i + 1, n):
            rmsd = interface_rmsd(fit_coords[i], fit_coords[j], eval_coords[i], eval_coords[j])
            mean_rmsd[i] += rmsd
            mean_rmsd[j] += rmsd
    mean_rmsd = [s / (n - 1) if n > 1 else 0.0 for s in mean_rmsd]

    best_i = min(range(n), key=lambda i: mean_rmsd[i])
    sel_idx, sel_lines, sel_atoms, sel_ss, sel_hb = passing[best_i]
    sel_time_ns = sel_idx * 0.1  # 100 ps per frame

    # Sanity-check Horn quaternion orientation on a non-trivial pair (best vs 0)
    if n > 1:
        test_j = 0 if best_i != 0 else 1
        r_fit = interface_rmsd(fit_coords[best_i], fit_coords[test_j], fit_coords[best_i], fit_coords[test_j])
        if r_fit > 5.0:
            sys.exit(f"ERROR: Kabsch fit RMSD on EB/EBS is suspiciously high ({r_fit:.2f} A)")

    # Write output PDBs (trimmed Chain A 35..252 renumbered +467 -> 502..719; Chain B 1..103)
    os.makedirs(os.path.dirname(args.out_complex), exist_ok=True)
    os.makedirs(os.path.dirname(args.out_free), exist_ok=True)

    chain_a_lines = []
    chain_b_lines = []
    chain_a_res = set()
    chain_b_res = set()
    chain_b_cys = set()

    for line in sel_lines:
        ch = line[21].strip()
        ri = int(line[22:26].strip())
        rn = line[17:20].strip()
        if ch == "A" and CORE_A_START <= ri <= CORE_A_END:
            new_ri = ri + HB3_OFFSET
            chain_a_lines.append((line, "A", new_ri))
            chain_a_res.add(new_ri)
        elif ch == "B" and 1 <= ri <= 103:
            chain_b_lines.append((line, "B", ri))
            chain_b_res.add(ri)
            if rn in ("CYS", "CYX", "CYS2"):
                chain_b_cys.add(ri)

    with open(args.out_complex, "w") as fc:
        fc.write(
            f"REMARK DP4_14464 + HB3VAR03 core (502-719) medoid frame {sel_idx} "
            f"(t={sel_time_ns:.1f} ns, mean_if_rmsd={mean_rmsd[best_i]:.3f} A)\n"
        )
        serial = 1
        for line, ch, new_ri in chain_a_lines:
            fc.write(format_pdb_line(line, serial, ch, new_ri))
            serial += 1
        fc.write("TER\n")
        for line, ch, new_ri in chain_b_lines:
            fc.write(format_pdb_line(line, serial, ch, new_ri))
            serial += 1
        fc.write("TER\nEND\n")

    with open(args.out_free, "w") as ff:
        ff.write(
            f"REMARK DP4_14464 free minibinder (Chain B 1-103) medoid frame {sel_idx} "
            f"(t={sel_time_ns:.1f} ns)\n"
        )
        serial = 1
        for line, ch, new_ri in chain_b_lines:
            ff.write(format_pdb_line(line, serial, ch, new_ri))
            serial += 1
        ff.write("TER\nEND\n")

    # Summary distances in selected frame
    print("\n=== Selected Medoid Summary ===")
    print(f"Frame index: {sel_idx}  (t = {sel_time_ns:.1f} ns)")
    print(f"Mean pairwise interface CA RMSD (A181-211 + B1-103): {mean_rmsd[best_i]:.3f} A")
    print(f"Chain A residues written (HB3VAR03): {len(chain_a_res)} ({min(chain_a_res)}..{max(chain_a_res)})")
    print(f"Chain B residues written:            {len(chain_b_res)} ({min(chain_b_res)}..{max(chain_b_res)})")
    print(f"Chain B cysteines:                   {len(chain_b_cys)} {sorted(chain_b_cys)}")
    print("Core Chain A disulfides (SG-SG):")
    for (r1, r2), d in zip(CORE_DISULFIDES_A, sel_ss):
        print(f"  HB3 {r1 + HB3_OFFSET}-{r2 + HB3_OFFSET} (orig A{r1}-A{r2}): {d:.3f} A")

    print("Key mutation-site heavy-atom distances:")
    print(f"  B:S94.OG  -- A:F656.N   : {sel_hb:.3f} A")
    for ba in ("OG1", "CG2"):
        if ("B", 87, ba) in sel_atoms:
            for aa in ("OD1", "OD2"):
                if ("A", 185, aa) in sel_atoms:
                    d = dist(sel_atoms[("B", 87, ba)][:3], sel_atoms[("A", 185, aa)][:3])
                    print(f"  B:T87.{ba:3s} -- A:D652.{aa:3s} : {d:.3f} A")
    for ba in ("CD1", "CD2"):
        if ("B", 50, ba) in sel_atoms:
            for aa in ("OE1", "OE2"):
                if ("A", 199, aa) in sel_atoms:
                    d = dist(sel_atoms[("B", 50, ba)][:3], sel_atoms[("A", 199, aa)][:3])
                    print(f"  B:L50.{ba:3s} -- A:E666.{aa:3s} : {d:.3f} A")
    print(f"\nWrote:\n  {args.out_complex}\n  {args.out_free}")


if __name__ == "__main__":
    main()
