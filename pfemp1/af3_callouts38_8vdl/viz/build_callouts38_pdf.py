#!/usr/bin/env python3
"""Generate vector structural-mode plots and compile the grouped 38-complex figure supplement PDF."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

STATUS_LABEL = {
    "breadth_CIDRa1.4+>=3of5": r"Breadth $\ge$3/5",
    "topFC_CIDRa1.4": "Top FC 1.4",
    "topFC_CIDRa1.1": "Top FC 1.1",
}

STATUS_PLAIN = {
    "breadth_CIDRa1.4+>=3of5": "Breadth >=3/5",
    "topFC_CIDRa1.4": "Top FC 1.4",
    "topFC_CIDRa1.1": "Top FC 1.1",
}

GROUP_RGB = {
    "breadth_CIDRa1.4+>=3of5": (0.11, 0.55, 0.41),
    "topFC_CIDRa1.4": (0.19, 0.43, 0.75),
    "topFC_CIDRa1.1": (0.82, 0.42, 0.14),
}


def tex_escape(text: str) -> str:
    return (
        text.replace("\\", "\\textbackslash{}")
        .replace("_", "\\_")
        .replace("%", "\\%")
        .replace("&", "\\&")
        .replace("#", "\\#")
    )


def fmt_float(raw: str | float, digits: int) -> str:
    try:
        val = float(raw)
        if val != val:
            return "NA"
        return f"{val:.{digits}f}"
    except (TypeError, ValueError):
        return str(raw)


def median_vals(vals: list[float]) -> float:
    s = sorted(v for v in vals if v == v)
    if not s:
        return float("nan")
    mid = len(s) // 2
    return s[mid] if len(s) % 2 == 1 else 0.5 * (s[mid - 1] + s[mid])


class PdfCanvas:
    """Minimal pure-Python PDF 1.4 vector graphics writer using built-in Type1 Helvetica."""

    def __init__(self, width_pt: float, height_pt: float) -> None:
        self.w = width_pt
        self.h = height_pt
        self.ops: list[str] = []

    @staticmethod
    def _esc(text: str) -> str:
        # Encode Latin-1 / WinAnsi characters (e.g. \xc5 for Angstrom) as octal escapes
        out: list[str] = []
        for ch in text:
            code = ord(ch)
            if ch in ("(", ")", "\\"):
                out.append("\\" + ch)
            elif 32 <= code <= 126:
                out.append(ch)
            elif code <= 255:
                out.append(f"\\{code:03o}")
            else:
                out.append("?")
        return "".join(out)

    @staticmethod
    def _est_width(text: str, size: float, bold: bool = False) -> float:
        factor = 0.58 if bold else 0.52
        narrow = sum(1 for c in text if c in ".,:;!|ilI1()/- ")
        wide = sum(1 for c in text if c in "MWm@%")
        eff = len(text) - 0.42 * narrow + 0.35 * wide
        return max(0.0, eff * size * factor)

    def set_stroke(self, r: float, g: float, b: float, lw: float = 0.7, dash: str = "[] 0") -> None:
        self.ops.append(f"{r:.3f} {g:.3f} {b:.3f} RG {lw:.2f} w {dash} d")

    def set_fill(self, r: float, g: float, b: float) -> None:
        self.ops.append(f"{r:.3f} {g:.3f} {b:.3f} rg")

    def line(self, x1: float, y1: float, x2: float, y2: float) -> None:
        self.ops.append(f"{x1:.2f} {y1:.2f} m {x2:.2f} {y2:.2f} l S")

    def rect(self, x: float, y: float, w: float, h: float, mode: str = "S") -> None:
        self.ops.append(f"{x:.2f} {y:.2f} {w:.2f} {h:.2f} re {mode}")

    def circle(self, cx: float, cy: float, rad: float, mode: str = "B") -> None:
        k = 0.55228475 * rad
        self.ops.append(
            f"{cx + rad:.2f} {cy:.2f} m "
            f"{cx + rad:.2f} {cy + k:.2f} {cx + k:.2f} {cy + rad:.2f} {cx:.2f} {cy + rad:.2f} c "
            f"{cx - k:.2f} {cy + rad:.2f} {cx - rad:.2f} {cy + k:.2f} {cx - rad:.2f} {cy:.2f} c "
            f"{cx - rad:.2f} {cy - k:.2f} {cx - k:.2f} {cy - rad:.2f} {cx:.2f} {cy - rad:.2f} c "
            f"{cx + k:.2f} {cy - rad:.2f} {cx + rad:.2f} {cy - k:.2f} {cx + rad:.2f} {cy:.2f} c h {mode}"
        )

    def triangle(self, cx: float, cy: float, rad: float, mode: str = "B") -> None:
        x1, y1 = cx, cy + 1.18 * rad
        x2, y2 = cx - 1.06 * rad, cy - 0.78 * rad
        x3, y3 = cx + 1.06 * rad, cy - 0.78 * rad
        self.ops.append(f"{x1:.2f} {y1:.2f} m {x2:.2f} {y2:.2f} l {x3:.2f} {y3:.2f} l h {mode}")

    def diamond(self, cx: float, cy: float, rad: float, mode: str = "B") -> None:
        r = 1.22 * rad
        self.ops.append(
            f"{cx:.2f} {cy + r:.2f} m {cx + r:.2f} {cy:.2f} l "
            f"{cx:.2f} {cy - r:.2f} l {cx - r:.2f} {cy:.2f} l h {mode}"
        )

    def text(
        self,
        x: float,
        y: float,
        txt: str,
        size: float = 7.0,
        bold: bool = False,
        rgb: tuple[float, float, float] = (0.12, 0.14, 0.17),
        align: str = "left",
        rotate90: bool = False,
    ) -> None:
        font = "/F2" if bold else "/F1"
        tw = self._est_width(txt, size, bold)
        esc = self._esc(txt)
        r, g, b = rgb
        if rotate90:
            dy = -0.5 * tw if align == "center" else (-tw if align == "right" else 0.0)
            self.ops.append(
                f"BT {font} {size:.2f} Tf {r:.3f} {g:.3f} {b:.3f} rg "
                f"0 1 -1 0 {x:.2f} {y + dy:.2f} Tm ({esc}) Tj ET"
            )
        else:
            dx = -0.5 * tw if align == "center" else (-tw if align == "right" else 0.0)
            self.ops.append(
                f"BT {font} {size:.2f} Tf {r:.3f} {g:.3f} {b:.3f} rg "
                f"1 0 0 1 {x + dx:.2f} {y:.2f} Tm ({esc}) Tj ET"
            )

    def save(self, out_path: Path) -> None:
        stream = "\n".join(self.ops).encode("latin-1")
        objs: list[bytes] = []
        objs.append(b"<< /Type /Catalog /Pages 2 0 R >>")
        objs.append(b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>")
        page_dict = (
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {self.w:.2f} {self.h:.2f}] "
            f"/Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>"
        ).encode("ascii")
        objs.append(page_dict)
        objs.append(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>")
        objs.append(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>")
        objs.append(f"<< /Length {len(stream)} >>\nstream\n".encode("ascii") + stream + b"\nendstream")

        buf = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        offsets = [0]
        for idx, body in enumerate(objs, start=1):
            offsets.append(len(buf))
            buf.extend(f"{idx} 0 obj\n".encode("ascii"))
            buf.extend(body)
            buf.extend(b"\nendobj\n")
        xref_pos = len(buf)
        buf.extend(f"xref\n0 {len(objs) + 1}\n".encode("ascii"))
        buf.extend(b"0000000000 65535 f \n")
        for off in offsets[1:]:
            buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
        buf.extend(
            f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
        )
        out_path.write_bytes(bytes(buf))


def draw_fig_a_confidence(mode_rows: list[dict[str, str]], out_pdf: Path) -> None:
    """Plot A: ipTM vs hotspot PAE (log10 x-axis) colored by PepSeq callout group."""
    c = PdfCanvas(236.0, 192.0)
    x0, y0, pw, ph = 34.0, 28.0, 192.0, 140.0

    c.text(4.0, 180.0, "A. Interface Confidence vs. Hotspot Alignment", size=7.6, bold=True)
    c.set_fill(0.985, 0.992, 0.988)
    # Shade converged high-confidence zone (hotspot PAE <= 2.65 A, ipTM >= 0.83)
    log_min, log_max = math.log10(0.72), math.log10(29.0)
    y_min, y_max = 0.56, 0.995

    def map_x(v: float) -> float:
        lv = math.log10(max(0.72, min(29.0, v)))
        return x0 + pw * (lv - log_min) / (log_max - log_min)

    def map_y(v: float) -> float:
        return y0 + ph * (max(y_min, min(y_max, v)) - y_min) / (y_max - y_min)

    zx1 = map_x(2.65)
    zy0 = map_y(0.83)
    c.rect(x0, zy0, zx1 - x0, y0 + ph - zy0, mode="f")

    # Subtle grid and threshold lines
    c.set_stroke(0.76, 0.80, 0.78, lw=0.6, dash="[2.5 2] 0")
    c.line(zx1, y0, zx1, y0 + ph)
    c.line(x0, zy0, x0 + pw, zy0)
    c.text(x0 + 3.5, y0 + ph - 8.5, "Converged triad (32/38)", size=5.4, rgb=(0.22, 0.44, 0.34))

    # Axes box & ticks
    c.set_stroke(0.28, 0.31, 0.36, lw=0.65, dash="[] 0")
    c.rect(x0, y0, pw, ph, mode="S")

    for xt in (0.8, 1.0, 2.0, 5.0, 10.0, 25.0):
        px = map_x(xt)
        c.line(px, y0, px, y0 - 2.8)
        lbl = f"{xt:.1f}" if xt < 1.0 else f"{int(xt)}"
        c.text(px, y0 - 9.5, lbl, size=5.8, align="center", rgb=(0.25, 0.28, 0.33))

    for yt in (0.60, 0.70, 0.80, 0.90, 0.95):
        py = map_y(yt)
        c.line(x0 - 2.8, py, x0, py)
        c.text(x0 - 4.5, py - 2.0, f"{yt:.2f}", size=5.8, align="right", rgb=(0.25, 0.28, 0.33))

    c.text(x0 + 0.5 * pw, 6.0, "Minimum binder-to-triad PAE (\xc5, log scale)", size=6.4, align="center")
    c.text(9.0, y0 + 0.5 * ph, "AF3 interface pTM (ipTM)", size=6.4, align="center", rotate90=True)

    # Plot points
    coords: dict[str, tuple[float, float]] = {}
    for r in mode_rows:
        did = r["design_id"]
        px = map_x(float(r["min_hotspot_pae"]))
        py = map_y(float(r["iptm"]))
        coords[did] = (px, py)
        rgb = GROUP_RGB.get(r["status"], (0.3, 0.3, 0.3))
        tri = int(r["triad_contacts"])
        grp = r["structural_group"]

        if grp in ("Group II", "Group III"):
            c.set_stroke(0.55, 0.58, 0.62, lw=0.6, dash="[] 0")
            c.circle(px, py, 4.3, mode="S")

        if tri == 3:
            c.set_fill(*rgb)
            c.set_stroke(1.0, 1.0, 1.0, lw=0.45, dash="[] 0")
            c.circle(px, py, 2.8, mode="B")
        elif tri == 2:
            c.set_fill(1.0, 1.0, 1.0)
            c.set_stroke(*rgb, lw=1.1, dash="[] 0")
            c.rect(px - 2.6, py - 2.6, 5.2, 5.2, mode="B")
        else:
            c.set_fill(1.0, 1.0, 1.0)
            c.set_stroke(*rgb, lw=1.1, dash="[] 0")
            c.diamond(px, py, 2.8, mode="B")

    # Non-overlapping landmark annotations with thin leader lines
    labels = [
        ("DP4_15527", "DP4_15527 (#1)", 22.0, 2.0, "left"),
        ("DP4_26648", "DP4_26648 (multi-seed)", 26.0, 4.0, "left"),
        ("DP4_14464", "DP4_14464", 24.0, -5.0, "left"),
        ("DP4_28420", "DP4_28420 (2/3)", -2.0, -17.0, "center"),
        ("DP4_34467", "DP4_34467", 6.5, 6.0, "left"),
        ("DP4_28458", "DP4_28458", 6.5, -7.0, "left"),
        ("DP4_33228", "DP4_33228", -6.5, 7.0, "right"),
        ("DP4_30043", "DP4_30043 (1/3)", -5.0, -12.0, "right"),
    ]
    c.set_stroke(0.55, 0.58, 0.63, lw=0.45, dash="[] 0")
    for did, txt, dx, dy, aln in labels:
        if did not in coords:
            continue
        px, py = coords[did]
        tx, ty = px + dx, py + dy
        c.line(px, py, tx + (-1.5 if aln == "left" else 1.5), ty + 1.8)
        c.text(tx, ty, txt, size=5.1, rgb=(0.18, 0.21, 0.25), align=aln)

    c.save(out_pdf)


def draw_fig_b_mds(mode_rows: list[dict[str, str]], meta: dict, out_pdf: Path) -> None:
    """Plot B: 8VDL-frame 3D spatial MDS1 vs MDS2 showing flap-bridging vs groove-centered modes and fold class."""
    c = PdfCanvas(244.0, 192.0)
    x0, y0, pw, ph = 32.0, 28.0, 202.0, 140.0

    v1, v2 = meta["spatial_mds_var_pct"][0], meta["spatial_mds_var_pct"][1]
    c.text(4.0, 180.0, f"B. 8VDL-Frame 3D Pose Eigenspace (MDS1 {v1:.0f}%, MDS2 {v2:.0f}%)", size=7.6, bold=True)

    xmin, xmax = -6.0, 6.6
    ymin, ymax = -3.8, 3.9

    def map_x(v: float) -> float:
        return x0 + pw * (max(xmin, min(xmax, v)) - xmin) / (xmax - xmin)

    def map_y(v: float) -> float:
        return y0 + ph * (max(ymin, min(ymax, v)) - ymin) / (ymax - ymin)

    # Subtle background tinting for Mode I-A (left) vs Mode I-B (right)
    xz = map_x(0.35)
    c.set_fill(0.976, 0.984, 0.994)
    c.rect(x0, y0, xz - x0, ph, mode="f")
    c.set_fill(0.994, 0.986, 0.974)
    c.rect(xz, y0, x0 + pw - xz, ph, mode="f")

    c.set_stroke(0.74, 0.77, 0.82, lw=0.55, dash="[2.5 2] 0")
    c.line(xz, y0, xz, y0 + ph)
    c.line(x0, map_y(0.0), x0 + pw, map_y(0.0))

    c.text(x0 + 4.0, y0 + ph - 9.0, "Mode I-A: flap-bridging (19)", size=5.2, bold=True, rgb=(0.22, 0.34, 0.50))
    c.text(x0 + pw - 4.0, y0 + ph - 9.0, "Mode I-B: groove-centered (13)", size=5.2, bold=True, rgb=(0.48, 0.33, 0.14), align="right")

    c.set_stroke(0.28, 0.31, 0.36, lw=0.65, dash="[] 0")
    c.rect(x0, y0, pw, ph, mode="S")

    for xt in (-6, -4, -2, 0, 2, 4, 6):
        px = map_x(float(xt))
        c.line(px, y0, px, y0 - 2.8)
        c.text(px, y0 - 9.5, f"{xt:+d}" if xt != 0 else "0", size=5.8, align="center", rgb=(0.25, 0.28, 0.33))

    for yt in (-3, -2, -1, 0, 1, 2, 3):
        py = map_y(float(yt))
        c.line(x0 - 2.8, py, x0, py)
        c.text(x0 - 4.5, py - 2.0, f"{yt:+d}" if yt != 0 else "0", size=5.8, align="right", rgb=(0.25, 0.28, 0.33))

    c.text(x0 + 0.5 * pw, 6.0, "3D spatial MDS1 (\xc5; flap-bridging <-> groove-centered)", size=6.4, align="center")
    c.text(8.5, y0 + 0.5 * ph, "3D spatial MDS2 (\xc5)", size=6.4, align="center", rotate90=True)

    coords: dict[str, tuple[float, float]] = {}
    for r in mode_rows:
        did = r["design_id"]
        px = map_x(float(r["mds1_A"]))
        py = map_y(float(r["mds2_A"]))
        coords[did] = (px, py)
        rgb = GROUP_RGB.get(r["status"], (0.3, 0.3, 0.3))
        is_ab = r["scaffold_fold"] == "alpha/beta"
        grp = r["structural_group"]

        if grp in ("Group II", "Group III"):
            c.set_stroke(0.50, 0.53, 0.58, lw=0.6, dash="[] 0")
            c.circle(px, py, 4.4, mode="S")

        c.set_fill(*rgb)
        c.set_stroke(1.0, 1.0, 1.0, lw=0.45, dash="[] 0")
        if is_ab:
            c.triangle(px, py, 3.1, mode="B")
        else:
            c.circle(px, py, 2.75, mode="B")

    labels = [
        ("DP4_30043", "DP4_30043 (1/3, a/b)", -2.0, 11.0, "left"),
        ("DP4_20011", "DP4_20011 (a/b)", -6.0, 6.5, "right"),
        ("DP4_25800", "DP4_25800 (a/b)", 8.0, -5.0, "left"),
        ("DP4_15527", "DP4_15527 (#1)", -16.0, -34.0, "right"),
        ("DP4_14487", "DP4_14487 (#5)", -6.0, -7.0, "right"),
        ("DP4_18234", "DP4_18234", 6.5, -2.0, "left"),
        ("DP4_14464", "DP4_14464", 6.5, -7.0, "left"),
        ("DP4_15715", "DP4_15715 (a/b)", -4.0, 9.0, "right"),
        ("DP4_27930", "DP4_27930", -5.0, 8.0, "right"),
    ]
    c.set_stroke(0.55, 0.58, 0.63, lw=0.45, dash="[] 0")
    for did, txt, dx, dy, aln in labels:
        if did not in coords:
            continue
        px, py = coords[did]
        tx, ty = px + dx, py + dy
        c.line(px, py, tx + (-1.5 if aln == "left" else 1.5), ty + 1.8)
        c.text(tx, ty, txt, size=5.0, rgb=(0.18, 0.21, 0.25), align=aln)

    c.save(out_pdf)


def _heatmap_rgb(d_ang: float, d_max: float = 11.5) -> tuple[float, float, float]:
    """Smooth perceptual sequential colormap: dark slate-navy (0 A) -> teal -> warm sand -> pale cream (11.5 A)."""
    t = max(0.0, min(1.0, d_ang / d_max))
    stops = [
        (0.00, (0.08, 0.20, 0.36)),
        (0.30, (0.15, 0.47, 0.54)),
        (0.60, (0.55, 0.76, 0.65)),
        (0.85, (0.91, 0.89, 0.75)),
        (1.00, (0.98, 0.96, 0.90)),
    ]
    for k in range(len(stops) - 1):
        t0, c0 = stops[k]
        t1, c1 = stops[k + 1]
        if t <= t1:
            u = (t - t0) / (t1 - t0) if t1 > t0 else 0.0
            return (
                c0[0] + u * (c1[0] - c0[0]),
                c0[1] + u * (c1[1] - c0[1]),
                c0[2] + u * (c1[2] - c0[2]),
            )
    return stops[-1][1]


def draw_fig_c_heatmap(meta: dict, out_pdf: Path) -> None:
    """Plot C: Seriated 38 x 38 3D spatial CA distance matrix in the 8VDL coordinate frame."""
    c = PdfCanvas(222.0, 192.0)
    mat: list[list[float]] = meta["seriated_chamfer_rmsd_A"]
    order = meta["heatmap_order"]
    n = len(mat)

    c.text(4.0, 180.0, "C. Clustered 38x38 3D Spatial RMSD Matrix", size=7.6, bold=True)

    x0, y0 = 32.0, 28.0
    side = 140.0
    cell = side / n

    for i in range(n):
        py = y0 + side - (i + 1) * cell
        for j in range(n):
            px = x0 + j * cell
            r, g, b = _heatmap_rgb(mat[i][j])
            c.set_fill(r, g, b)
            c.rect(px, py, cell + 0.12, cell + 0.12, mode="f")

    # Block boundary lines between Mode I-A (19), Mode I-B (13), Group II (4), Group III (2)
    cuts: list[int] = []
    for k in range(1, n):
        if order[k]["structural_group"] != order[k - 1]["structural_group"]:
            cuts.append(k)

    c.set_stroke(0.95, 0.25, 0.22, lw=0.75, dash="[2 1.5] 0")
    for k in cuts:
        gx = x0 + k * cell
        gy = y0 + side - k * cell
        c.line(gx, y0, gx, y0 + side)
        c.line(x0, gy, x0 + side, gy)

    c.set_stroke(0.25, 0.28, 0.33, lw=0.65, dash="[] 0")
    c.rect(x0, y0, side, side, mode="S")

    # Block labels along left and bottom
    spans = [0] + cuts + [n]
    short_names = ["I-A (19)", "I-B (13)", "II (4)", "III"]
    for idx in range(len(spans) - 1):
        mid_k = 0.5 * (spans[idx] + spans[idx + 1])
        lbl = short_names[idx] if idx < len(short_names) else ""
        px = x0 + mid_k * cell
        py = y0 + side - mid_k * cell
        c.text(x0 - 3.0, py - 2.0, lbl, size=5.3, align="right", rgb=(0.20, 0.23, 0.28))
        if idx < 3:
            c.text(px, y0 - 8.5, lbl, size=5.2, align="center", rgb=(0.20, 0.23, 0.28))

    c.text(x0 + 0.5 * side, 6.0, "Designs seriated by binding mode & MDS1", size=6.2, align="center")

    # Vertical colorbar on the right
    cb_x, cb_w = x0 + side + 10.0, 8.0
    n_steps = 48
    step_h = side / n_steps
    for s in range(n_steps):
        val = 11.5 * (s + 0.5) / n_steps
        r, g, b = _heatmap_rgb(val)
        c.set_fill(r, g, b)
        c.rect(cb_x, y0 + s * step_h, cb_w, step_h + 0.2, mode="f")
    c.set_stroke(0.28, 0.31, 0.36, lw=0.55, dash="[] 0")
    c.rect(cb_x, y0, cb_w, side, mode="S")
    for tv in (0, 3, 6, 9, 11.5):
        ty = y0 + side * (tv / 11.5)
        c.line(cb_x + cb_w, ty, cb_x + cb_w + 2.2, ty)
        lbl = f"{tv:.1f}" if tv == 11.5 else f"{int(tv)}"
        c.text(cb_x + cb_w + 3.5, ty - 2.0, lbl, size=5.3, rgb=(0.25, 0.28, 0.33))
    c.text(cb_x + 0.5 * cb_w, y0 + side + 4.0, "\xc5", size=5.8, align="center", bold=True)

    c.save(out_pdf)


def raytrace_one(
    design_id: str,
    dat_path: Path,
    png_path: Path,
    tachyon_bin: Path,
    width: int,
    height: int,
    aasamples: int,
    force: bool,
) -> str:
    if png_path.exists() and not force:
        return design_id
    tga_path = png_path.with_suffix(".tga")
    subprocess.run(
        [
            str(tachyon_bin),
            str(dat_path),
            "-res",
            str(width),
            str(height),
            "-aasamples",
            str(aasamples),
            "-format",
            "TARGA",
            "-o",
            str(tga_path),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    subprocess.run(
        ["sips", "-s", "format", "png", str(tga_path), "--out", str(png_path)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    tga_path.unlink(missing_ok=True)
    return design_id


def plan_panel_pages(mode_rows: list[dict[str, str]]) -> tuple[list[dict], dict[str, int]]:
    """Organize the 38 designs into spacious 2x2 (4/page) and 3x2 (6/page) structural pages by outcome."""
    by_grp: dict[str, list[dict[str, str]]] = {
        "Mode I-A": [],
        "Mode I-B": [],
        "Group II": [],
        "Group III": [],
    }
    for r in mode_rows:
        by_grp[r["structural_group"]].append(r)

    pages: list[dict] = []

    def add_chunks(grp_key: str, heading: str, sub: str, top_2x2: int) -> None:
        items = by_grp[grp_key]
        total_g = len(items)
        pos = 0
        if top_2x2 > 0 and len(items) >= top_2x2:
            chunk = items[:top_2x2]
            pages.append(
                {
                    "group": grp_key,
                    "heading": heading,
                    "subtitle": f"{sub} (panels 1--{len(chunk)} of {total_g})",
                    "cols": 2,
                    "items": chunk,
                }
            )
            pos = top_2x2
        while pos < total_g:
            rem = total_g - pos
            if rem in (2, 4):
                cols = 2
                take = rem
            else:
                cols = 3
                take = min(6, rem)
            chunk = items[pos : pos + take]
            pages.append(
                {
                    "group": grp_key,
                    "heading": heading,
                    "subtitle": f"{sub} (panels {pos + 1}--{pos + len(chunk)} of {total_g})",
                    "cols": cols,
                    "items": chunk,
                }
            )
            pos += take

    add_chunks(
        "Mode I-A",
        "Mode I-A: Converged Triad Poses, N-Terminal Flap-Bridging",
        r"PC1 $< 0$: bridging F655/F656/E666 and N-terminal flap 468--493",
        top_2x2=4,
    )
    add_chunks(
        "Mode I-B",
        "Mode I-B: Converged Triad Poses, EB/EBS Groove-Centered",
        r"PC1 $\ge 0$: tilted into 661--664 EB/EBS hinge, minimal flap contact",
        top_2x2=4,
    )
    add_chunks(
        "Group II",
        "Group II: Partial-Triad, Moderate-Confidence, or Multi-Modal Cleft Poses",
        r"Top pose in 8VDL cleft; 2/3 triad, moderate ipTM, or multi-seed split",
        top_2x2=0,
    )
    add_chunks(
        "Group III",
        "Group III: Low-Confidence or Rim-Shifted Unconverged Models",
        r"Seed RMSD $> 3.1$\,\AA\ and hotspot PAE $> 11$\,\AA\ (0/38 backside poses)",
        top_2x2=0,
    )

    page_of_design: dict[str, int] = {}
    # Pages 1 & 2 are Quantitative Summary + Full 38-Complex Table; structural panels start on Page 3
    for offset, pg in enumerate(pages):
        pnum = 3 + offset
        pg["page_num"] = pnum
        for it in pg["items"]:
            page_of_design[it["design_id"]] = pnum

    return pages, page_of_design


def build_latex(
    mode_rows: list[dict[str, str]],
    meta: dict,
    png_rel_dir: str,
) -> str:
    panel_pages, page_of_design = plan_panel_pages(mode_rows)
    total_pages = 2 + len(panel_pages)
    title_tex = r"AlphaFold3 Complex Models of 38 PfEMP1 CIDR$\alpha$1.4 Callout Minibinders (PDB 8VDL)"

    lines: list[str] = [
        r"\documentclass[10pt]{article}",
        r"\usepackage[T1]{fontenc}",
        r"\usepackage[scaled=0.92]{helvet}",
        r"\renewcommand{\familydefault}{\sfdefault}",
        r"\usepackage[letterpaper,landscape,top=0.32in,bottom=0.32in,left=0.34in,right=0.34in]{geometry}",
        r"\usepackage{graphicx}",
        r"\usepackage{xcolor}",
        r"\usepackage{array}",
        r"\usepackage{booktabs}",
        r"\pagestyle{empty}",
        r"\setlength{\parindent}{0pt}",
        r"\setlength{\fboxrule}{0.4pt}",
        "",
        r"\definecolor{cText}{rgb}{0.12,0.14,0.17}",
        r"\definecolor{cMuted}{rgb}{0.35,0.38,0.43}",
        r"\definecolor{cBorder}{rgb}{0.82,0.84,0.87}",
        r"\definecolor{cGrpBreadth}{rgb}{0.11,0.55,0.41}",
        r"\definecolor{cGrpA14}{rgb}{0.19,0.43,0.75}",
        r"\definecolor{cGrpA11}{rgb}{0.82,0.42,0.14}",
        r"\definecolor{cSlate}{rgb}{0.66,0.72,0.79}",
        r"\definecolor{cOchre}{rgb}{0.90,0.66,0.26}",
        r"\definecolor{cCrimson}{rgb}{0.80,0.15,0.21}",
        r"\definecolor{cEmerald}{rgb}{0.14,0.58,0.43}",
        r"\definecolor{cSage}{rgb}{0.20,0.66,0.49}",
        r"\definecolor{cCobalt}{rgb}{0.20,0.44,0.82}",
        r"\definecolor{cCoral}{rgb}{0.88,0.24,0.20}",
        "",
        r"\color{cText}",
        r"\newcommand{\swatch}[1]{\raisebox{-0.14ex}{\textcolor{#1}{\rule{0.80em}{0.80em}}}}",
        r"\newcommand{\thinrule}{\par\vspace{2.5pt}{\color{cBorder}\hrule height 0.4pt}\vspace{5pt}}",
        r"\newcommand{\structlegend}{%",
        r"  {\fontsize{6.4}{7.6}\selectfont\color{cMuted}",
        r"  \swatch{cSlate}\ CIDR$\alpha$1.4 (ribbon)\hspace{0.6em}",
        r"  \swatch{cOchre}\ EB/EBS 651--670 (ribbon)\hspace{0.6em}",
        r"  \swatch{cCrimson}\ F655/F656/E666 (sticks)\hspace{0.6em}",
        r"  \swatch{cEmerald}\ Minibinder (ribbon)\hspace{0.6em}",
        r"  \swatch{cSage}\swatch{cCobalt}\swatch{cCoral}\ Contacts $<4.5$\,\AA\ (C/N/O sticks)}",
        r"}",
        "",
        r"\begin{document}",
        "",
        r"% ==================== PAGE 1: QUANTITATIVE & STRUCTURAL SUMMARY ====================",
        r"{\normalsize\textbf{" + title_tex + r"}}"
        r"\hfill{\footnotesize\color{cMuted}Page 1 of " + str(total_pages) + r"}\\[1.5pt]",
        r"{\footnotesize\color{cMuted}Quantitative summary and 8VDL-frame binding-mode eigendecomposition across PepSeq callout categories}",
        r"\thinrule",
        r"{\fontsize{6.1}{7.4}\selectfont",
        r"\textbf{Callout groups (A--B):}\hspace{0.45em}",
        r"\swatch{cGrpBreadth}\ Breadth $\ge$3/5 ($n=18$)\hspace{0.6em}",
        r"\swatch{cGrpA14}\ Top FC 1.4 ($n=10$)\hspace{0.6em}",
        r"\swatch{cGrpA11}\ Top FC 1.1 ($n=10$)\hspace{0.75em}",
        r"{\color{cMuted}|\hspace{0.55em}\textbf{Panel A:} circle = 3/3 triad, square = 2/3, diamond = 1/3\hspace{0.55em}|\hspace{0.55em}\textbf{Panel B:} circle = all-$\alpha$ (34), triangle = $\alpha/\beta$ (4); outer ring = Groups II--III}}\\[4pt]",
        r"\begin{tabular}{@{}ccc@{}}",
        r"\includegraphics[width=3.32in]{fig_a_confidence_pae.pdf} & "
        r"\includegraphics[width=3.42in]{fig_b_pose_mds.pdf} & "
        r"\includegraphics[width=3.14in]{fig_c_rmsd_heatmap.pdf}",
        r"\end{tabular}\\[8pt]",
    ]

    # Build Page 1 Category Comparison Table programmatically from mode_rows
    cat_specs = [
        ("breadth_CIDRa1.4+>=3of5", r"Breadth $\ge$3/5"),
        ("topFC_CIDRa1.4", "Top FC 1.4"),
        ("topFC_CIDRa1.1", "Top FC 1.1"),
        ("ALL", "All callouts"),
    ]
    cat_table_rows: list[str] = []
    for key, label in cat_specs:
        sub = mode_rows if key == "ALL" else [r for r in mode_rows if r["status"] == key]
        n_sub = len(sub)
        n_tri3 = sum(1 for r in sub if int(r["triad_contacts"]) == 3)
        n_ia = sum(1 for r in sub if r["structural_group"] == "Mode I-A")
        n_ib = sum(1 for r in sub if r["structural_group"] == "Mode I-B")
        n_conv = n_ia + n_ib
        n_ab = sum(1 for r in sub if r["scaffold_fold"] == "alpha/beta")
        med_iptm = median_vals([float(r["iptm"]) for r in sub])
        med_hpae = median_vals([float(r["min_hotspot_pae"]) for r in sub])
        med_rmsd = median_vals([float(r["pose_rmsd_to_top_median"]) for r in sub])
        prefix = r"\midrule " if key == "ALL" else ""
        bold_l = f"\\textbf{{{label}}}" if key == "ALL" else label
        cat_table_rows.append(
            f"{prefix}{bold_l} & {n_sub} & {n_tri3}/{n_sub} & {n_conv}/{n_sub} & "
            f"{n_ia} / {n_ib} & {n_ab} & {med_iptm:.2f} & {med_hpae:.1f} & {med_rmsd:.2f} \\\\"
        )

    v_pc1 = meta["contact_pca_var_pct"][0]
    v_mds1 = meta["spatial_mds_var_pct"][0]
    r_flap = meta["r_contact_pc1_vs_flap_coord"]
    r_mds_pc = meta["r_mds1_vs_contact_pc1"]

    lines.extend(
        [
            r"\begin{minipage}[t]{5.15in}",
            r"{\footnotesize\textbf{Summary by PepSeq Callout Category}}\\[4pt]",
            r"{\fontsize{7.1}{9.2}\selectfont",
            r"\setlength{\tabcolsep}{4.0pt}",
            r"\begin{tabular}{@{}lcccccccc@{}}",
            r"\toprule",
            r"Category & $n$ & Triad 3/3 & Converged & I-A / I-B & $\alpha/\beta$ & Med ipTM & Med hPAE & Med RMSD \\",
            r" & & ($<4.5$\,\AA) & (15/15) & modes & folds & & (\AA) & (\AA) \\",
            r"\midrule",
            *cat_table_rows,
            r"\bottomrule",
            r"\end{tabular}}\\[6pt]",
            r"{\fontsize{6.2}{7.6}\selectfont\color{cMuted}"
            r"Converged complexes satisfy 3/3 triad contacts ($<4.5$\,\AA), top-model ipTM $\ge 0.83$, hotspot PAE $\le 2.65$\,\AA, "
            r"minimum 15-sample ipTM $\ge 0.75$, and maximum 15-sample pose RMSD $\le 2.0$\,\AA\ in the 8VDL coordinate frame.}",
            r"\end{minipage}\hfill",
            r"\begin{minipage}[t]{4.90in}",
            r"{\footnotesize\textbf{Physical Interpretation of the 8VDL-Frame Binding Modes}}\\[4pt]",
            r"{\fontsize{7.2}{9.4}\selectfont "
            r"Ordering complexes solely by scalar AF3 confidence (ipTM and ranking score) mixes distinct three-dimensional poses once 36 of 38 callouts engage all three F655, F656, and E666 side chains. "
            r"Because independent 103-residue de novo scaffolds cannot be aligned residue-by-residue, we superposed all complexes onto crystal 8VDL Chain C (EB/EBS 648--678) and diagonalized both the $38\times 38$ nearest-neighbor C$\alpha$ spatial distance matrix (Panels B--C) and the $38\times 252$ smooth antigen contact-switching matrix ($d_0 = 5.0$\,\AA).\\[4pt]"
            + f"Both decompositions recover the same primary collective coordinate ($r = {r_mds_pc:+.2f}$ between spatial MDS1 [{v_mds1:.1f}\\% variance] and contact PC1 [{v_pc1:.1f}\\% variance]). "
            + f"Contact PC1 tracks engagement of the N-terminal disulfide $\\beta$-hairpin flap (Chain A 1--26, HB3VAR03 468--493, absent from the truncated 8VDL crystal construct; $r = {r_flap:.2f}$): "
            r"Mode I-A ($n=19$, Pages 3--6) bridges F655/F656/E666 and the N-terminal flap, whereas Mode I-B ($n=13$, Pages 7--9, including breadth hit DP4\_14464) tilts into the 661--664 EB/EBS hinge with minimal flap contact. "
            r"Four of the six non-converged or partial models (Groups II--III, Pages 10--11) come from the Top FC 1.1 callout set, consistent with CIDR$\alpha$1.1 replacing all three F655/F656/E666 residues.}",
            r"\end{minipage}",
        ]
    )

    # ==================== PAGE 2: FULL 38-COMPLEX REFERENCE TABLE ====================
    lines.extend(
        [
            r"\newpage",
            r"{\normalsize\textbf{" + title_tex + r"}}"
            r"\hfill{\footnotesize\color{cMuted}Page 2 of " + str(total_pages) + r"}\\[1.5pt]",
            r"{\footnotesize\color{cMuted}Complete per-design confidence, hotspot-contact, ensemble-convergence, and 3D binding-mode table (grouped in panel order)}",
            r"\thinrule",
            r"\begin{center}",
            r"{\fontsize{6.6}{8.1}\selectfont",
            r"\setlength{\tabcolsep}{4.3pt}",
            r"\renewcommand{\arraystretch}{1.04}",
            r"\begin{tabular}{@{}rrllllrrrrrrrrrrr@{}}",
            r"\toprule",
            r"Panel & AF3 & Design & Callout group & Structural mode & Fold & ipTM & min & iPAE & hPAE & Triad & 15-samp & C7 & Flap & MDS1 & Seed & Page \\",
            r"\# & Rk & & & & & (top) & ipTM & (\AA) & (\AA) & (/3) & 3/3 & (/13) & coord & (\AA) & RMSD & \\",
            r"\midrule",
        ]
    )

    prev_grp = None
    for idx, r in enumerate(mode_rows, start=1):
        grp = r["structural_group"]
        if prev_grp is not None and grp != prev_grp:
            lines.append(r"\midrule")
        prev_grp = grp

        did = r["design_id"]
        cat_tex = STATUS_LABEL.get(r["status"], tex_escape(r["status"]))
        fold_tex = r"$\alpha/\beta$" if r["scaffold_fold"] == "alpha/beta" else r"all-$\alpha$"
        pnum = page_of_design[did]
        lines.append(
            f"{idx} & {r['af3_rank']} & \\textbf{{{tex_escape(did)}}} & {cat_tex} & {r['structural_group']} & {fold_tex} & "
            f"{fmt_float(r['iptm'], 2)} & {fmt_float(r['iptm_min'], 2)} & {fmt_float(r['mean_ipae'], 1)} & "
            f"{fmt_float(r['min_hotspot_pae'], 1)} & {r['triad_contacts']}/3 & {r['n_samples_triad3']}/15 & "
            f"{r['c7_epitope_contacts']}/13 & {fmt_float(r['flap_coord_468_493'], 1)} & "
            f"{float(r['mds1_A']):+.2f} & {fmt_float(r['pose_rmsd_to_top_median'], 2)}\\,\\AA & p.\\,{pnum} \\\\"
        )

    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}}",
            r"\end{center}",
            r"\vspace{2pt}",
            r"{\fontsize{5.8}{7.0}\selectfont\color{cMuted}"
            r"AF3 Rk denotes the original 1D confidence sort in callouts38\_af3\_summary.csv; Panel \# orders designs by 8VDL-frame binding mode and ensemble convergence. "
            r"Flap coord sums the smooth contact weight $[1 + (d_{\min}/5.0\,\textnormal{\AA})^4]^{-1}$ over Chain A residues 1--26 (HB3VAR03 468--493); "
            r"MDS1 is the primary metric coordinate from double-centered eigendecomposition of the $38\times 38$ Chain B nearest-neighbor C$\alpha$ RMSD matrix; "
            r"Seed RMSD is the median Chain B C$\alpha$ RMSD across all 15 samples (3 seeds $\times$ 5 diffusion samples) relative to the top model after antigen EB/EBS superposition.}",
        ]
    )

    # ==================== PAGES 3..N: GROUPED LARGE ZOOMED INTERFACE PANELS ====================
    for pg in panel_pages:
        pnum = pg["page_num"]
        cols = pg["cols"]
        items = pg["items"]

        if cols == 2:
            card_w = "4.88in"
            img_w = "4.58in"
            img_max_h = "2.95in"
            tab_sep = "6pt"
            fbox_sep = "5pt"
            row_gap = "10pt"
            hdr_sz = r"\fontsize{9.2}{11.0}\selectfont"
            cat_sz = r"\fontsize{8.2}{11.0}\selectfont"
            met_sz = r"\fontsize{7.4}{9.0}\selectfont"
        else:
            card_w = "3.22in"
            img_w = "3.04in"
            img_max_h = "2.05in"
            tab_sep = "4.5pt"
            fbox_sep = "4pt"
            row_gap = "8pt"
            hdr_sz = r"\fontsize{8.2}{9.8}\selectfont"
            cat_sz = r"\fontsize{7.3}{9.8}\selectfont"
            met_sz = r"\fontsize{6.6}{8.0}\selectfont"

        lines.extend(
            [
                r"\newpage",
                r"{\normalsize\textbf{" + pg["heading"] + r"}}"
                r"\hfill{\footnotesize\color{cMuted}Page " + f"{pnum} of {total_pages}" + r"}\\[1.5pt]",
                r"{\fontsize{7.3}{8.8}\selectfont\color{cMuted}" + pg["subtitle"] + r"}\hfill\structlegend",
                r"\thinrule",
                r"\vspace{2pt}",
                r"\begin{center}",
                r"\setlength{\tabcolsep}{" + tab_sep + r"}",
                r"\setlength{\fboxsep}{" + fbox_sep + r"}",
                r"\renewcommand{\arraystretch}{1.0}",
                r"\begin{tabular}{@{}" + "c" * cols + r"@{}}",
            ]
        )

        for r_off in range(0, len(items), cols):
            r_chunk = items[r_off : r_off + cols]
            cells: list[str] = []
            for r in r_chunk:
                did = r["design_id"]
                af3_rk = r["af3_rank"]
                cat_tex = STATUS_LABEL.get(r["status"], tex_escape(r["status"]))
                png_file = f"{png_rel_dir}/{did}.png"
                iptm_s = fmt_float(r["iptm"], 2)
                tri_s = str(r["triad_contacts"])
                rmsd_s = fmt_float(r["pose_rmsd_to_top_median"], 2)

                # Trimmed strictly to essential numbers per user spec: rank, ID, short category, ipTM, triad, seed RMSD
                ess_line = f"ipTM {iptm_s}\\hspace{{0.7em}}|\\hspace{{0.7em}}triad {tri_s}/3\\hspace{{0.7em}}|\\hspace{{0.7em}}seed RMSD {rmsd_s}\\,\\AA"
                cell = (
                    r"\fcolorbox{cBorder}{white}{\parbox[t]{" + card_w + r"}{\centering"
                    r"\vspace{1.5pt}"
                    r"{" + hdr_sz + r"\textbf{\#" + str(af3_rk) + r"\ \ " + tex_escape(did) + r"}"
                    r"\ \ {" + cat_sz + r"\color{cMuted}(" + cat_tex + r")}}\\[2pt]"
                    r"{" + met_sz + r"\color{cMuted}" + ess_line + r"}\\[4pt]"
                    r"\includegraphics[width=" + img_w + r",height=" + img_max_h + r",keepaspectratio]{" + png_file + r"}"
                    r"\vspace{1pt}}}"
                )
                cells.append(cell)
            while len(cells) < cols:
                cells.append(r"\parbox[t]{\dimexpr" + card_w + r"+2\fboxsep+2\fboxrule\relax}{\mbox{}}")
            lines.append(" & ".join(cells) + r" \\[" + row_gap + r"]")

        lines.extend(
            [
                r"\end{tabular}",
                r"\end{center}",
            ]
        )

    lines.append(r"\end{document}")
    return "\n".join(lines) + "\n"


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    repo_dir = base_dir.parent.parent
    work_dir = repo_dir / "_inbox" / "callouts38_8vdl_vmd"

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--modes_csv", type=Path, default=base_dir / "06_metrics" / "callouts38_binding_modes.csv")
    ap.add_argument("--modes_json", type=Path, default=base_dir / "06_metrics" / "callouts38_binding_modes.json")
    ap.add_argument("--dat_dir", type=Path, default=work_dir / "scenes_38")
    ap.add_argument("--png_dir", type=Path, default=work_dir / "tiles_38")
    ap.add_argument("--out_pdf", type=Path, default=base_dir / "06_metrics" / "callouts38_8vdl_complex_panels.pdf")
    ap.add_argument(
        "--tachyon",
        type=Path,
        default=Path("/Applications/VMD.app/Contents/vmd2/lib/tachyon_MACOSXARM64"),
    )
    ap.add_argument("--width", type=int, default=1600)
    ap.add_argument("--height", type=int, default=1080)
    ap.add_argument("--aasamples", type=int, default=8)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--write_tex_only", action="store_true", help="Write vector plots and .tex without invoking tectonic")
    args = ap.parse_args()

    if not args.modes_csv.exists() or not args.modes_json.exists():
        cluster_script = base_dir / "scripts" / "cluster_binding_modes.py"
        subprocess.run([sys.executable, str(cluster_script)], check=True)

    mode_rows = list(csv.DictReader(args.modes_csv.open(newline="")))
    if len(mode_rows) != 38:
        raise SystemExit(f"Expected 38 rows in {args.modes_csv}, found {len(mode_rows)}")
    meta = json.loads(args.modes_json.read_text())

    args.png_dir.mkdir(parents=True, exist_ok=True)
    missing_dats = [r["design_id"] for r in mode_rows if not (args.dat_dir / f"{r['design_id']}.dat").exists()]
    if missing_dats:
        raise SystemExit(f"Missing {len(missing_dats)} Tachyon .dat scenes in {args.dat_dir}: {missing_dats[:5]}")

    print(f"Checking {len(mode_rows)} Tachyon renders ({args.width}x{args.height}, AA={args.aasamples})...")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [
            pool.submit(
                raytrace_one,
                r["design_id"],
                args.dat_dir / f"{r['design_id']}.dat",
                args.png_dir / f"{r['design_id']}.png",
                args.tachyon,
                args.width,
                args.height,
                args.aasamples,
                args.force,
            )
            for r in mode_rows
        ]
        for fut in as_completed(futs):
            fut.result()

    tex_dir = work_dir / "panels_tex"
    tex_dir.mkdir(parents=True, exist_ok=True)

    draw_fig_a_confidence(mode_rows, tex_dir / "fig_a_confidence_pae.pdf")
    draw_fig_b_mds(mode_rows, meta, tex_dir / "fig_b_pose_mds.pdf")
    draw_fig_c_heatmap(meta, tex_dir / "fig_c_rmsd_heatmap.pdf")

    png_rel_dir = Path(os.path.relpath(args.png_dir.resolve(), tex_dir.resolve())).as_posix()
    tex_path = tex_dir / "callouts38_8vdl_complex_panels.tex"
    tex_path.write_text(build_latex(mode_rows, meta, png_rel_dir))
    print(f"Wrote vector plots and LaTeX source -> {tex_path}")

    if args.write_tex_only:
        return

    print(f"Compiling {tex_path} with tectonic...")
    subprocess.run(["tectonic", str(tex_path)], cwd=str(tex_dir), check=True)

    built_pdf = tex_dir / "callouts38_8vdl_complex_panels.pdf"
    args.out_pdf.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(built_pdf, args.out_pdf)
    print(f"Wrote PDF -> {args.out_pdf} ({args.out_pdf.stat().st_size / (1024 * 1024):.2f} MB)")


if __name__ == "__main__":
    main()
