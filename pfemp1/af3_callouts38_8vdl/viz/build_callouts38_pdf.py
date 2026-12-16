#!/usr/bin/env python3
"""Generate vector diagnostic plots and compile the 38-complex AlphaFold3 report PDF."""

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
    "breadth_CIDRa1.4+>=3of5": r"Breadth $\ge$ 3/5",
    "topFC_CIDRa1.4": r"Top FC CIDR$\alpha$1.4",
    "topFC_CIDRa1.1": r"Top FC CIDR$\alpha$1.1",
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
    def _esc(s: str) -> str:
        out = []
        for ch in s:
            if ch in ("\\", "(", ")"):
                out.append("\\" + ch)
            elif ord(ch) > 126:
                out.append(f"\\{ord(ch):03o}")
            else:
                out.append(ch)
        return "".join(out)

    def set_fill(self, r: float, g: float, b: float) -> None:
        self.ops.append(f"{r:.3f} {g:.3f} {b:.3f} rg")

    def set_stroke(self, r: float, g: float, b: float, lw: float = 0.7, dash: str = "[] 0") -> None:
        self.ops.append(f"{r:.3f} {g:.3f} {b:.3f} RG {lw:.2f} w {dash} d")

    def line(self, x1: float, y1: float, x2: float, y2: float) -> None:
        self.ops.append(f"{x1:.2f} {y1:.2f} m {x2:.2f} {y2:.2f} l S")

    def rect(self, x: float, y: float, w: float, h: float, mode: str = "S") -> None:
        self.ops.append(f"{x:.2f} {y:.2f} {w:.2f} {h:.2f} re {mode}")

    def polygon(self, pts: list[tuple[float, float]], mode: str = "f") -> None:
        if not pts:
            return
        segs = [f"{pts[0][0]:.2f} {pts[0][1]:.2f} m"]
        for x, y in pts[1:]:
            segs.append(f"{x:.2f} {y:.2f} l")
        segs.append(f"h {mode}")
        self.ops.append(" ".join(segs))

    def polyline(self, pts: list[tuple[float, float]]) -> None:
        if len(pts) < 2:
            return
        segs = [f"{pts[0][0]:.2f} {pts[0][1]:.2f} m"]
        for x, y in pts[1:]:
            segs.append(f"{x:.2f} {y:.2f} l")
        segs.append("S")
        self.ops.append(" ".join(segs))

    def circle(self, cx: float, cy: float, r: float, mode: str = "f") -> None:
        k = 0.55228475 * r
        self.ops.append(
            f"{cx + r:.2f} {cy:.2f} m "
            f"{cx + r:.2f} {cy + k:.2f} {cx + k:.2f} {cy + r:.2f} {cx:.2f} {cy + r:.2f} c "
            f"{cx - k:.2f} {cy + r:.2f} {cx - r:.2f} {cy + k:.2f} {cx - r:.2f} {cy:.2f} c "
            f"{cx - r:.2f} {cy - k:.2f} {cx - k:.2f} {cy - r:.2f} {cx:.2f} {cy - r:.2f} c "
            f"{cx + k:.2f} {cy - r:.2f} {cx + r:.2f} {cy - k:.2f} {cx + r:.2f} {cy:.2f} c {mode}"
        )

    def diamond(self, cx: float, cy: float, r: float, mode: str = "f") -> None:
        d = 1.25 * r
        self.ops.append(
            f"{cx:.2f} {cy + d:.2f} m {cx + d:.2f} {cy:.2f} l "
            f"{cx:.2f} {cy - d:.2f} l {cx - d:.2f} {cy:.2f} l h {mode}"
        )

    def text(
        self,
        x: float,
        y: float,
        s: str,
        size: float = 7.0,
        bold: bool = False,
        rgb: tuple[float, float, float] = (0.12, 0.14, 0.17),
        align: str = "left",
        rotate90: bool = False,
    ) -> None:
        font = "/F2" if bold else "/F1"
        r, g, b = rgb
        tw = 0.515 * size * len(s)
        esc = self._esc(s)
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


def draw_fig1a_top_confidence(rows: list[dict[str, str]], out_pdf: Path) -> None:
    """Figure 1A: Top-model ipTM vs. minimum binder-to-triad PAE (log scale)."""
    c = PdfCanvas(250.0, 204.0)
    x0, y0, pw, ph = 38.0, 32.0, 200.0, 146.0

    c.text(4.0, 190.0, "A. Top-Model Interface Confidence vs. Hotspot PAE", size=8.0, bold=True)

    log_min, log_max = math.log10(0.72), math.log10(29.0)
    y_min, y_max = 0.56, 1.025

    def map_x(v: float) -> float:
        lv = math.log10(max(0.72, min(29.0, v)))
        return x0 + pw * (lv - log_min) / (log_max - log_min)

    def map_y(v: float) -> float:
        return y0 + ph * (max(y_min, min(y_max, v)) - y_min) / (y_max - y_min)

    zx1 = map_x(2.65)
    zy0 = map_y(0.83)
    c.set_fill(0.945, 0.978, 0.958)
    c.rect(x0, zy0, zx1 - x0, y0 + ph - zy0, mode="f")

    c.set_stroke(0.68, 0.75, 0.71, lw=0.65, dash="[3 2] 0")
    c.line(zx1, y0, zx1, y0 + ph)
    c.line(x0, zy0, x0 + pw, zy0)
    c.text(x0 + 4.0, y0 + ph - 9.5, "ipTM >= 0.83, PAE <= 2.65 \xc5", size=5.7, bold=True, rgb=(0.18, 0.42, 0.30))

    c.set_stroke(0.25, 0.28, 0.33, lw=0.7, dash="[] 0")
    c.rect(x0, y0, pw, ph, mode="S")

    for xt in (0.8, 1.0, 2.0, 5.0, 10.0, 25.0):
        px = map_x(xt)
        c.line(px, y0, px, y0 - 3.0)
        lbl = f"{xt:.1f}" if xt < 1.0 else f"{int(xt)}"
        c.text(px, y0 - 10.5, lbl, size=6.4, align="center", rgb=(0.22, 0.25, 0.30))

    for yt in (0.60, 0.70, 0.80, 0.90, 0.95):
        py = map_y(yt)
        c.line(x0 - 3.0, py, x0, py)
        c.text(x0 - 5.0, py - 2.2, f"{yt:.2f}", size=6.4, align="right", rgb=(0.22, 0.25, 0.30))

    c.text(x0 + 0.5 * pw, 7.0, "Minimum binder-to-triad PAE (\xc5, log scale)", size=7.0, align="center")
    c.text(10.0, y0 + 0.5 * ph, "Top-model AF3 ipTM", size=7.0, align="center", rotate90=True)

    coords: dict[str, tuple[float, float]] = {}
    for r in rows:
        did = r["design_id"]
        px = map_x(float(r["min_hotspot_pae"]))
        py = map_y(float(r["iptm"]))
        coords[did] = (px, py)
        rgb = GROUP_RGB.get(r["status"], (0.3, 0.3, 0.3))
        tri = int(r["triad_contacts"])

        if tri == 3:
            c.set_fill(*rgb)
            c.set_stroke(1.0, 1.0, 1.0, lw=0.5, dash="[] 0")
            c.circle(px, py, 3.0, mode="B")
        elif tri == 2:
            c.set_fill(1.0, 1.0, 1.0)
            c.set_stroke(*rgb, lw=1.2, dash="[] 0")
            c.rect(px - 2.8, py - 2.8, 5.6, 5.6, mode="B")
        else:
            c.set_fill(1.0, 1.0, 1.0)
            c.set_stroke(*rgb, lw=1.2, dash="[] 0")
            c.diamond(px, py, 3.0, mode="B")

    labels = [
        ("DP4_15527", "DP4_15527", 24.0, 2.0, "left"),
        ("DP4_26648", "DP4_26648", 24.0, 3.5, "left"),
        ("DP4_28420", "DP4_28420 (2/3)", 7.0, -14.0, "left"),
        ("DP4_34467", "DP4_34467", 7.5, 6.0, "left"),
        ("DP4_28458", "DP4_28458", 7.5, -7.0, "left"),
        ("DP4_33228", "DP4_33228", -9.0, 8.0, "right"),
        ("DP4_30043", "DP4_30043 (1/3)", -10.0, -13.0, "right"),
    ]
    c.set_stroke(0.52, 0.56, 0.61, lw=0.5, dash="[] 0")
    for did, txt, dx, dy, aln in labels:
        if did not in coords:
            continue
        px, py = coords[did]
        tx, ty = px + dx, py + dy
        c.line(px, py, tx + (-1.5 if aln == "left" else 1.8), ty + 2.0)
        c.text(tx, ty, txt, size=5.6, rgb=(0.16, 0.19, 0.23), align=aln)

    c.save(out_pdf)


def draw_fig1b_ensemble_convergence(rows: list[dict[str, str]], out_pdf: Path) -> None:
    """Figure 1B: Worst-sample ipTM vs. worst-case 15-sample pose RMSD (log scale)."""
    c = PdfCanvas(250.0, 204.0)
    x0, y0, pw, ph = 38.0, 32.0, 200.0, 146.0

    c.text(4.0, 190.0, "B. 15-Sample Ensemble Reproducibility (3 Seeds x 5)", size=8.0, bold=True)

    log_min, log_max = math.log10(0.36), math.log10(68.0)
    y_min, y_max = 0.06, 1.055

    def map_x(v: float) -> float:
        lv = math.log10(max(0.36, min(68.0, v)))
        return x0 + pw * (lv - log_min) / (log_max - log_min)

    def map_y(v: float) -> float:
        return y0 + ph * (max(y_min, min(y_max, v)) - y_min) / (y_max - y_min)

    zx1 = map_x(2.0)
    zy0 = map_y(0.75)
    c.set_fill(0.945, 0.978, 0.958)
    c.rect(x0, zy0, zx1 - x0, y0 + ph - zy0, mode="f")

    c.set_stroke(0.68, 0.75, 0.71, lw=0.65, dash="[3 2] 0")
    c.line(zx1, y0, zx1, y0 + ph)
    c.line(x0, zy0, x0 + pw, zy0)
    c.text(x0 + 4.0, y0 + ph - 9.0, "32/38 converged", size=5.8, bold=True, rgb=(0.18, 0.42, 0.30))

    c.set_stroke(0.25, 0.28, 0.33, lw=0.7, dash="[] 0")
    c.rect(x0, y0, pw, ph, mode="S")

    for xt in (0.5, 1.0, 2.0, 5.0, 15.0, 50.0):
        px = map_x(xt)
        c.line(px, y0, px, y0 - 3.0)
        lbl = f"{xt:.1f}" if xt < 1.0 else f"{int(xt)}"
        c.text(px, y0 - 10.5, lbl, size=6.4, align="center", rgb=(0.22, 0.25, 0.30))

    for yt in (0.15, 0.35, 0.55, 0.75, 0.95):
        py = map_y(yt)
        c.line(x0 - 3.0, py, x0, py)
        c.text(x0 - 5.0, py - 2.2, f"{yt:.2f}", size=6.4, align="right", rgb=(0.22, 0.25, 0.30))

    c.text(x0 + 0.5 * pw, 7.0, "Maximum 15-sample pose RMSD (\xc5, log scale)", size=7.0, align="center")
    c.text(10.0, y0 + 0.5 * ph, "Minimum ipTM across 15 samples", size=7.0, align="center", rotate90=True)

    coords: dict[str, tuple[float, float]] = {}
    for r in rows:
        did = r["design_id"]
        px = map_x(float(r["pose_rmsd_to_top_max"]))
        py = map_y(float(r["iptm_min"]))
        coords[did] = (px, py)
        rgb = GROUP_RGB.get(r["status"], (0.3, 0.3, 0.3))
        tri = int(r["triad_contacts"])

        if tri == 3:
            c.set_fill(*rgb)
            c.set_stroke(1.0, 1.0, 1.0, lw=0.5, dash="[] 0")
            c.circle(px, py, 3.0, mode="B")
        elif tri == 2:
            c.set_fill(1.0, 1.0, 1.0)
            c.set_stroke(*rgb, lw=1.2, dash="[] 0")
            c.rect(px - 2.8, py - 2.8, 5.6, 5.6, mode="B")
        else:
            c.set_fill(1.0, 1.0, 1.0)
            c.set_stroke(*rgb, lw=1.2, dash="[] 0")
            c.diamond(px, py, 3.0, mode="B")

    labels = [
        ("DP4_14464", "DP4_14464", 9.0, -5.0, "left"),
        ("DP4_28458", "DP4_28458 (min 0.69)", 8.5, -6.0, "left"),
        ("DP4_26648", "DP4_26648 (10/15)", -10.0, -2.0, "right"),
        ("DP4_28420", "DP4_28420 (0/15 3/3)", -11.0, 9.0, "right"),
        ("DP4_33228", "DP4_33228", -10.0, 8.0, "right"),
        ("DP4_30043", "DP4_30043 (1/3)", -11.0, 9.0, "right"),
        ("DP4_34467", "DP4_34467 (1 outlier)", -11.0, -13.0, "right"),
    ]
    c.set_stroke(0.52, 0.56, 0.61, lw=0.5, dash="[] 0")
    for did, txt, dx, dy, aln in labels:
        if did not in coords:
            continue
        px, py = coords[did]
        tx, ty = px + dx, py + dy
        c.line(px, py, tx + (-1.5 if aln == "left" else 1.8), ty + 2.0)
        c.text(tx, ty, txt, size=5.6, rgb=(0.16, 0.19, 0.23), align=aln)

    c.save(out_pdf)


def draw_fig2a_plddt_profile(meta: dict, out_pdf: Path) -> None:
    """Figure 2A: Per-residue Chain A CA pLDDT across HB3VAR03 468-719."""
    c = PdfCanvas(250.0, 204.0)
    x0, y0, pw, ph = 36.0, 32.0, 202.0, 146.0

    c.text(4.0, 190.0, "A. Antigen pLDDT Along the 252-aa Construct", size=8.0, bold=True)

    prof = meta["residue_plddt_profile"]
    r_min, r_max = 468.0, 719.0
    y_min, y_max = 20.0, 100.0

    def map_x(res: float) -> float:
        return x0 + pw * (res - r_min) / (r_max - r_min)

    def map_y(val: float) -> float:
        return y0 + ph * (max(y_min, min(y_max, val)) - y_min) / (y_max - y_min)

    # Shade upstream N-terminal tail (468-501) and EB/EBS pocket (648-678)
    x_core = map_x(501.5)
    c.set_fill(0.965, 0.968, 0.976)
    c.rect(x0, y0, x_core - x0, ph, mode="f")

    x_eb0, x_eb1 = map_x(648.0), map_x(678.0)
    c.set_fill(0.992, 0.968, 0.910)
    c.rect(x_eb0, y0, x_eb1 - x_eb0, ph, mode="f")

    # Min-max envelope polygon
    env_top = [(map_x(p["hb3_res"]), map_y(p["plddt_max"])) for p in prof]
    env_bot = [(map_x(p["hb3_res"]), map_y(p["plddt_min"])) for p in reversed(prof)]
    c.set_fill(0.85, 0.89, 0.94)
    c.polygon(env_top + env_bot, mode="f")

    # Interquartile Q25-Q75 band
    iqr_top = [(map_x(p["hb3_res"]), map_y(p["plddt_q75"])) for p in prof]
    iqr_bot = [(map_x(p["hb3_res"]), map_y(p["plddt_q25"])) for p in reversed(prof)]
    c.set_fill(0.62, 0.73, 0.86)
    c.polygon(iqr_top + iqr_bot, mode="f")

    # Median line
    med_pts = [(map_x(p["hb3_res"]), map_y(p["plddt_median"])) for p in prof]
    c.set_stroke(0.14, 0.32, 0.58, lw=1.25, dash="[] 0")
    c.polyline(med_pts)

    # Boundary lines
    c.set_stroke(0.55, 0.25, 0.22, lw=0.75, dash="[3 2] 0")
    c.line(x_core, y0, x_core, y0 + ph)

    c.set_stroke(0.72, 0.75, 0.80, lw=0.55, dash="[2.5 2] 0")
    c.line(x0, map_y(70.0), x0 + pw, map_y(70.0))

    c.text(x0 + 2.5, y0 + 13.5, "Tail", size=5.6, bold=True, rgb=(0.45, 0.22, 0.20))
    c.text(x0 + 2.5, y0 + 6.5, "468-501", size=5.0, rgb=(0.45, 0.22, 0.20))
    c.text(x_core + 4.5, y0 + 8.0, "Folded CIDRalpha1.4 core (502-719)", size=5.7, bold=True, rgb=(0.16, 0.28, 0.46))
    c.text(0.5 * (x_eb0 + x_eb1), y0 + 18.0, "EB/EBS", size=5.5, bold=True, align="center", rgb=(0.56, 0.38, 0.08))
    c.text(0.5 * (x_eb0 + x_eb1), y0 + 11.5, "648-678", size=5.1, align="center", rgb=(0.56, 0.38, 0.08))

    c.set_stroke(0.25, 0.28, 0.33, lw=0.7, dash="[] 0")
    c.rect(x0, y0, pw, ph, mode="S")

    for xt in (470, 502, 550, 600, 650, 700):
        px = map_x(float(xt))
        c.line(px, y0, px, y0 - 3.0)
        c.text(px, y0 - 10.5, str(xt), size=6.2, align="center", rgb=(0.22, 0.25, 0.30))

    for yt in (20, 40, 60, 70, 80, 100):
        py = map_y(float(yt))
        c.line(x0 - 3.0, py, x0, py)
        c.text(x0 - 5.0, py - 2.2, str(yt), size=6.2, align="right", rgb=(0.22, 0.25, 0.30))

    c.text(x0 + 0.5 * pw, 7.0, "HB3VAR03 antigen residue number (468 to 719)", size=7.0, align="center")
    c.text(10.0, y0 + 0.5 * ph, "Chain A C-alpha pLDDT", size=7.0, align="center", rotate90=True)

    c.save(out_pdf)


def draw_fig2b_core_vs_tail_contacts(rows: list[dict[str, str]], out_pdf: Path) -> None:
    """Figure 2B: Folded-domain heavy-atom contacts (502-719) vs. upstream tail contacts (468-501)."""
    c = PdfCanvas(250.0, 204.0)
    x0, y0, pw, ph = 38.0, 32.0, 200.0, 146.0

    c.text(4.0, 190.0, "B. Folded-Domain vs. Upstream Tail Contacts (<4.5 \xc5)", size=8.0, bold=True)

    xmin, xmax = -1.0, 18.5
    ymin, ymax = 5.0, 28.0

    def map_x(v: float) -> float:
        return x0 + pw * (max(xmin, min(xmax, v)) - xmin) / (xmax - xmin)

    def map_y(v: float) -> float:
        return y0 + ph * (max(ymin, min(ymax, v)) - ymin) / (ymax - ymin)

    # Highlight x = 0 pure folded-core column
    c.set_stroke(0.72, 0.76, 0.82, lw=0.6, dash="[2.5 2] 0")
    c.line(map_x(0.0), y0, map_x(0.0), y0 + ph)

    # Diagonal y = x reference (equal core and tail contacts)
    c.set_stroke(0.78, 0.62, 0.60, lw=0.6, dash="[3 2] 0")
    c.line(map_x(5.0), map_y(5.0), map_x(18.5), map_y(18.5))
    c.text(map_x(17.9), map_y(19.0), "core = tail", size=5.5, align="right", rgb=(0.55, 0.28, 0.25))

    c.set_stroke(0.25, 0.28, 0.33, lw=0.7, dash="[] 0")
    c.rect(x0, y0, pw, ph, mode="S")

    for xt in (0, 4, 8, 12, 16):
        px = map_x(float(xt))
        c.line(px, y0, px, y0 - 3.0)
        c.text(px, y0 - 10.5, str(xt), size=6.4, align="center", rgb=(0.22, 0.25, 0.30))

    for yt in (6, 10, 14, 18, 22, 26):
        py = map_y(float(yt))
        c.line(x0 - 3.0, py, x0, py)
        c.text(x0 - 5.0, py - 2.2, str(yt), size=6.4, align="right", rgb=(0.22, 0.25, 0.30))

    c.text(x0 + 0.5 * pw, 7.0, "Upstream N-terminal tail residues contacted (468-501)", size=7.0, align="center")
    c.text(10.0, y0 + 0.5 * ph, "Folded-domain residues contacted (502-719)", size=7.0, align="center", rotate90=True)

    # Small deterministic jitter only when exact integer pairs collide
    seen_counts: dict[tuple[int, int], int] = {}
    coords: dict[str, tuple[float, float]] = {}
    for r in rows:
        did = r["design_id"]
        nx = int(r["nterm_contacts_45A"])
        ny = int(r["core_contacts_45A"])
        k = seen_counts.get((nx, ny), 0)
        seen_counts[(nx, ny)] = k + 1
        jx = 0.24 * ((k % 3) - 1) if k > 0 else 0.0
        jy = 0.28 * ((k // 3) - 0.5) if k > 0 else 0.0

        px = map_x(nx + jx)
        py = map_y(ny + jy)
        coords[did] = (px, py)
        rgb = GROUP_RGB.get(r["status"], (0.3, 0.3, 0.3))
        is_conv = int(r["is_converged"]) == 1

        if not is_conv:
            c.set_stroke(0.45, 0.48, 0.54, lw=0.7, dash="[] 0")
            c.circle(px, py, 4.6, mode="S")

        c.set_fill(*rgb)
        c.set_stroke(1.0, 1.0, 1.0, lw=0.5, dash="[] 0")
        c.circle(px, py, 3.0, mode="B")

    labels = [
        ("DP4_14411", "DP4_14411", 7.0, 3.0, "left"),
        ("DP4_18608", "DP4_18608", 7.0, 3.0, "left"),
        ("DP4_14981", "DP4_14981", 9.0, 7.0, "left"),
        ("DP4_14487", "DP4_14487", 18.0, 5.0, "left"),
        ("DP4_14464", "DP4_14464 (0 tail)", 8.5, -9.0, "left"),
        ("DP4_26205", "DP4_26205", -7.0, -16.0, "right"),
        ("DP4_25800", "DP4_25800 (8 core, 15 tail)", -10.0, -2.0, "right"),
    ]
    c.set_stroke(0.52, 0.56, 0.61, lw=0.5, dash="[] 0")
    for did, txt, dx, dy, aln in labels:
        if did not in coords:
            continue
        px, py = coords[did]
        tx, ty = px + dx, py + dy
        c.line(px, py, tx + (-1.5 if aln == "left" else 1.8), ty + 2.0)
        c.text(tx, ty, txt, size=5.5, rgb=(0.16, 0.19, 0.23), align=aln)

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


def plan_panel_pages(rows: list[dict[str, str]], start_page: int = 5) -> tuple[list[dict], dict[str, int]]:
    """Group the 38 designs by the three experimental PepSeq callout categories (6 panels per portrait page)."""
    group_specs = [
        (
            "breadth_CIDRa1.4+>=3of5",
            r"Cross-Variant Breadth Callouts (\texttt{Breadth $\ge$ 3/5}, $n = 18$)",
            r"Selected for binding CIDR$\alpha$1.4 plus at least 3 of 5 additional CIDR variants in PepSeq",
        ),
        (
            "topFC_CIDRa1.4",
            r"Top Fold-Change CIDR$\alpha$1.4 Callouts ($n = 10$)",
            r"Selected for highest PepSeq fold change on HB3VAR03 CIDR$\alpha$1.4 (3/3 hotspot triad conserved)",
        ),
        (
            "topFC_CIDRa1.1",
            r"Top Fold-Change CIDR$\alpha$1.1 Callouts ($n = 10$)",
            r"Selected for highest PepSeq fold change on CIDR$\alpha$1.1 (0/3 hotspot triad conserved: L/Y/K)",
        ),
    ]

    pages: list[dict] = []
    for key, heading, sub in group_specs:
        items = [r for r in rows if r["status"] == key]
        total_g = len(items)
        for pos in range(0, total_g, 6):
            chunk = items[pos : pos + 6]
            pages.append(
                {
                    "status_key": key,
                    "heading": heading,
                    "subtitle": f"{sub} (designs {pos + 1} to {pos + len(chunk)} of {total_g})",
                    "items": chunk,
                }
            )

    page_of_design: dict[str, int] = {}
    for offset, pg in enumerate(pages):
        pnum = start_page + offset
        pg["page_num"] = pnum
        for it in pg["items"]:
            page_of_design[it["design_id"]] = pnum

    return pages, page_of_design


def build_latex(
    rows: list[dict[str, str]],
    meta: dict,
    png_rel_dir: str,
) -> str:
    panel_pages, _ = plan_panel_pages(rows, start_page=5)
    label_of_design: dict[str, str] = {}
    for p_idx, pg in enumerate(panel_pages, start=1):
        lbl = f"pg:panels{p_idx}"
        pg["tex_label"] = lbl
        for it in pg["items"]:
            label_of_design[it["design_id"]] = lbl

    cat_specs = [
        ("breadth_CIDRa1.4+>=3of5", r"Breadth $\ge$ 3/5"),
        ("topFC_CIDRa1.4", r"Top FC CIDR$\alpha$1.4"),
        ("topFC_CIDRa1.1", r"Top FC CIDR$\alpha$1.1"),
        ("ALL", "All callouts"),
    ]
    cat_table_rows: list[str] = []
    for key, label in cat_specs:
        sub = rows if key == "ALL" else [r for r in rows if r["status"] == key]
        n_sub = len(sub)
        n_tri3 = sum(1 for r in sub if int(r["triad_contacts"]) == 3)
        n_conv = sum(1 for r in sub if int(r["is_converged"]) == 1)
        med_iptm = median_vals([float(r["iptm"]) for r in sub])
        med_hpae = median_vals([float(r["min_hotspot_pae"]) for r in sub])
        med_rmsd = median_vals([float(r["pose_rmsd_to_top_median"]) for r in sub])
        med_core = median_vals([float(r["core_contacts_45A"]) for r in sub])
        med_tail = median_vals([float(r["nterm_contacts_45A"]) for r in sub])
        prefix = r"\midrule " if key == "ALL" else ""
        bold_l = f"\\textbf{{{label}}}" if key == "ALL" else label
        cat_table_rows.append(
            f"{prefix}{bold_l} & {n_sub} & {n_tri3}/{n_sub} & {n_conv}/{n_sub} & "
            f"{med_iptm:.2f} & {med_hpae:.1f} & {med_rmsd:.2f} & {med_core:.0f} & {med_tail:.0f} \\\\"
        )

    r_tail = meta["r_nterm_contacts_vs_nterm_plddt"]

    lines: list[str] = [
        r"\documentclass[11pt,letterpaper]{article}",
        r"\usepackage[top=0.60in,bottom=0.60in,left=0.72in,right=0.72in]{geometry}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs}",
        r"\usepackage{amsmath}",
        r"\usepackage{array}",
        r"\usepackage{xcolor}",
        r"\usepackage[labelfont=bf,font=small,skip=5pt]{caption}",
        r"\usepackage{parskip}",
        r"\usepackage{float}",
        r"\usepackage[hidelinks]{hyperref}",
        "",
        r"\setlength{\parindent}{0pt}",
        r"\setlength{\parskip}{4.2pt}",
        r"\renewcommand{\topfraction}{0.94}",
        r"\renewcommand{\bottomfraction}{0.88}",
        r"\renewcommand{\textfraction}{0.05}",
        r"\renewcommand{\floatpagefraction}{0.84}",
        "",
        r"\definecolor{cText}{rgb}{0.12,0.14,0.17}",
        r"\definecolor{cMuted}{rgb}{0.33,0.36,0.41}",
        r"\definecolor{cBorder}{rgb}{0.80,0.83,0.86}",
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
        r"\newcommand{\swatch}[1]{\raisebox{-0.14ex}{\textcolor{#1}{\rule{0.78em}{0.78em}}}}",
        r"\newcommand{\thinrule}{\par\vspace{2pt}{\color{cBorder}\hrule height 0.45pt}\vspace{4pt}}",
        r"\newcommand{\structlegend}{%",
        r"  {\scriptsize\color{cMuted}",
        r"  \swatch{cSlate}\ CIDR$\alpha$1.4 antigen\hspace{0.65em}",
        r"  \swatch{cOchre}\ EB/EBS 651--670\hspace{0.65em}",
        r"  \swatch{cCrimson}\ F655, F656, E666\hspace{0.65em}",
        r"  \swatch{cEmerald}\ Minibinder\hspace{0.65em}",
        r"  \swatch{cSage}\swatch{cCobalt}\swatch{cCoral}\ Binder contacts $<4.5$\,\AA}",
        r"}",
        "",
        r"\title{\textbf{AlphaFold3 Complex Predictions for the 38 PfEMP1 CIDR$\alpha$1.4 Callout Minibinders}\\[4pt]",
        r"\large Comparison Against Crystal Structure 8VDL Across PepSeq Callout Categories}",
        r"\author{Brandon Neff \and John Altin \\ \small TGen}",
        r"\date{December 2026}",
        "",
        r"\begin{document}",
        r"\maketitle",
        r"\vspace{-22pt}",
        "",
        r"\section{Antigen Alignment, Target Construct, and Hotspot Mapping to Crystal Structure 8VDL}",
        "",
        r"The 38 minibinders analyzed in this report are 103-residue de novo proteins generated with Latent-X against the conserved endothelial protein C receptor (EPCR) binding site of \textit{Plasmodium falciparum} HB3VAR03 PfEMP1 CIDR$\alpha$1.4 and selected for follow-up synthesis from our v2 PepSeq screen of 21,759 candidates. In crystal structure \texttt{8VDL}, broadly inhibitory human antibody C7 blocks EPCR binding by engaging the helix-kinked-helix motif spanning HB3VAR03 residues 648 to 678 (termed the EB and EBS helices), where three conserved side chains (\texttt{F655}, \texttt{F656}, and \texttt{E666}) are required for both receptor and antibody recognition. The 38 PepSeq callouts span three experimental selection groups: 18 cross-variant breadth candidates (\texttt{Breadth $\ge$ 3/5}) that bound CIDR$\alpha$1.4 plus at least three of five additional CIDR variants on the array, 10 top fold-change hits on HB3VAR03 CIDR$\alpha$1.4 itself (\texttt{Top FC CIDR$\alpha$1.4}), and 10 top fold-change hits selected on CIDR$\alpha$1.1 (\texttt{Top FC CIDR$\alpha$1.1}), a subclass variant that replaces all three \texttt{F655/F656/E666} hotspot residues with \texttt{L/Y/K}.",
        "",
        r"In our initial October 8 AlphaFold3 run (\texttt{pfemp1/af3\_callouts38}), none of the 38 complexes docked cleanly into the \texttt{8VDL} pocket because AlphaFold3 was run in single-sequence mode (\texttt{--norun\_data\_pipeline}) on both chains. Omitting a multiple sequence alignment (MSA) is appropriate for a de novo minibinder, which has no natural evolutionary homologs and folded to a median pLDDT of 84 on its own, whereas the 252-residue natural CIDR$\alpha$1.4 antigen depends on evolutionary covariation to hold its tertiary core together and collapsed to a median pLDDT of 36 to 40 without an alignment. To correct that setup, we ran AlphaFold3's sequence and template search once on the 252-residue PepSeq antigen construct (\texttt{cidra1-4-hb3var03-hb3}, spanning HB3VAR03 residues 468 to 719, offset by $-467$ from crystal \texttt{8VDL} Chain C numbering so that \texttt{F655}, \texttt{F656}, and \texttt{E666} correspond to Chain A positions 188, 189, and 199). Across 15 lone-antigen control folds, the target domain folded to a median pocket pLDDT of 96.6 and a C$\alpha$ root-mean-square deviation (RMSD) of 1.22\,\AA\ over the 31-residue EB/EBS motif relative to crystal \texttt{8VDL} Chain C. We then folded each of the 38 binder-antigen complexes across 3 random seeds and 5 diffusion samples per seed (15 predicted structures per complex) with the cached antigen MSA enabled and the minibinder chain kept alignment-free.",
        "",
        r"\section{Hotspot Engagement and 15-Sample Pose Convergence}",
        "",
        r"To evaluate whether each minibinder docks reproducibly onto the intended epitope once the antigen pocket is properly folded, we examine both the top-ranked AlphaFold3 structure and the spread across all 15 predicted samples per complex (Table~\ref{tab:categories} and Figure~\ref{fig:convergence}). For the top-ranked model, we count how many of the three \texttt{F655/F656/E666} triad residues have a heavy atom within 4.5\,\AA\ of the minibinder, alongside AlphaFold3's interface template-modeling score (\texttt{ipTM}, scaled from 0 to 1, where values above 0.80 indicate confident relative chain placement) and the minimum predicted aligned error (\texttt{PAE}, in \AA) between any minibinder residue and the three hotspot positions. Because a single best-of-15 prediction can appear confident even when alternative poses compete across seeds, we also superpose all 15 models per design onto the antigen's 31-residue EB/EBS pocket (648 to 678) and compute the minibinder C$\alpha$ pose RMSD relative to the top model, together with the lowest \texttt{ipTM} observed across the 15 samples. We classify a complex as converged when its top model contacts all three triad side chains with \texttt{ipTM} at least 0.83 and hotspot \texttt{PAE} at most 2.65\,\AA, while every one of its 15 samples stays above \texttt{ipTM} 0.75 and within 2.0\,\AA\ pose RMSD.",
        "",
        r"\vspace{-4pt}",
        r"\begin{table}[H]",
        r"  \centering",
        r"  \footnotesize",
        r"  \setlength{\tabcolsep}{4.0pt}",
        r"  \begin{tabular}{@{}lcccccccc@{}}",
        r"    \toprule",
        r"    \textbf{PepSeq Callout Group} & $n$ & \textbf{Triad} & \textbf{Converged} & \textbf{Med.} & \textbf{Triad} & \textbf{Pose} & \textbf{Core} & \textbf{Tail} \\",
        r"     & & \textbf{3/3} & \textbf{(15 samp.)} & \textbf{ipTM} & \textbf{PAE (\AA)} & \textbf{RMSD (\AA)} & \textbf{Cts} & \textbf{Cts} \\",
        r"    \midrule",
        *["    " + row for row in cat_table_rows],
        r"    \bottomrule",
        r"  \end{tabular}",
        r"  \caption{Summary of AlphaFold3 complex predictions across the three PepSeq callout categories. Triad 3/3 counts top-ranked models placing heavy atoms within 4.5\,\AA\ of all three conserved hotspot residues (\texttt{F655}, \texttt{F656}, and \texttt{E666}). Converged complexes meet \texttt{3/3} triad engagement, top-model \texttt{ipTM} $\ge 0.83$, minimum binder-to-triad \texttt{PAE} $\le 2.65$\,\AA, worst-sample \texttt{ipTM} $\ge 0.75$, and maximum 15-sample pose RMSD $\le 2.0$\,\AA. Core and tail contact columns report the median number of antigen residues within 4.5\,\AA\ inside the folded CIDR$\alpha$1.4 domain (HB3VAR03 502 to 719) versus the upstream N-terminal tail (468 to 501).}",
        r"  \label{tab:categories}",
        r"\end{table}",
        "",
        r"\vspace{-4pt}",
        r"\begin{figure}[H]",
        r"  \centering",
        r"  \begin{tabular}{@{}cc@{}}",
        r"    \includegraphics[width=0.430\textwidth]{fig1a_iptm_vs_pae.pdf} &",
        r"    \includegraphics[width=0.430\textwidth]{fig1b_ensemble_convergence.pdf}",
        r"  \end{tabular}",
        r"  \caption{Interface confidence and 15-sample pose convergence across all 38 callout complexes. Green points denote \texttt{Breadth $\ge$ 3/5} ($n=18$), blue points denote \texttt{Top FC CIDR$\alpha$1.4} ($n=10$), and orange points denote \texttt{Top FC CIDR$\alpha$1.1} ($n=10$); filled circles engage all three \texttt{F655/F656/E666} side chains, the open square (\texttt{DP4\_28420}) engages 2 of 3, and the open diamond (\texttt{DP4\_30043}) engages 1 of 3. \textbf{(A)} Top-model \texttt{ipTM} plotted against minimum binder-to-triad \texttt{PAE} on a logarithmic axis, with the shaded box marking \texttt{ipTM} $\ge 0.83$ and \texttt{PAE} $\le 2.65$\,\AA. \textbf{(B)} Lowest \texttt{ipTM} across all 15 samples plotted against maximum 15-sample minibinder pose RMSD in the \texttt{8VDL} pocket frame, isolating multi-pose splits such as \texttt{DP4\_26648} and \texttt{DP4\_28420} from the 32 strictly converged designs in the upper-left shaded region.}",
        r"  \label{fig:convergence}",
        r"\end{figure}",
        "",
        r"Restoring the antigen MSA brings 36 of the 38 top-ranked models directly onto all three \texttt{F655}, \texttt{F656}, and \texttt{E666} side chains, and every one of the 38 top models overlaps sterically with crystal Fab C7 (239 to 599 heavy-atom clashes within 2.5\,\AA). Across all 15 samples per design, 32 of the 38 complexes converge onto a single pocket geometry (17 of 18 breadth callouts, 9 of 10 \texttt{Top FC CIDR$\alpha$1.4} callouts, and 6 of 10 \texttt{Top FC CIDR$\alpha$1.1} callouts). Comparing Panels A and B of Figure~\ref{fig:convergence} shows why checking the 15-sample ensemble is informative: \texttt{DP4\_26648} scores well on its single top structure (\texttt{ipTM} 0.89, 3/3 triad), yet five of its 15 samples flip into an alternate pose up to 27.4\,\AA\ away (\texttt{min ipTM} 0.12). By contrast, the lone non-converged breadth candidate (\texttt{DP4\_28458}) maintains all three triad contacts in 15 of 15 samples within 1.37\,\AA\ maximum RMSD and falls outside the strict box only because its \texttt{ipTM} sits at 0.75. Four of the six non-converged models belong to the \texttt{Top FC CIDR$\alpha$1.1} group (\texttt{DP4\_34467}, \texttt{DP4\_28420} missing \texttt{E666}, low-confidence \texttt{DP4\_33228}, and rim-shifted \texttt{DP4\_30043}), consistent with CIDR$\alpha$1.1 lacking all three targeted hotspot side chains. It is worth keeping in mind that AlphaFold3 \texttt{ipTM} and contact counts evaluate structural complementarity rather than binding free energy, so these models verify pocket placement rather than rank dissociation constants.",
        "",
        r"\section{Separating Folded-Domain Contacts from the Upstream N-Terminal Construct Tail}",
        "",
        r"When inspecting the rendered complex structures in Section~5, a grey ribbon segment with a short $\beta$-hairpin appears behind the minibinder in some panels and floats away into solvent in others. That segment comes from the first 34 residues of the 252-residue PepSeq construct (\texttt{Chain A 1--34}, corresponding to HB3VAR03 residues 468 to 501, \texttt{PDCGVECK...KYEPPGD}), which lie upstream of the truncated \texttt{8VDL} crystal structure (567 to 719) and upstream of the folded CIDR$\alpha$1.4 expression boundary used by Reyes et al.\ (499 to 719). Plotting Chain A C$\alpha$ \texttt{pLDDT} by residue across all 38 complexes makes the domain boundary clear (Figure~\ref{fig:tail}A): residues 468 to 493 sit at low median confidence (\texttt{pLDDT} 38 to 67) with wide complex-to-complex variation, pass through a proline-glycine linker (\texttt{KYEPPGD}, 494 to 500), and then jump above \texttt{pLDDT} 90 at residue 502 (\texttt{Chain A 35}), remaining tightly folded across the rest of the CIDR$\alpha$1.4 core and the 648 to 678 EB/EBS cleft.",
        "",
        r"\vspace{-4pt}",
        r"\begin{figure}[H]",
        r"  \centering",
        r"  \begin{tabular}{@{}cc@{}}",
        r"    \includegraphics[width=0.430\textwidth]{fig2a_antigen_plddt_profile.pdf} &",
        r"    \includegraphics[width=0.430\textwidth]{fig2b_core_vs_tail_contacts.pdf}",
        r"  \end{tabular}",
        r"  \caption{Structural behavior of the upstream N-terminal tail versus the folded CIDR$\alpha$1.4 core. \textbf{(A)} Per-residue Chain A C$\alpha$ \texttt{pLDDT} across HB3VAR03 residues 468 to 719 over all 38 complexes; the dark blue curve shows the median, the medium blue band spans the 25th to 75th percentiles, and the pale blue envelope spans minimum to maximum values. The vertical dashed line at residue 502 separates the upstream tail (468 to 501, grey shading) from the folded helical core (502 to 719), and the gold band marks the EB/EBS pocket (648 to 678). \textbf{(B)} Number of heavy-atom residue contacts ($<4.5$\,\AA) made by each minibinder to the folded CIDR$\alpha$1.4 core (502 to 719, vertical axis) versus the upstream N-terminal tail (468 to 501, horizontal axis), colored by PepSeq callout group as in Figure~\ref{fig:convergence} with grey outer rings marking the six non-converged models.}",
        r"  \label{fig:tail}",
        r"\end{figure}",
        "",
        f"Whenever a minibinder leans solely into the EB/EBS groove away from residue 502, that 34-residue N-terminal tail hangs free in solvent at \\texttt{{pLDDT}} 40 to 45; whenever the outer helices of a minibinder sit near residue 502, AlphaFold3 packs the loose tail against the binder surface, raising tail \\texttt{{pLDDT}} in direct proportion to the number of tail contacts ($r = {r_tail:+.2f}$). Because the PepSeq assay expresses this exact 252-residue fragment in reducing cell-free extract, whereas residues 468 to 498 connect directly into the upstream DBL$\\alpha$ domain on intact parasite-surface PfEMP1, separating folded-domain contacts (502 to 719) from upstream tail contacts (468 to 501) provides a useful sanity check for experimental follow-up (Figure~\\ref{{fig:tail}}B). Six converged designs, including the five-of-six-variant PepSeq breadth hit \\texttt{{DP4\\_14464}} (12 folded-core contacts, 0 tail contacts) as well as \\texttt{{DP4\\_14487}}, \\texttt{{DP4\\_14981}}, \\texttt{{DP4\\_15715}}, \\texttt{{DP4\\_15354}}, and \\texttt{{DP4\\_27930}}, sit entirely inside the folded cleft without touching the upstream tail, and most other converged breadth and \\texttt{{CIDR$\\alpha$1.4}} callouts still make 14 to 26 contacts on the folded core alongside incidental tail packing. By contrast, \\texttt{{CIDR$\\alpha$1.1}} callout \\texttt{{DP4\\_25800}} makes 15 contacts to the upstream tail and only 8 to the folded domain (6 of 20 in the 651 to 670 window), making it more likely to depend on the free construct terminus.",
        "",
        r"\newpage",
        r"\section{Per-Design Metrics Across All 38 Callout Complexes}",
        "",
        r"\vspace{-4pt}",
        r"\begin{table}[H]",
        r"  \centering",
        r"  \scriptsize",
        r"  \setlength{\tabcolsep}{2.2pt}",
        r"  \renewcommand{\arraystretch}{1.08}",
        r"  \resizebox{\textwidth}{!}{%",
        r"  \begin{tabular}{@{}rrlllrrrrrrrlr@{}}",
        r"    \toprule",
        r"    \textbf{\#} & \textbf{AF3} & \textbf{Design} & \textbf{Group} & \textbf{Fold} & \textbf{Top / Min} & \textbf{Triad} & \textbf{Triad (/3)} & \textbf{Win} & \textbf{Core} & \textbf{Tail} & \textbf{Med / Max} & \textbf{15-Sample Status} & \textbf{Page} \\",
        r"     & \textbf{Rk} & & & & \textbf{ipTM} & \textbf{PAE} & \textbf{\& 15-Samp} & \textbf{(/20)} & \textbf{Cts} & \textbf{Cts} & \textbf{RMSD (\AA)} & & \\",
        r"    \midrule",
    ]

    short_group = {
        "breadth_CIDRa1.4+>=3of5": r"Breadth $\ge$3/5",
        "topFC_CIDRa1.4": r"Top FC 1.4",
        "topFC_CIDRa1.1": r"Top FC 1.1",
    }

    prev_status = None
    for r in rows:
        st = r["status"]
        if prev_status is not None and st != prev_status:
            lines.append(r"    \midrule")
        prev_status = st

        did = r["design_id"]
        cat_tex = short_group.get(st, tex_escape(st))
        fold_tex = r"$\alpha/\beta$" if r["scaffold_fold"] == "alpha/beta" else r"all-$\alpha$"
        plbl = label_of_design[did]
        iptm_pair = f"{fmt_float(r['iptm'], 2)} / {fmt_float(r['iptm_min'], 2)}"
        tri_pair = f"{r['triad_contacts']}/3 ({r['n_samples_triad3']}/15)"
        rmsd_pair = f"{fmt_float(r['pose_rmsd_to_top_median'], 2)} / {fmt_float(r['pose_rmsd_to_top_max'], 1)}"
        lines.append(
            f"    {r['panel_order']} & {r['af3_rank']} & \\textbf{{{tex_escape(did)}}} & {cat_tex} & {fold_tex} & "
            f"{iptm_pair} & {fmt_float(r['min_hotspot_pae'], 1)}\\,\\AA & {tri_pair} & "
            f"{r['design_window_contacts']}/20 & {r['core_contacts_45A']} & {r['nterm_contacts_45A']} & "
            f"{rmsd_pair} & {tex_escape(str(r['convergence_label']))} & p.\\,\\pageref{{{plbl}}} \\\\"
        )

    lines.extend(
        [
            r"    \bottomrule",
            r"  \end{tabular}}",
            r"  \caption{Complete AlphaFold3 metrics for all 38 PepSeq callout complexes, grouped by PepSeq selection category and ordered by 15-sample convergence and top-model \texttt{ipTM}. \texttt{AF3 Rk} gives the global 1D confidence rank in \texttt{callouts38\_af3\_summary.csv}; \texttt{Fold} distinguishes all-helical bundles ($n=34$) from mixed $\alpha/\beta$ scaffolds ($n=4$); \texttt{Top / Min ipTM} and \texttt{Triad (/3) \& 15-Samp} report top and worst-sample \texttt{ipTM} alongside top-model triad contacts and the count of samples contacting all three \texttt{F655/F656/E666} side chains across 3 seeds $\times$ 5 diffusion samples; \texttt{Win (/20)} counts contacted residues in the 651 to 670 target window; \texttt{Core Cts} and \texttt{Tail Cts} count contacted antigen residues ($<4.5$\,\AA) in the folded CIDR$\alpha$1.4 core (502 to 719) versus the upstream N-terminal tail (468 to 501); \texttt{Med / Max RMSD} reports the median and maximum Chain B C$\alpha$ pose RMSD across the 15 samples relative to the top model after superposing Chain A on EB/EBS residues 648 to 678.}",
            r"  \label{tab:all38}",
            r"\end{table}",
        ]
    )

    # Pages 5..11: Portrait 2x3 grids of large zoomed interface renders grouped by PepSeq callout category
    first_panel_page = True
    for pg in panel_pages:
        items = pg["items"]
        lines.append(r"\newpage")
        if first_panel_page:
            lines.append(r"\section{Predicted Complex Structures Grouped by PepSeq Callout Category}")
            lines.append(r"\vspace{-4pt}")
            first_panel_page = False

        lines.extend(
            [
                r"\phantomsection\label{" + pg["tex_label"] + r"}",
                r"{\normalsize\textbf{" + pg["heading"] + r"}}\\[1.5pt]",
                r"{\scriptsize\color{cMuted}" + pg["subtitle"] + r"}\\[2pt]",
                r"\structlegend",
                r"\thinrule",
                r"\begin{center}",
                r"\setlength{\tabcolsep}{4.5pt}",
                r"\setlength{\fboxsep}{4.0pt}",
                r"\renewcommand{\arraystretch}{1.0}",
                r"\begin{tabular}{@{}cc@{}}",
            ]
        )

        card_w = "3.30in"
        img_w = "3.14in"
        img_h = "2.10in"

        for r_off in range(0, len(items), 2):
            r_chunk = items[r_off : r_off + 2]
            cells: list[str] = []
            for r in r_chunk:
                did = r["design_id"]
                p_ord = r["panel_order"]
                af3_rk = r["af3_rank"]
                png_file = f"{png_rel_dir}/{did}.png"
                iptm_s = fmt_float(r["iptm"], 2)
                iptm_min_s = fmt_float(r["iptm_min"], 2)
                tri_s = f"{r['triad_contacts']}/3 ({r['n_samples_triad3']}/15)"
                rmsd_s = fmt_float(r["pose_rmsd_to_top_median"], 2)
                cts_s = f"core/tail {r['core_contacts_45A']}/{r['nterm_contacts_45A']}"
                status_note = "" if int(r["is_converged"]) == 1 else f"\\ \\ {{\\scriptsize\\color{{cCrimson}}[{tex_escape(str(r['convergence_label']))}]}}"

                meta_line1 = (
                    f"ipTM {iptm_s} (min {iptm_min_s})\\hspace{{0.55em}}|\\hspace{{0.55em}}"
                    f"triad {tri_s}"
                )
                meta_line2 = (
                    f"med pose RMSD {rmsd_s}\\,\\AA\\hspace{{0.55em}}|\\hspace{{0.55em}}{cts_s}"
                )

                cell = (
                    r"\fcolorbox{cBorder}{white}{\parbox[t]{" + card_w + r"}{\centering"
                    r"\vspace{1pt}"
                    r"{\small\textbf{" + tex_escape(did) + r"}"
                    r"\ \ {\scriptsize\color{cMuted}(panel " + str(p_ord) + r", AF3 \#" + str(af3_rk) + r")}"
                    + status_note + r"}\\[1.5pt]"
                    r"{\scriptsize\color{cMuted}" + meta_line1 + r"}\\[-1pt]"
                    r"{\scriptsize\color{cMuted}" + meta_line2 + r"}\\[3pt]"
                    r"\includegraphics[width=" + img_w + r",height=" + img_h + r",keepaspectratio]{" + png_file + r"}"
                    r"\vspace{1pt}}}"
                )
                cells.append(cell)
            while len(cells) < 2:
                cells.append(r"\parbox[t]{\dimexpr" + card_w + r"+2\fboxsep+2\fboxrule\relax}{\mbox{}}")
            lines.append(" & ".join(cells) + r" \\[7pt]")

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

    cluster_script = base_dir / "scripts" / "cluster_binding_modes.py"
    if not args.modes_csv.exists() or not args.modes_json.exists():
        subprocess.run([sys.executable, str(cluster_script)], check=True)

    rows = list(csv.DictReader(args.modes_csv.open(newline="")))
    if len(rows) != 38:
        raise SystemExit(f"Expected 38 rows in {args.modes_csv}, found {len(rows)}")
    meta = json.loads(args.modes_json.read_text())
    if "residue_plddt_profile" not in meta:
        subprocess.run([sys.executable, str(cluster_script)], check=True)
        rows = list(csv.DictReader(args.modes_csv.open(newline="")))
        meta = json.loads(args.modes_json.read_text())

    args.png_dir.mkdir(parents=True, exist_ok=True)
    missing_dats = [r["design_id"] for r in rows if not (args.dat_dir / f"{r['design_id']}.dat").exists()]
    if missing_dats:
        raise SystemExit(f"Missing {len(missing_dats)} Tachyon .dat scenes in {args.dat_dir}: {missing_dats[:5]}")

    print(f"Checking {len(rows)} Tachyon renders ({args.width}x{args.height}, AA={args.aasamples})...")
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
            for r in rows
        ]
        for fut in as_completed(futs):
            fut.result()

    tex_dir = work_dir / "panels_tex"
    tex_dir.mkdir(parents=True, exist_ok=True)

    draw_fig1a_top_confidence(rows, tex_dir / "fig1a_iptm_vs_pae.pdf")
    draw_fig1b_ensemble_convergence(rows, tex_dir / "fig1b_ensemble_convergence.pdf")
    draw_fig2a_plddt_profile(meta, tex_dir / "fig2a_antigen_plddt_profile.pdf")
    draw_fig2b_core_vs_tail_contacts(rows, tex_dir / "fig2b_core_vs_tail_contacts.pdf")

    png_rel_dir = Path(os.path.relpath(args.png_dir.resolve(), tex_dir.resolve())).as_posix()
    tex_path = tex_dir / "callouts38_8vdl_complex_panels.tex"
    tex_path.write_text(build_latex(rows, meta, png_rel_dir))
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
