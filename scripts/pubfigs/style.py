#!/usr/bin/env python3
"""Rebuild the manuscript plates and their source/checksum manifest.

Run from any directory with the project Python environment. Layout coordinates
are physical points measured from the top left of the final printed page.
"""

import hashlib
import json
import re
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from PIL import Image
from pypubfigs import friendly_pal, theme_simple

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.analyze_fniii_inflation import student_t_two_sided_pvalue
from analysis.analyze_rnaseq_expression import run_within_study_de_python

DATA = ROOT / "data/analysis"
OUT = ROOT / "figures"
WIDTH_IN = 183 / 25.4
W = WIDTH_IN * 72
DPI = 300
# Locked manuscript key. Tier symbols encode identity, not significance.
# In 5B only, hollow centers denote tests that did not pass BH correction.
# Palette credit: Steenwyk & Rokas (2021), doi:10.1128/MRA.00871-21.
ITO = friendly_pal("ito_seven")
BLUE, _, OCHRE = friendly_pal("contrast_three")
NAVY, WINE, GOLD = "#041840", "#993052", "#BD820E"  # Iris deep_three
JADE = "#09695D"
INK, GRAY, MID, LIGHT, PALE = "#17283B", "#46576A", "#889BAE", "#CFD9E3", "#EFF4F8"
WHITE = "#FFFFFF"
T1, LINK, SARC, AMB, T3, NON = TIERS = [
    "Tier1_Surface_Secreted_Adhesin",
    "Tier2_Intracellular_Adhesome_Linker",
    "Tier2_Sarcomeric_Signaling_FNIII_Ig",
    "Ambiguous_Incomplete",
    "Tier3_Homology_Only_Unconfirmed",
    "Non_Adhesin",
]
TC = dict(zip(TIERS, [ITO[0], NAVY, ITO[1], OCHRE, "#B4C3CF", "#E2E9EF"]))
TM = dict(zip(TIERS, ["o", "s", "D", "^", "v", "h"]))
TN = dict(
    zip(
        TIERS,
        [
            "T1: Surface / secreted",
            "T2: Intracellular linker",
            "T2: Sarcomeric / signaling",
            "Ambiguous / incomplete",
            "T3: Homology only",
            "Non-adhesin",
        ],
    )
)
AC = dict(wbps18=NAVY, mexico=JADE, huancayo=WINE, puno_huancayo=GOLD)
AM = dict(zip(AC, ["o", "s", "D", "^"]))
AN = dict(zip(AC, ["WBPS18", "Mexico", "Huancayo", "Puno/Huancayo"]))
PROJECTS = {
    "PRJNA1108604": (JADE, "o"),
    "PRJNA1218421": (BLUE, "s"),
    "PRJNA733169": (WINE, "D"),
}
TOPO = dict(
    Secreted="#253559",
    Secreted_TM="#D6B35F",
    Transmembrane="#528B87",
    Intracellular="#CBD4DE",
    Ambiguous=WINE,
)
TOPO_MARK = dict(zip(TOPO, ["o", "s", "D", "^", "v"]))
HEAT = LinearSegmentedColormap.from_list(
    "expression", friendly_pal("cividis_eight")[::-1]
)
theme_simple(base_size=8)
mpl.rcParams.update(
    {
        "font.family": ["Liberation Sans", "DejaVu Sans"],
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.size": 8,
        "text.color": INK,
        "axes.labelsize": 9,
        "axes.labelcolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": GRAY,
        "axes.linewidth": 0.7,
        "axes.axisbelow": True,
        "grid.linestyle": "--",
        "grid.alpha": 0.25,
        "grid.linewidth": 0.55,
        "grid.color": MID,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "legend.fontsize": 7.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
    }
)
MASTER = "master_integrated_adhesome_catalog.csv"
AUDIT = "assembly_audit_all_proteome/assembly_qc_summary.csv"
CAL = "rnaseq_deseq2_cal10/"
STRICT = "rnaseq_deseq2_strict30/"
PAIR = "PRJNA1108604_scolex_vs_vesicular_wall_paired"
SOURCES = set()
MANIFEST = {}


def source(name):
    path = DATA / name
    SOURCES.add(path)
    return path


def csv(name, **kwargs):
    return pd.read_csv(source(name), **kwargs)


def metadata(name):
    return json.loads(source(name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def family(name):
    return name.replace("Pleckstrin Homology Domain", "PH domain").replace(
        "GPCr", "GPCR"
    )


def sci(value):
    if value >= 0.001:
        return f"{value:.3f}"
    base, exp = f"{value:.1e}".split("e")
    return (
        base
        + " × 10"
        + str(int(exp)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    )


def scale(x, width, lo, hi):
    return lambda n: x + width * (n - lo) / (hi - lo)


def correlation_pvalue(r, n):
    """Two-sided t test for Pearson r or the large-sample Spearman approximation."""
    df = n - 2
    return student_t_two_sided_pvalue(r * np.sqrt(df / (1 - r**2)), df)


class Plate:
    def __init__(self, height):
        self.h = height
        self.fig = plt.figure(figsize=(WIDTH_IN, height / 72), dpi=DPI)

    def pos(self, x, y):
        return x / W, 1 - y / self.h

    def ax(self, x, y, w, h):
        return self.fig.add_axes([*self.pos(x, y + h), w / W, h / self.h])

    def text(self, x, y, s, align="left", color=INK, bold=False, size=8, **kw):
        return self.fig.text(
            *self.pos(x, y),
            str(s),
            ha=align,
            va="center",
            color=color,
            weight="bold" if bold else "normal",
            fontsize=size,
            zorder=9,
            **kw,
        )

    def panel(self, y, letter, title, x=12):
        self.text(x, y, letter, bold=True, size=12)
        self.text(x + 18, y, title, bold=True, size=10.5)

    def note(self, y, s, x=12, **kw):
        self.text(x, y, s, color=GRAY, size=7.5, **kw)

    def rect(self, x, y, w, h, c, z=2, edge="none", lw=0.45, hatch=None):
        self.fig.add_artist(
            Rectangle(
                self.pos(x, y + h / 2),
                w / W,
                h / self.h,
                transform=self.fig.transFigure,
                facecolor=c,
                edgecolor=edge,
                linewidth=lw,
                hatch=hatch,
                zorder=z,
            )
        )

    def line(self, x, y, x2, y2, c=LIGHT, lw=0.7, ls="-", alpha=1, z=3):
        a, b = self.pos(x, y)
        d, e = self.pos(x2, y2)
        self.fig.add_artist(
            Line2D(
                [a, d],
                [b, e],
                transform=self.fig.transFigure,
                color=c,
                lw=lw,
                ls=ls,
                alpha=alpha,
                zorder=z,
                solid_capstyle="butt",
            )
        )

    def dot(self, x, y, c, marker="o", size=5, edge=WHITE, mew=0.55, z=7):
        a, b = self.pos(x, y)
        self.fig.add_artist(
            Line2D(
                [a],
                [b],
                marker=marker,
                ms=size,
                mfc=c,
                mec=edge,
                mew=mew,
                ls="none",
                transform=self.fig.transFigure,
                zorder=z,
            )
        )

    def key(self, x, y, c, s, marker="s", edge=WHITE):
        self.dot(x + 3, y, c, marker, 7, edge)
        self.text(x + 10, y, s)

    def headers(self, y, items):
        for x, s in items:
            self.text(x, y, s, "center", GRAY, True)

    def grid(self, f, ticks, top, bottom):
        for n in ticks:
            self.line(f(n), top, f(n), bottom, MID, 0.6, "--", 0.35)

    def axis(self, f, ticks, top, bottom, fmt=str, limits=None):
        if top is not None:
            self.grid(f, ticks, top, bottom)
        lo, hi = limits or (ticks[0], ticks[-1])
        self.line(f(lo), bottom, f(hi), bottom, GRAY, 0.65)
        for n in ticks:
            self.line(f(n), bottom, f(n), bottom + 2.5, GRAY, 0.65)
            self.text(f(n), bottom + 9, fmt(n), "center", GRAY)

    def whisker(self, f, lo, hi, y, color, left=None, cap=2.1):
        clipped = left is not None and lo < left
        x = f(left if clipped else lo)
        self.line(x, y, f(hi), y, color, 1)
        self.line(f(hi), y - cap, f(hi), y + cap, color)
        if clipped:
            for dy in (-cap, cap):
                self.line(x, y, x + 3, y + dy, color, 0.9)
        else:
            self.line(x, y - cap, x, y + cap, color)

    def colorbar(self, x, y, w, maximum, cmap=HEAT):
        for i in range(120):
            self.rect(x + w * i / 120, y, w / 120 + 0.05, 7, cmap(i / 119))
        for fraction in (0, 0.5, 1):
            value = fraction * maximum
            label = "1.0" if maximum == 1 and fraction == 1 else f"{value:g}"
            self.line(x + w * fraction, y + 3.5, x + w * fraction, y + 5.5, GRAY)
            self.text(x + w * fraction, y + 11, label, "center", size=7.5)

    def stack(self, x, y, w, h, values, colors):
        # Draw separators inside adjacent segments. Preserve even the narrowest
        # nonzero category and never invent width for a zero.
        widths = np.array(values) * w / sum(values)
        previous = 0
        for width, c in zip(widths, colors, strict=True):
            if width > 0:
                self.rect(x, y, width, h, c)
                if previous:
                    self.line(
                        x,
                        y - h / 2,
                        x,
                        y + h / 2,
                        WHITE,
                        min(0.8, 0.35 * min(previous, width)),
                        z=4,
                    )
                previous = width
                x += width

    def assembly(self, y, k):
        self.key(12, y, AC[k], AN[k], AM[k])

    def tier(self, x, y, t):
        self.dot(x + 3, y, TC[t], TM[t], 7, GRAY if t in (NON, T3) else WHITE)
        self.text(x + 11, y, TN[t])

    def check(self):
        """Catch clipping and text collisions at final export resolution."""
        self.fig.canvas.draw()
        renderer = self.fig.canvas.get_renderer()
        boxes = []
        labels = list(self.fig.texts)
        for ax in self.fig.axes:
            labels.extend(ax.texts)
            for axis in (ax.xaxis, ax.yaxis):
                labels.append(axis.label)
                lo, hi = sorted(axis.get_view_interval())
                labels.extend(
                    tick.label1
                    for tick in axis.get_major_ticks()
                    if lo <= tick.get_loc() <= hi
                )
        for obj in labels:
            if not obj.get_visible() or not obj.get_text().strip():
                continue
            b = obj.get_window_extent(renderer)
            if b.width <= 0 or b.height <= 0:
                continue
            if not self.fig.bbox.contains(b.x0, b.y0) or not self.fig.bbox.contains(
                b.x1, b.y1
            ):
                raise ValueError(f"Clipped label: {obj.get_text()}")
            for prior, box in boxes:
                if b.overlaps(box):
                    raise ValueError(
                        f"Overlapping labels: {prior!r}, {obj.get_text()!r}"
                    )
            boxes.append((obj.get_text(), b))

    def save(self, name):
        self.check()
        files = {}
        for ext in ("png", "pdf"):
            path = OUT / f"{name}.{ext}"
            options = (
                {"metadata": {"CreationDate": None, "ModDate": None}}
                if ext == "pdf"
                else {}
            )
            self.fig.savefig(path, dpi=DPI, **options)
            files[path.name] = {"bytes": path.stat().st_size, "sha256": sha(path)}
        with Image.open(OUT / f"{name}.png") as im:
            pixels = im.size
        MANIFEST[name] = {
            "inches": [WIDTH_IN, self.h / 72],
            "pixels": pixels,
            "dpi": DPI,
            "sources": {str(p.relative_to(ROOT)): sha(p) for p in sorted(SOURCES)},
            "files": files,
        }
        SOURCES.clear()
        plt.close(self.fig)
        print(name, pixels, [v["bytes"] for v in files.values()])


