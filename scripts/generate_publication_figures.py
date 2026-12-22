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

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from analysis.analyze_fniii_inflation import student_t_two_sided_pvalue

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/analysis"
OUT = ROOT / "figures"
WIDTH_IN = 7.2
W = WIDTH_IN * 72
DPI = 300
# Keep evidence-tier colors separate from assembly, study and measurement keys.
NAVY, TEAL, RUST, GOLD = "#1B365D", "#2A7B88", "#C04A2B", "#C68B2C"
BLUE, JADE, CLAY, OCHRE = "#39577D", "#24796D", "#AE5947", "#AE792E"
INK, GRAY, MID, LIGHT, PALE = "#182C40", "#4A5568", "#93A4B6", "#D6E0E9", "#F1F5F8"
WHITE = "#FFFFFF"
T1, LINK, SARC, AMB, T3, NON = TIERS = [
    "Tier1_Surface_Secreted_Adhesin",
    "Tier2_Intracellular_Adhesome_Linker",
    "Tier2_Sarcomeric_Signaling_FNIII_Ig",
    "Ambiguous_Incomplete",
    "Tier3_Homology_Only_Unconfirmed",
    "Non_Adhesin",
]
TC = dict(zip(TIERS, [TEAL, NAVY, RUST, GOLD, "#A0AEC0", "#DDE5ED"]))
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
AC = dict(wbps18=BLUE, mexico=JADE, huancayo=CLAY, puno_huancayo=OCHRE)
AN = dict(zip(AC, ["WBPS18", "Mexico", "Huancayo", "Puno / Huancayo"]))
TOPO = dict(
    Secreted="#2D6A4F",
    Secreted_TM="#74A892",
    Transmembrane="#5B5F97",
    Intracellular="#C5CCD4",
    Ambiguous="#D4A373",
)
HEAT = LinearSegmentedColormap.from_list("expression", ["#F4F7FA", "#B3D9D7", "#39838F", "#203D61"])
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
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
    return name.replace("Pleckstrin Homology Domain", "PH domain").replace("GPCr", "GPCR")


def sci(value):
    if value >= 0.001:
        return f"{value:.3f}"
    base, exp = f"{value:.1e}".split("e")
    return base + " × 10" + str(int(exp)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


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
        self.text(x + 18, y, title, bold=True, size=9.5)

    def note(self, y, s, x=12, **kw):
        self.text(x, y, s, color=GRAY, size=7.5, **kw)

    def rect(self, x, y, w, h, c, z=2, edge="none"):
        self.fig.add_artist(
            Rectangle(
                self.pos(x, y + h / 2),
                w / W,
                h / self.h,
                transform=self.fig.transFigure,
                facecolor=c,
                edgecolor=edge,
                linewidth=0.45,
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

    def dot(self, x, y, c, marker="o", size=5, edge=WHITE):
        a, b = self.pos(x, y)
        self.fig.add_artist(
            Line2D(
                [a],
                [b],
                marker=marker,
                ms=size,
                mfc=c,
                mec=edge,
                mew=0.55,
                ls="none",
                transform=self.fig.transFigure,
                zorder=7,
            )
        )

    def key(self, x, y, c, s, marker="s", edge=WHITE):
        self.dot(x + 3, y, c, marker, 7, edge)
        self.text(x + 10, y, s, size=7.5)

    def headers(self, y, items):
        for x, s in items:
            self.text(x, y, s, "center", GRAY, True, 7.5)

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

    def stack(self, x, y, w, h, values, colors, edges=None):
        widths = np.array(values) * w / sum(values)
        for width, c in zip(widths, colors):
            if width > 0:
                self.rect(x, y, width, h, c, edge=(edges or {}).get(c, "none"))
            x += width

    def tier(self, x, y, t):
        self.dot(x + 3, y, TC[t], "s", 7)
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
                    tick.label1 for tick in axis.get_major_ticks() if lo <= tick.get_loc() <= hi
                )
        for obj in labels:
            if not obj.get_visible() or not obj.get_text().strip():
                continue
            b = obj.get_window_extent(renderer)
            if b.width <= 0 or b.height <= 0:
                continue
            if not self.fig.bbox.contains(b.x0, b.y0) or not self.fig.bbox.contains(b.x1, b.y1):
                raise ValueError(f"Clipped label: {obj.get_text()}")
            for prior, box in boxes:
                if b.overlaps(box):
                    raise ValueError(f"Overlapping labels: {prior!r}, {obj.get_text()!r}")
            boxes.append((obj.get_text(), b))

    def save(self, name):
        self.check()
        files = {}
        for ext in ("png", "pdf"):
            path = OUT / f"{name}.{ext}"
            options = {"metadata": {"CreationDate": None, "ModDate": None}} if ext == "pdf" else {}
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


def genomic():
    p = Plate(630)

    def summary(mode, name):
        return csv(f"wbps18_{mode}/genome/{name}.csv", index_col="Protein_Family")

    def stages(mode):
        raw = summary(mode, "adhesome_summary").loc["Unique_Total"]
        loci = summary(mode, "loci/loci_summary").loc["Total"]
        genes = summary(mode, "gff3_reconciliation/gene_level_adhesome_summary")
        total = genes.loc["Total"]
        assert total.Total_Intervals == loci.Non_Redundant_Loci
        return [
            raw.Total_HSPs,
            raw.Total_Filtered_HSPs,
            loci.Non_Redundant_Loci,
            total.Annotated_Exonic_Intervals,
            total.Annotated_Genes,
        ], genes.drop("Total")

    counts, g = stages("nonself")
    incl, _ = stages("inclusive")
    p.panel(15, "A", "WBPS18 genomic mapping and gene reconciliation")
    p.headers(
        35,
        [
            (227, "Non-self count (log scale)"),
            (358, "Non-self"),
            (417, "Inclusive"),
            (478, "Self-match Δ"),
        ],
    )
    f = scale(135, 178, 3, 6)
    p.axis(f, [3, 4, 5, 6], 43, 110, lambda v: ["1k", "10k", "100k", "1M"][v - 3])
    p.line(f(3), 43, f(3), 110, GRAY)
    for i, (s, a, b) in enumerate(
        zip(
            [
                "Raw HSPs",
                "Filtered HSPs",
                "Non-redundant intervals",
                "Exonic intervals",
                "Unique annotated genes",
            ],
            counts,
            incl,
        )
    ):
        y = 49 + 13.5 * i
        p.text(12, y, s)
        c = [MID, GRAY, BLUE, BLUE, JADE][i]
        p.line(f(3), y, f(np.log10(a)), y, c, 2)
        p.dot(f(np.log10(a)), y, c, size=6)
        for x, n in [(358, a), (417, b)]:
            p.text(x, y, f"{n:,.0f}", "center", bold=x == 358)
        p.text(478, y, f"{b / a - 1:+.2%}", "center", GRAY)
    p.note(
        134,
        "Inclusive counts retain self-matches. Gene totals include intronic matches and count each annotated gene once.",
    )
    p.panel(154, "B", "Family rank after GFF3 reconciliation")
    p.key(394, 154, JADE, "Genes", "o")
    p.key(447, 154, BLUE, "Intervals", "D")
    p.headers(172, [(338, "Genes"), (385, "Intervals"), (434, "Split ratio"), (485, "Intergenic")])
    f = scale(112, 198, 0, 800)
    p.axis(f, range(0, 801, 200), 181, 372)
    for i, (name, r) in enumerate(g.nlargest(15, "Annotated_Genes").iterrows()):
        y = 188 + i * 12.65
        bold = name in ["Lectin", "Fibronectin", "Laminin"]
        p.text(12, y, family(name), bold=bold)
        p.line(f(r.Annotated_Genes), y, f(r.Total_Intervals), y, MID, 1.1)
        p.dot(f(r.Total_Intervals), y, BLUE, "D", 4.7)
        p.dot(f(r.Annotated_Genes), y, JADE, size=5.7)
        for x, val in [
            (338, int(r.Annotated_Genes)),
            (385, int(r.Total_Intervals)),
            (434, f"{r.Exon_Splitting_Ratio:.2f}×"),
            (485, int(r.Unannotated_Intergenic_Intervals)),
        ]:
            p.text(x, y, val, "center", bold=bold)
    p.note(
        395,
        "Split ratio = exonic intervals per exonic gene. Intergenic counts refer to unannotated intervals.",
    )
    p.note(
        406,
        f"Bold: Lectin/Fibronectin rank reversal (#1 genes vs. #1 intervals) and peak exon splitting (Laminin, {g.at['Laminin', 'Exon_Splitting_Ratio']:.2f}×).",
    )
    x = csv("cross_genome_comparison_loci/loci_comparison.csv", index_col=0)[list(AC)]
    top = x.drop("Total").nlargest(12, "wbps18")
    rank = top.rank(ascending=False)
    agree = rank.eq(rank.wbps18, axis=0).all(axis=1).mean()
    p.panel(426, "C", "Cross-assembly interval profiles")
    p.text(
        505, 426, f"{agree:.0%} rank agreement across the top {len(top)} families", "right", GRAY
    )
    for x0, k in zip([12, 112, 212, 321], AC):
        p.key(x0, 445, AC[k], AN[k])
    f = scale(101, 192, 0, 900)
    p.axis(f, range(0, 901, 300), 457, 589)
    for i, (name, row) in enumerate(top.iterrows()):
        y = 463 + i * 10.9
        p.text(12, y, family(name))
        for j, k in enumerate(AC):
            p.rect(101, y + (j - 1.5) * 2.35, f(row[k]) - 101, 1.9, AC[k], 4)
    p.text(197, 616, "Non-redundant intervals", "center", size=9)
    a = csv(AUDIT, index_col="Assembly").loc[list(AC), "Nuclear_bp"] / 1e6
    b = x.loc["Total"].astype(float)
    coef = np.polyfit(a, b, 1)
    ax = p.ax(356, 474, 146, 115)
    ax.grid()
    ax.plot(sorted(a), np.polyval(coef, sorted(a)), lw=1, c=MID)
    ax.scatter(a, b, c=list(AC.values()), s=31, edgecolors=WHITE, lw=0.6, zorder=3)
    ax.set_xlabel("Nuclear span (Mb)")
    ax.set_ylabel("Total intervals")
    ax.set_ylim(4460, 4990)
    ax.set_yticks(range(4500, 4901, 100))
    ax.yaxis.set_major_formatter("{x:,.0f}")
    ax.set_xlim(112, 132)
    ax.set_xticks([115, 120, 125, 130])
    for k, label, dx, dy in [
        ("mexico", "Mexico", -6, 1),
        ("wbps18", "WBPS18", 6, -4),
        ("puno_huancayo", "Puno/H.", 6, -4),
        ("huancayo", "Huancayo", 6, -5),
    ]:
        ax.annotate(
            label,
            (a[k], b[k]),
            (dx, dy),
            textcoords="offset points",
            ha="right" if dx < 0 else "left",
            va="center",
            fontsize=7.5,
        )
    r = np.corrcoef(a, b)[0, 1]
    p.text(
        411,
        460,
        f"Descriptive linear fit (R² = {r**2:.3f}, n = {len(a)})",
        "center",
        bold=True,
        size=7.5,
    )
    p.save("Fig1_genomic_reconciliation_and_cross_assembly")


def proteome():
    p = Plate(630)
    s = csv("proteome_deconvolution/deconvolution_summary.csv")
    cat = csv("proteome_deconvolution/adhesome_gene_catalog.csv")
    allp = s[s.Category_Type == "Overall_Proteome"].iloc[0]
    hom = s[s.Category_Type == "Overall_Homology_Positive"].iloc[0]
    assoc = cat[cat.Evidence_Tier != NON]
    resc = assoc[assoc.Legacy_Regex_Families.isna()]
    assert len(assoc) == hom.Total_Proteins + len(resc)
    p.panel(15, "A", "Classification of the WBPS18 proteome")
    p.text(12, 35, f"{len(cat):,} proteins", bold=True)
    p.text(505, 35, f"{len(assoc):,} adhesome-associated · {allp[NON]:,} non-adhesins", "right")
    p.stack(12, 50, 493, 11, allp[TIERS], TC.values())
    p.note(
        68,
        f"Adhesome-associated proteins include {hom.Total_Proteins:,} BLASTP-positive hits and {len(resc)} Pfam-only rescues ({resc.Evidence_Tier.eq(T1).sum()} in Tier 1).",
    )
    p.text(12, 83, "Evidence tier (associated proteins)", bold=True)
    p.text(275, 83, "Topology (associated proteins)", bold=True)
    top = assoc.Topology_Class.value_counts()
    for x, mapping, counts in [(12, {k: TC[k] for k in TIERS[:-1]}, allp), (275, TOPO, top)]:
        p.stack(x, 96, 230, 9, [counts[t] for t in mapping], mapping.values())
        for i, (t, c) in enumerate(mapping.items()):
            y = 111 + i * 11.5
            p.key(x, y, c, TN.get(t, t.replace("_TM", " + TM")))
            p.text(x + 181, y, f"{counts[t]:,}", "right")
            p.text(x + 230, y, f"{counts[t] / len(assoc):.1%}", "right", GRAY)
    p.panel(176, "B", "Evidence tiers within legacy homology families")
    p.headers(
        192,
        [
            (205, "Fraction of family (%)"),
            (328, "Proteins"),
            (374, "T1"),
            (415, "T1 (%)"),
            (475, "T2: Sarcomeric"),
        ],
    )
    f = scale(105, 197, 0, 100)
    p.axis(f, range(0, 101, 25), 201, 384)
    for i, (_, r) in enumerate(
        s[s.Category_Type == "Legacy_Family"].nlargest(15, "Total_Proteins").iterrows()
    ):
        y = 207 + i * 12.2
        bold = r.Category_Name in ("Cadherin", "Protocadherin")
        p.text(12, y, family(r.Category_Name), bold=bold)
        p.stack(105, y, 197, 8.5, r[TIERS], TC.values())
        for x, v, c in [
            (328, r.Total_Proteins, INK),
            (374, r[T1], TEAL),
            (415, f"{100 * r[T1] / r.Total_Proteins:.1f}", TEAL),
            (475, r[SARC], RUST),
        ]:
            p.text(x, y, v, "center", c, bold and c == TEAL)
    p.note(
        406,
        "A protein can match several families. Tier assignments are mutually exclusive within each family.",
    )
    m = csv(MASTER)
    t = m[m.Evidence_Tier == T1]
    order = list(TOPO)[:3]
    arch = pd.crosstab(t.Domain_Architecture, t.Topology_Class)[order]
    ordered = arch.sum(axis=1).sort_values(ascending=False, kind="stable")
    keep = ordered[ordered >= 3].index
    table = arch.loc[keep]
    other = arch.drop(keep)
    assert arch.to_numpy().sum() == len(t) == allp[T1]
    p.panel(
        425, "C", f"Domain architectures of Tier 1 surface and secreted proteins (n = {len(t)})"
    )
    for x, k in zip([132, 243, 362], order):
        p.key(x, 441, TOPO[k], f"{k.replace('_TM', ' + TM')} ({arch[k].sum()})")
    colors = [TOPO[k] for k in order]
    f = scale(132, 346, 0, 10)
    p.axis(f, range(0, 11, 2), 451, 550)
    for i, (name, row) in enumerate(table.iterrows()):
        y = 456 + 11 * i
        p.text(12, y, name, size=7.5)
        p.stack(f(0), y, f(row.sum()) - f(0), 7.5, row, colors)
        p.text(f(row.sum()) + 5, y, row.sum(), bold=True)
    p.text(305, 571, "Tier 1 proteins", "center", size=8.5)
    p.line(12, 580, 505, 580, MID, 0.5)
    totals = other.sum()
    p.text(
        12,
        591,
        f"{len(other)} other architectures (1–2 proteins each): n = {totals.sum()}",
        bold=True,
    )
    p.stack(270, 591, 235, 8, totals, colors)
    p.text(
        505,
        604,
        " · ".join(f"{k.replace('_TM', ' + TM')} {totals[k]}" for k in order),
        "right",
        size=7.5,
    )
    p.note(
        618, "Parentheses in architecture names indicate domain copy counts. TM = transmembrane."
    )
    p.save("Fig2_proteome_deconvolution_architecture")


def inflation():
    p = Plate(630)
    base = "fniii_inflation/"
    params = metadata(base + "fniii_inflation_manifest.json")["inputs"]
    target = params["target_family"]
    reg = csv(base + "fniii_inflation_regression.csv")
    p.panel(15, "A", "Partial regression coefficients with HC3-robust 95% confidence intervals")
    predictors = {
        "log1p(Protein_Length_aa)": "Protein length",
        "log1p(Exon_Count)": "Exon count",
        "log1p(Total_FNIII_Ig_Repeats)": "FNIII / Ig repeats",
        "Is_Sarcomeric_Signaling_FNIII_Ig": TN[SARC],
        "Is_Tier1_Surface_Adhesin": TN[T1],
    }
    for i, label in enumerate(predictors.values()):
        p.text(12, 68 + i * 16, label)
    for name, title, x, ticks, c in [
        ("Target_Family_HSP", target + " HSPs", 133, [-2, -1, 0, 1], BLUE),
        ("Interval_Positive_Intervals", "Intervals per gene", 335, [0, 0.2, 0.4, 0.6, 0.8], JADE),
    ]:
        d = reg[reg.Model_Name == name].set_index("Predictor").loc[list(predictors)]
        p.text(x + 78, 32, title, "center", bold=True)
        p.text(x + 78, 44, f"n = {d.N.iloc[0]:,} · R² = {d.R2.iloc[0]:.3f}", "center", GRAY)
        lo = min(d.CI95_Lower.min(), ticks[0])
        hi = max(ticks[-1], d.CI95_Upper.max())
        pad = 0.04 * (hi - lo)
        limits = (lo - pad, hi + pad)
        f = scale(x, 119, *limits)
        p.axis(f, ticks, 58, 141, lambda n: f"{n:g}".replace("-", "−"), limits)
        p.line(f(0), 58, f(0), 141, GRAY)
        p.text(x + 146, 55, "P", "center", GRAY, True, 7.5)
        for i, r in enumerate(d.itertuples()):
            y = 68 + i * 16
            p.whisker(f, r.CI95_Lower, r.CI95_Upper, y, c)
            p.dot(f(r.Beta), y, c, size=4.5)
            p.text(x + 146, y, sci(r.P_Value), "center", size=7.5)
    p.text(293, 163, "Partial OLS coefficient β (95% HC3 CI)", "center", size=9)
    genes = csv(base + "gene_inflation_features.csv", index_col="Gene_ID")
    positive = genes[genes.Intervals_Per_Gene > 0]
    assigned = csv(
        "wbps18_nonself/genome/gff3_reconciliation/gene_level_adhesome_summary.csv", index_col=0
    ).at["Total", "Annotated_Genes"]
    p.note(
        178,
        "OLS uses ln(1 + x) for outcomes and continuous predictors. Tier indicators are binary. Scales differ by model.",
    )
    p.note(
        190,
        f"{len(positive):,} interval-positive WBPS18 protein models ({assigned - len(positive):,} GFF3-assigned genes lack WBPS18 protein models).",
    )
    p.panel(210, "B", f"{target} signal removed by protein exclusions")
    a = csv(base + "fniii_leave_giant_out_sensitivity.csv").set_index("Cohort")
    full = a.loc["All_Genes"]
    p.key(
        12,
        227,
        BLUE,
        f"{full.Target_Family_HSPs:,} BLASTP HSPs (95% CI, {params['bootstrap_iters']:,} bootstraps)",
        "o",
    )
    p.key(254, 227, JADE, f"{full.Target_Family_Intervals:,} gene-mapped {target} intervals", "D")
    f = scale(170, 215, 0, 64)
    p.axis(f, range(0, 61, 20), 248, 332, limits=(0, 64))
    p.headers(241, [(140, "Excluded n"), (425, "HSP % (95% CI)"), (487, "Intervals")])
    for i, (name, r) in enumerate(a.drop("All_Genes").iterrows()):
        y = 258 + 21 * i
        if i % 2:
            p.rect(10, y, 498, 20, PALE, z=1)
        if "Longest" in name:
            cutoff = float(re.search(r"> ([0-9.]+) aa", r.Exclusion_Rule)[1])
            label = f"Longest {re.search(r'[0-9]+', name)[0]}% (>{cutoff:,.1f} aa)"
        elif "Repeats" in name:
            label = f"≥{name.split('GE')[-1]} FNIII / Ig repeats"
        else:
            label = "T2: Sarcomeric"
        p.text(12, y, label)
        p.text(140, y, full.Genes_Retained - r.Genes_Retained, "center")
        h = r.Target_Family_HSPs_Pct_Reduction
        v = r.Target_Family_Intervals_Pct_Reduction
        lo = r.Target_Family_HSPs_Pct_Reduction_CI95_Low
        hi = r.Target_Family_HSPs_Pct_Reduction_CI95_High
        p.whisker(f, lo, hi, y - 3, BLUE, cap=3)
        p.dot(f(h), y - 3, BLUE, size=4.5)
        p.dot(f(v), y + 3, JADE, "D", 4.5)
        p.text(425, y, f"{h:.1f} ({lo:.1f}–{hi:.1f})", "center", BLUE, size=7.5)
        p.text(487, y, f"{v:.1f}%", "center", JADE)
    p.text(277.5, 355, "Reduction from full cohort (%)", "center", size=9)
    p.panel(375, "C", "Protein length and genomic interval burden")
    rho = positive.Protein_Length_aa.rank().corr(positive.Intervals_Per_Gene.rank())
    prob = correlation_pvalue(rho, len(positive))
    p.note(
        391,
        f"Interval-positive models: Spearman ρ = {rho:.3f}, P = {sci(prob)}, n = {len(positive):,}.",
    )
    ax = p.ax(48, 405, 308, 185)
    ax.set_xscale("log")
    ax.set_yscale("function", functions=(np.log1p, np.expm1))
    ax.set_ylim(-0.25, genes.Intervals_Per_Gene.max() * 1.25)
    ax.set_yticks([0, 1, 2, 5, 10, 20, 50])
    ax.set_xticks(
        [20, 50, 100, 200, 500, 1000, 2000, 5000],
        ["20", "50", "100", "200", "500", "1,000", "2,000", "5,000"],
    )
    ax.minorticks_off()
    ax.grid()
    for t in reversed([SARC, T1, LINK, AMB, T3, NON]):
        d = genes[genes.Evidence_Tier == t]
        area, opacity, edge = {
            T1: (18, 0.95, 0.4),
            SARC: (18, 0.95, 0.4),
            LINK: (9, 0.88, 0.25),
            AMB: (9, 0.88, 0.25),
            T3: (5, 0.45, 0),
            NON: (4, 0.35, 0),
        }[t]
        ax.scatter(
            d.Protein_Length_aa,
            d.Intervals_Per_Gene,
            c=TC[t],
            marker="D" if t == SARC else "o",
            s=area,
            alpha=opacity,
            linewidths=edge,
            edgecolors=WHITE,
        )
    for gene, dy in [("TsM_000922600", 1), ("TsM_000756300", 4)]:
        r = genes.loc[gene]
        ax.annotate(
            f"{gene} ({r.Intervals_Per_Gene})",
            (r.Protein_Length_aa, r.Intervals_Per_Gene),
            (-14, dy),
            textcoords="offset points",
            fontsize=7.5,
            ha="right",
            va="center",
            color=GRAY,
            arrowprops=dict(arrowstyle="-", lw=0.6, color=MID, shrinkB=3),
        )
    ax.set_xlabel("Protein length (amino acids, log scale)")
    ax.set_ylabel("Intervals per gene (log1p scale)")
    p.text(375, 428, "Evidence tier", bold=True)
    for i, t in enumerate(TIERS):
        p.key(
            375,
            448 + i * 17,
            TC[t],
            TN[t],
            "D" if t == SARC else "o",
            edge=MID if t == NON else WHITE,
        )
    p.line(375, 552, 503, 552)
    p.note(569, "One point per protein model", 375)
    p.note(582, f"(n = {len(genes):,}).", 375)
    p.save("Fig3_fniii_length_repeat_inflation")


def completeness():
    p = Plate(576)
    qc = csv(AUDIT, index_col="Assembly").loc[list(AC)]
    p.panel(15, "A", "Nuclear assembly contiguity")
    p.headers(
        38,
        [
            (194, "Sequence N50 (kb)"),
            (315, "N50 (bp)"),
            (380, "Nuclear\nsequences"),
            (438, "Nuclear\nspan (Mb)"),
            (488, "mtDNA\nexcluded"),
        ],
    )
    f = scale(104, 179, 0, 180)
    p.axis(f, [0, 60, 120, 180], 54, 132)
    for i, (k, r) in enumerate(qc.iterrows()):
        y = 63 + i * 20
        p.text(12, y, AN[k])
        p.rect(104, y, f(r.Contig_N50 / 1e3) - 104, 10, AC[k])
        for x, v in [
            (315, f"{r.Contig_N50:,.0f}"),
            (380, f"{r.Nuclear_Sequences:,.0f}"),
            (438, f"{r.Nuclear_bp / 1e6:.2f}"),
            (488, int(r.MtDNA_Sequences)),
        ]:
            p.text(x, y, v, "center")
    p.panel(169, "B", "miniprot alignment classes and fragmentation by protein cohort")
    labels = {
        "Complete": "Complete",
        "Multi_Copy_Candidate": "Multi-\ncopy",
        "Intact_Frameshift_Or_Stop": "Shift /\nstop",
        "Edge_Truncated_ContigBoundary": "Seq.\nedge",
        "Partial_Internal": "Internal\npartial",
        "Multi_Contig_Split": "Seq.\nsplit",
        "Unmapped": "Unmapped",
    }
    cols = [126, 170, 208, 245, 281, 318, 361]
    p.headers(195, [*zip(cols, labels.values()), (452, "Fragmented (%)")])
    frag = scale(403, 67, 0, 6)
    for j, (suffix, title) in enumerate(
        [
            ("all_proteome", "Whole proteome"),
            ("tier1_2_ambig", "Pfam adhesome, including ambiguous models"),
            ("tier1", "Tier 1 surface / secreted candidates"),
        ]
    ):
        a = csv(f"assembly_audit_{suffix}/cross_assembly_summary.csv", index_col=0).loc[list(AC)]
        assert a[list(labels)].sum(axis=1).eq(a.Total_Proteins_Evaluated).all()
        y0 = 219 + j * 104
        p.rect(12, y0, 493, 16, PALE)
        p.text(16, y0, f"{title} (n = {a.Total_Proteins_Evaluated.iloc[0]:,})", bold=True)
        p.line(frag(0), y0 + 11, frag(0), y0 + 94, GRAY, 0.7)
        p.grid(frag, [3, 6], y0 + 11, y0 + 94)
        if j == 2:
            p.axis(frag, [0, 3, 6], None, y0 + 94)
        for i, (k, r) in enumerate(a.iterrows()):
            y = y0 + 22 + 21 * i
            if i % 2:
                p.rect(12, y, 493, 19, "#F7F9FB", z=1)
            p.dot(15, y, AC[k], "s", 7)
            p.text(23, y, AN[k])
            for x, col in zip(cols, labels):
                p.text(
                    x,
                    y,
                    f"{r[col]:,.0f}",
                    "center",
                    INK if r[col] or col == "Unmapped" else MID,
                    bold=col == "Unmapped",
                )
            p.rect(403, y, frag(r.Fragmented_Pct) - 403, 9, AC[k])
            p.text(504, y, f"{r.Fragmented_Pct:.2f}", "right", bold=True)
    p.note(
        547,
        "Fragmentation combines sequence-edge truncations and multisequence splits. Multi-copy denotes candidate multicopy placements.",
    )
    p.note(
        561,
        "Shift / stop denotes a full-span alignment with a frameshift or stop. Counts are per query protein.",
    )
    p.save("Fig4_cross_assembly_miniprot_completeness")


def short_domain(value):
    if "ADAMTS" in value and "TSP" in value:
        return "ADAMTS–TSP1"
    if value.startswith("Cadherin_2-Cadherin"):
        return value.replace("Cadherin_2-", "Cad_2–")
    return value


def volcano(p, de, up, fg, params):
    pairs = de.N_Case.iloc[0]
    project = de.BioProject.iloc[0]
    p.panel(15, "A", "Scolex vs. vesicular wall")
    p.note(
        30,
        f"{project} · {pairs} nominal pairs · QC ≥{params['min_mapping_rate_percent']:g}% · n = {len(de):,}",
    )
    ax = p.ax(44, 42, 126, 146)
    ax.grid(axis="y")
    ax.scatter(de.log2FC, -np.log10(de.padj), s=3, c=MID, alpha=0.5, lw=0)
    ax.scatter(up.log2FC, -np.log10(up.padj), s=14, c=TC[T1], edgecolors=WHITE, lw=0.35, zorder=4)
    ax.set_xlabel("log₂ fold change")
    ax.set_ylabel("−log₁₀ adjusted P")
    ax.set_ylim(bottom=-0.6)
    for sign in (-1, 1):
        ax.axvline(sign * params["lfc_threshold"], ls="--", c=GRAY, lw=0.6)
    ax.axhline(-np.log10(params["fdr_threshold"]), ls="--", c=GRAY, lw=0.6)
    ax.set_xticks([-5, 0, 5])
    # Keep labels outside the point cloud, ordered by adjusted P.
    keys = up.loc[
        ["TsM_000428500", "TsM_000489300", "TsM_000804700", "TsM_000086800", "TsM_000233200"]
    ].sort_values("padj")
    ms = csv(MASTER, index_col="Gene_ID").loc[keys.index]
    ax.scatter(
        keys.log2FC, -np.log10(keys.padj), s=21, c=TC[T1], edgecolors=WHITE, lw=0.9, zorder=5
    )
    for i, (gene, r) in enumerate(keys.iterrows()):
        label = short_domain(r.Domain_Architecture)
        if "Cadherin" in label:
            label = "Cadherin"
        if "I-set" in label:
            label = "IgSF"
        if ms.at[gene, "Detected_in_Cyst_Proteome"]:
            label += f" ({int(ms.at[gene, 'Proteomics_Peptide_Count'])} peptides)"
        y = [60, 94, 119, 144, 169][i]
        p.text(180, y, gene + "\n" + label, size=7.5)
        # Route from the point horizontally out of the cluster, then to the label.
        point = ax.transData.transform((r.log2FC, -np.log10(r.padj)))
        px, py = p.fig.transFigure.inverted().transform(point)
        elbow = [143, 132, 140, 148, 156][i]
        ax.add_line(
            Line2D(
                [px, elbow / W, 177 / W],
                [py, py, p.pos(0, y)[1]],
                transform=p.fig.transFigure,
                clip_on=False,
                lw=0.7,
                color=TC[T1],
                zorder=3,
            )
        )
    p.note(193, f"|log₂ FC| ≥ {params['lfc_threshold']:g}", 181)
    p.note(205, f"Adjusted P ≤ {params['fdr_threshold']:g}", 181)
    p.key(13, 228, TEAL, f"{len(up)} scolex-upregulated Tier 1 genes", "o")
    p.text(
        12,
        241,
        f"Curated Tier 1 · Fisher OR {fg.Odds_Ratio:.2f} · BH FDR {sci(fg.BH_FDR_Greater)}",
        color=GRAY,
        size=7,
    )


def woolf_interval(row):
    """Log2 odds ratio and two-sided 95% Woolf bounds for a positive 2×2 table."""
    a, b, c, d = cells = np.array(
        [
            row.In_Category_And_DE,
            row.In_Category_Not_DE,
            row.Not_Category_And_DE,
            row.Not_Category_Not_DE,
        ],
        dtype=float,
    )
    if (cells <= 0).any():
        raise ValueError("Woolf intervals require positive counts")
    estimate = np.log2(a * d / (b * c))
    assert np.isclose(estimate, np.log2(row.Odds_Ratio))
    half_width = 1.96 * np.sqrt((1 / cells).sum()) / np.log(2)
    return estimate, estimate - half_width, estimate + half_width


def enrichment(p, e1, e2, params, qc):
    p.panel(15, "B", "Within-study enrichment", 263)
    p.note(30, f"Filled dots indicate one-sided Fisher BH FDR < {params['fdr_threshold']:g}.", 263)
    cats = {
        "Curated_Surface_Adhesin_Tier1": ("T1: Surface", TC[T1]),
        "Curated_Adhesome_Tier1_Plus_Tier2_Linker": ("T1 + T2 linker", GRAY),
        LINK: ("T2: Linker", TC[LINK]),
        SARC: ("T2: Sarcomeric", TC[SARC]),
    }
    limits = (-1.5, 5.5)
    f = scale(336, 139, *limits)
    ticks = range(-1, 6)
    project = e2.BioProject.unique().item()
    rates = qc[qc.bioproject == project].percent_mapped
    strict = params["min_mapping_rate_percent"]
    for j, (table, contrast, direction, short) in enumerate(
        [
            (e1, PAIR.split("_", 1)[1], "Up", "Scolex vs. wall"),
            (e2, "evag_TApos_24_48h_vs_non_cultured", "Down", "24–48 h TA+ vs. 0 h"),
            (e2, "evag_TApos_24_48h_vs_nonevag_TApos_6h", "Down", "TA+ 24–48 vs. 6 h"),
        ]
    ):
        y0 = [43, 102, 156][j]
        if j == 1:
            p.line(263, 94, 505, 94, MID, 0.6)
        rows = table[(table.Contrast == contrast) & (table.Direction == direction)].set_index(
            "Category_Value"
        )
        p.text(
            263,
            y0,
            f"{rows.BioProject.iloc[0]} · {short} · {direction.lower()}",
            size=7.5,
            bold=True,
        )
        p.text(495, y0, "OR", "center", GRAY, True, 7.5)
        p.grid(f, ticks, y0 + 7, y0 + 48)
        p.line(f(0), y0 + 7, f(0), y0 + 48, GRAY, 0.7)
        assert (rows.loc[T1].BH_FDR_Greater < params["fdr_threshold"]) == (
            rows.loc["Curated_Surface_Adhesin_Tier1"].BH_FDR_Greater < params["fdr_threshold"]
        )
        for i, (k, (label, c)) in enumerate(cats.items()):
            r = rows.loc[k]
            y = y0 + 12 + 10.25 * i
            p.text(263, y, label, size=7.5)
            estimate, lo, hi = woolf_interval(r)
            assert hi <= limits[1]
            x = f(estimate)
            p.whisker(f, lo, hi, y, c, left=limits[0])
            sig = r.BH_FDR_Greater < params["fdr_threshold"]
            p.dot(x, y, c if sig else WHITE, "o", 5, c)
            p.text(495, y, f"{r.Odds_Ratio:.2f}", "center", bold=sig, size=7.5)
    p.axis(f, ticks, None, 205, lambda i: str(i).replace("-", "−"), limits)
    p.text(405, 226, "log₂ odds ratio (95% Woolf CI)", "center", size=8.5)
    p.text(
        249,
        241,
        f"{project} · {rates.ge(strict).sum()}/{len(rates)} runs strict QC (≥{strict:g}%) · single-pig pooled design.",
        color=GRAY,
        size=7,
    )
    p.note(
        253,
        "BH adjustment uses 3 curated foregrounds for T1 surface and T1 + T2 linker, and 6 tiers for T2 rows. T1 calls agree.",
    )


def expression_map(p, up, qc, thresholds):
    p.panel(270, "C", "Scolex-upregulated Tier 1 genes by study and condition")
    p.text(506, 270, "(rows ordered by scolex log₂ FC)", "right", GRAY, size=7.5)
    projects = [
        (
            CAL,
            ["scolex", "vesicular_wall", "racemose_wall"],
            ["Scolex", "Ves.\nwall", "Rac.\nwall*"],
        ),
        (
            STRICT,
            [
                "non_cultured_0h",
                "nonevag_TAneg_6h",
                "nonevag_TApos_6h",
                "evag_TAneg_24_48h",
                "evag_TApos_24_48h",
                "evag_TAneg_120h",
                "evag_TApos_120h",
            ],
            ["0 h", "6 h\nTA−", "6 h\nTA+", "24–48\nTA−", "24–48\nTA+", "120 h\nTA−", "120 h\nTA+"],
        ),
        ("rnaseq_egg_atlas/", ["single_egg"], ["Egg†"]),
    ]
    tables = []
    tile, gap = 26, 12
    x = 166
    for i, (folder, conds, labels) in enumerate(projects):
        tpm = csv(folder + "expression_tpm_matrix.csv", index_col="Gene_ID").loc[up.index]
        group = qc[qc.condition.isin(conds)]
        proj = group.bioproject.unique().item()
        rates = group.percent_mapped
        tag = f"QC ≥{thresholds[i]:g}%" if i < 2 else f"{rates.min():.1f}–{rates.max():.1f}%"
        vals = [
            np.log2(1 + tpm[group[group.condition == k].run_accession]).mean(axis=1) for k in conds
        ]
        tables.append((x, np.array(vals).T))
        w = tile * len(conds)
        center = x + w / 2
        # The egg study has one tile. Keep its study ID centered above that tile.
        p.rect(x, 286, w, 1.5, BLUE)
        p.text(center, 294, proj, "center", BLUE, True, 7.5)
        p.text(center, 304, f"({tag})", "center", GRAY, size=7.5)
        for j, label in enumerate(labels):
            p.text(x + (j + 0.5) * tile, 318, label, "center", size=7)
        x += w + gap
    peak = np.ceil(max(t.max() for _, t in tables))
    p.text(12, 318, "Gene", bold=True)
    p.text(84, 318, "Domains (abbr.)", bold=True)
    for i, (gene, r) in enumerate(up.iterrows()):
        y = 333 + i * 10.1
        p.text(12, y, gene, size=7.5)
        p.text(84, y, short_domain(r.Domain_Architecture), size=7.5)
        for start, values in tables:
            for j, v in enumerate(values[i]):
                p.rect(start + j * tile, y, tile - 0.55, 9.55, HEAT(v / peak))
    p.text(12, 508, "Mean log₂(TPM + 1)", size=7.5, bold=True)
    p.colorbar(103, 508, 75, peak)
    p.note(
        507,
        "PRJNA1218421: culture time (h) · TA = taurocholic acid · single-pig pooled design",
        197,
    )
    p.note(
        519, "* Host-confounded racemose wall · † Descriptive only · Compare within studies.", 197
    )


def mapping(p, qc, thresholds):
    p.panel(535, "D", f"Salmon mapping rates across {len(qc)} runs")
    ax = p.ax(40, 543, 251, 58)
    p.headers(
        557, [(338, "BioProject"), (386, "Runs"), (430, "Mapped"), (485, "Mapped\npairs (M)")]
    )
    centers, labels = [], []
    for i, (proj, group) in enumerate(qc.groupby("bioproject", sort=False)):
        c = [JADE, BLUE, CLAY][i]
        rates = group.percent_mapped
        pairs = group.num_mapped / 1e6
        centers.append(i)
        labels.append(f"{proj} (n={len(group)})")
        positions = i + (np.arange(len(group)) - (len(group) - 1) / 2) * 0.041
        ax.scatter(positions, rates, s=13, c=c, lw=0.35, edgecolors=WHITE, zorder=4)
        y = 578 + i * 14
        p.key(303, y, c, proj, "o")
        p.text(386, y, len(group), "center", size=7.5)
        p.text(430, y, f"{rates.min():.1f}–{rates.max():.1f}%", "center", size=7.5)
        p.text(485, y, f"{pairs.min():.1f}–{pairs.max():.1f}", "center", size=7.5)
    for cut in thresholds:
        ax.axhline(cut, ls="--", lw=0.7, color=GRAY)
    ax.set_ylim(-5, 64)
    ax.set_yticks([0, *thresholds, 60])
    ax.set_ylabel("Mapped (%)")
    ax.set_xlim(-0.5, 2.5)
    ax.set_xticks(centers, labels, fontsize=7)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.tick_params(axis="y", labelsize=7)
    p.note(
        622,
        f"One point per run. Dashed lines mark calibrated ({thresholds[0]:g}%) and strict ({thresholds[1]:g}%) mapping thresholds.",
    )


def expression():
    p = Plate(630)
    qc = csv("rnaseq_salmon/salmon_qc_summary.tsv", sep="\t")
    params = [
        metadata(folder + "rnaseq_analysis_manifest.json")["parameters"] for folder in (CAL, STRICT)
    ]
    de = csv(CAL + f"de_{PAIR}.csv", index_col=0).dropna(subset=["padj", "log2FC"])
    up = de[(de.DE_Status == "Up") & (de.Evidence_Tier == T1)].sort_values(
        "log2FC", ascending=False
    )
    e1, e2 = [csv(d + "adhesome_expression_enrichment.csv") for d in (CAL, STRICT)]
    fg = e1[
        (e1.Direction == "Up")
        & (e1.Contrast == de.Contrast.iloc[0])
        & (e1.Category_Value == "Curated_Surface_Adhesin_Tier1")
    ].iloc[0]
    assert fg.In_Category_And_DE == len(up)
    volcano(p, de, up, fg, params[0])
    enrichment(p, e1, e2, params[1], qc)
    thresholds = [a["min_mapping_rate_percent"] for a in params]
    expression_map(p, up, qc, thresholds)
    mapping(p, qc, thresholds)
    p.save("Fig5_within_study_rnaseq_expression")


def validation():
    p = Plate(630)
    orth = csv("orthology_context/orthology_summary_by_tier.csv", index_col=0).loc[TIERS]
    scopes = {
        "Broad_Eukaryotic_Observed": ("Broad eukaryotic", "#273859"),
        "Broad_Metazoan_Or_Platyhelminth": ("Broad metazoan / platyhelminth", "#4E7399"),
        "Platyhelminth_Observed": ("Platyhelminth", "#8FB0C9"),
        "Cestode_Observed": ("Cestode", "#D4B483"),
        "Taenia_Observed_Only": ("Taenia only", "#B5655D"),
        "No_WBPS_Ortholog_Recorded": ("No WBPS record", "#EDF1F5"),
    }
    edges = {"#EDF1F5": "#CBD5E0"}
    assert orth.N_Unclassified_Ortholog_Observed.eq(0).all()
    p.panel(15, "A", "Observed WBPS18 Compara ortholog scope")
    for (x, y), (label, c) in zip(
        [(12, 32), (161, 32), (356, 32), (12, 45), (161, 45), (356, 45)], scopes.values()
    ):
        p.key(x, y, c, label, edge=edges.get(c, WHITE))
    p.headers(62, [(150, "Genes"), (303, "Share of genes (%)"), (471, "Broad meta. /\nplaty. (%)")])
    f = scale(178, 252, 0, 100)
    p.axis(f, range(0, 101, 25), 73, 170)
    for i, (k, r) in enumerate(orth.iterrows()):
        y = 81 + i * 16
        p.tier(12, y, k)
        counts = [r["N_" + s] for s in scopes]
        assert sum(counts) == r.Total_Genes
        p.stack(
            178,
            y,
            252,
            10,
            counts,
            [c for _, c in scopes.values()],
            edges,
        )
        p.text(150, y, f"{r.Total_Genes:,}", "center")
        p.text(
            471,
            y,
            f"{100 * r.N_Broad_Metazoan_Or_Platyhelminth / r.Total_Genes:.1f}",
            "center",
            bold=k in (T1, SARC),
        )
    p.note(
        193,
        "Missing records alone cannot establish lineage specificity.",
    )
    ms = csv("cyst_proteomics/proteomics_support_by_tier.csv")
    ms = ms[ms.Comparator_Tier == NON].set_index("Evidence_Tier").loc[TIERS]
    p.panel(213, "B", "Larval cyst proteomics support")
    p.text(505, 213, "Navarrete-Perea et al. (2017)", "right", GRAY)
    p.key(12, 230, BLUE, "Any detection", "o")
    p.key(112, 230, JADE, "≥2 peptides", "D")
    p.headers(
        247,
        [
            (211, "Detection rate (%)"),
            (317, "Any (%)"),
            (368, "≥2 pep. (%)"),
            (418, "OR"),
            (474, "BH FDR"),
        ],
    )
    f = scale(140, 144, 0, 70)
    p.axis(f, [0, 20, 40, 60], 257, 354, limits=(0, 70))
    reference = ms.at[NON, "Any_Detected_Pct"]
    p.line(f(reference), 257, f(reference), 354, GRAY, 0.75, "--", 0.7)
    p.line(257, 230, 272, 230, GRAY, 0.75, "--", 0.7)
    p.note(230, f"Non-adhesin detection ({reference:.1f}%)", 277)
    for i, (k, r) in enumerate(ms.iterrows()):
        y = 265 + i * 16
        p.tier(12, y, k)
        a, b = r.Any_Detected_Pct, r.HighConf_2Pep_Pct
        for v, c, m, dy in [(a, BLUE, "o", -3), (b, JADE, "D", 3)]:
            p.line(f(0), y + dy, f(v), y + dy, c, 1.1)
            p.dot(f(v), y + dy, c, m, 5.3)
        for x, n in [(317, a), (368, b)]:
            p.text(x, y, f"{n:.1f}", "center")
        sig = k != NON and r.BH_FDR_Greater < 0.05
        p.text(418, y, f"{r.Odds_Ratio:.2f}" if k != NON else "Ref.", "center", bold=sig)
        p.text(474, y, sci(r.BH_FDR_Greater) if k != NON else "—", "center", bold=sig, size=7.5)
    p.note(377, "Odds ratios and one-sided Fisher BH FDR compare any detection with non-adhesins.")
    m = csv(MASTER, index_col="Gene_ID")
    t = m[m.Evidence_Tier == T1]
    cutoff = metadata(CAL + "rnaseq_analysis_manifest.json")["parameters"]["min_tpm"]
    tracks = pd.DataFrame(
        {
            "Domain + topology": t.Evidence_Tier.eq(T1),
            f"RNA ≥{cutoff:g} TPM": t.filter(regex="TPM$").ge(cutoff).any(axis=1),
            "Scolex upregulated": t.Scolex_vs_Wall_DE.eq("Up"),
            "Broad meta. / platy.": t.Observed_Ortholog_Scope.eq("Broad_Metazoan_Or_Platyhelminth"),
            "Cyst MS detection": t.Detected_in_Cyst_Proteome,
        }
    )
    p.panel(397, "C", f"Evidence overlap among Tier 1 surface and secreted candidates (n = {len(t)})")
    p.text(12, 466, "Evidence", bold=True)
    p.text(122, 466, "Total", "center", bold=True)
    p.text(327, 413, "Genes per exact combination", "center", bold=True)
    for i, (label, n) in enumerate(tracks.sum().items()):
        y = 488 + i * 15
        p.text(12, y, label)
        p.text(122, y, n, "center", bold=True)
        p.rect(150, y, 355, 12, PALE if i % 2 == 0 else WHITE)
    combos = tracks.value_counts()
    assert combos.sum() == len(t)
    # Put the all-five combination last even if other combinations tie at one.
    ordered = sorted(combos.items(), key=lambda item: all(item[0]))
    for x, (key, n) in zip(np.linspace(168, 486, len(combos)), ordered):
        h = n * 45 / combos.max()
        c = JADE if all(key) else BLUE
        if all(key):
            p.rect(x - 14, 492, 28, 129, "#DCF1ED", z=2.5)
        p.rect(x - 9, 476 - h / 2, 18, h, c, z=3)
        p.text(x, 470 - h, n, "center", color=c, bold=True)
        loc = np.flatnonzero(key)
        p.line(x, 488 + loc.min() * 15, x, 488 + loc.max() * 15, c, 1.1)
        for i, on in enumerate(key):
            p.dot(x, 488 + i * 15, c if on else LIGHT, size=7 if on else 5)
    broad = tracks["Broad meta. / platy."].sum()
    euk = t.index[t.Observed_Ortholog_Scope.eq("Broad_Eukaryotic_Observed")].item()
    p.note(
        565,
        "Filled dots mark shared evidence. RNA detection requires the threshold in any condition mean in the integrated catalog.",
    )
    p.note(
        577,
        f"The {broad} genes have broad metazoan / platyhelminth orthologs. One more Tier 1 gene ({euk}) is broad eukaryotic.",
    )
    gene = tracks.index[tracks.all(axis=1)].item()
    lead = t.loc[tracks["Scolex upregulated"], "Scolex_vs_Wall_log2FC"].idxmax()
    assert tuple(tracks.loc[lead]) == (True, True, True, True, False)
    for y, k, c, info in [
        (
            596,
            gene,
            JADE,
            f"5/5 layers · {t.at[gene, 'Domain_Architecture']} · Scolex upregulation and {int(t.at[gene, 'Proteomics_Peptide_Count'])} cyst MS peptides",
        ),
        (
            613,
            lead,
            BLUE,
            f"4/5 layers · Domain + RNA + scolex up + broad meta. / platy. · {short_domain(t.at[lead, 'Domain_Architecture'])} (largest Tier 1 log₂ FC {t.at[lead, 'Scolex_vs_Wall_log2FC']:.2f})",
        ),
    ]:
        p.dot(15, y, c, size=7)
        p.text(23, y, k, bold=True, color=c)
        p.text(107, y, info, size=7.5)
    p.save("Fig6_orthology_and_cyst_proteomics")


def sensitivity():
    p = Plate(462)
    folder = "g4_engine_benchmark/"
    gate = metadata(folder + "g4_gate_decision.json")
    n = next(k for k in gate if k.startswith("heldout_scaffolds")).split("_")[2]
    p.panel(15, "A", f"G4 engine concordance on {n} held-out scaffolds")
    p.text(12, 43, "Candidate vs. reference", color=GRAY, bold=True, size=7.5)
    p.text(336, 15, "Concordance", bold=True, size=7.5)
    # Keep the two values straddling the text-color threshold legible.
    concordance = LinearSegmentedColormap.from_list(
        "concordance", [(0, "#F4F7FA"), (0.61, "#80B5B9"), (0.68, "#32727F"), (1, "#203D61")]
    )
    p.colorbar(406, 12, 94, 1, concordance)
    p.headers(
        43,
        [
            (170, "Intervals\n(cand./ref.)"),
            (227, "Interval F1"),
            (286, "Base-pair F1"),
            (345, "Interval count\nPearson r"),
            (410, "Primary family\nagreement"),
            (475, "Merged\nintervals"),
        ],
    )
    engines = {
        "tm0_vs_blastx": "MMseqs2 GPU vs. BLASTX",
        "diamond_vs_blastx": "DIAMOND vs. BLASTX",
        "diamond_rc_f15_vs_blastx": "DIAMOND RC F15 vs. BLASTX",
        "cpu_min50_vs_gpu": "MMseqs2 CPU min50 vs. GPU",
    }
    for i, (engine, label) in enumerate(engines.items()):
        metrics = metadata(folder + f"scaffolds_{engine}/benchmark_metrics.json")
        ov = metrics["locus_overlap"]
        y = 70 + i * 24
        if engine == "cpu_min50_vs_gpu":
            p.line(12, y - 9.5, 505, y - 9.5, MID, 0.55)
            y += 5
        p.text(170, y, f"{ov['candidate_loci']}/{ov['reference_loci']}", "center")
        p.text(12, y, label)
        for x, val in zip(
            [227, 286, 345, 410],
            [
                ov["interval_f1"],
                ov["bp_f1"],
                metrics["loci_pearson_r"],
                ov["primary_family_agreement"],
            ],
        ):
            width = 70 if x == 410 else 58
            p.rect(x - width / 2, y, width, 23, concordance(val))
            p.text(x, y, f"{val:.3f}", "center", WHITE if val >= 0.65 else INK)
        count = ov["merged_candidate_count"]
        p.text(475, y, count, "center", CLAY if count else GRAY, bold=bool(count))
    p.note(
        173,
        "Darker shading indicates higher concordance. Merged candidate intervals flag potential intron bridging.",
    )
    p.note(
        186,
        "RC F15 denotes range culling with a frameshift penalty. The final row compares CPU and GPU implementations.",
    )
    pair = csv(CAL + f"pairing_sensitivity_{PAIR}.csv")
    p.panel(
        211, "B", f"{pair.BioProject.iloc[0]} pairing sensitivity for scolex vs. vesicular wall"
    )
    p.headers(236, [(177, "Differentially expressed genes"), (405, "Jaccard vs. nominal pairing")])
    f = scale(102, 151, 0, 1000)
    g = scale(317, 144, 0, 1)
    p.axis(f, [0, 250, 500, 750, 1000], 248, 393, lambda n: f"{n:,}")
    p.axis(g, [0, 0.25, 0.5, 0.75, 1], 248, 393)
    for i, r in enumerate(pair.itertuples()):
        y = 258 + i * 20
        if r.Mode.startswith("Unpaired"):
            p.line(12, y - 8, 505, y - 8, MID, 0.55)
            y += 4
        label = (
            "Nominal"
            if r.Is_Nominal_Pairing
            else (
                "Unpaired"
                if r.Mode.startswith("Unpaired")
                else f"Permutation {r.Permutation_Index}"
            )
        )
        p.text(12, y, label, bold=r.Is_Nominal_Pairing)
        p.rect(102, y, f(r.N_Total_DE) - 102, 10, BLUE)
        p.text(271, y, r.N_Total_DE, "center")
        p.line(g(0), y, g(r.Jaccard_Vs_Nominal), y, JADE, 1)
        p.dot(g(r.Jaccard_Vs_Nominal), y, JADE, size=6)
        p.text(503, y, f"{r.Jaccard_Vs_Nominal:.3f}", "right")
    p.note(
        418,
        f"{pair.Robust_DE_All_Pairings_Count.iloc[0]} genes met the differential expression criteria across all {pair.Mode.str.endswith('Paired').sum()} pairings.",
    )
    nominal = pair[pair.Is_Nominal_Pairing].iloc[0]
    overlap = nominal.Primary_Engine_DE_Overlap
    primary = csv(CAL + f"de_{PAIR}.csv").DE_Status.isin(["Up", "Down"]).sum()
    p.note(432, "Sensitivity counts use empirical-Bayes moderated-t testing.")
    p.note(
        444,
        f"{overlap}/{nominal.N_Total_DE} ({overlap / nominal.N_Total_DE:.1%}) nominal DE genes overlap the {primary:,} primary DESeq2 DE genes in Figure 5.",
    )
    p.save("FigS1_g4_engine_benchmark_and_pairing_sensitivity")


def main():
    OUT.mkdir(exist_ok=True)
    for draw in [genomic, proteome, inflation, completeness, expression, validation, sensitivity]:
        draw()
    (OUT / "figures_manifest.json").write_text(json.dumps(MANIFEST, indent=2) + "\n")


if __name__ == "__main__":
    main()
