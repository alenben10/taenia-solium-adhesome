"""Associations between architecture, reference titles and alignment counts."""

import json
import re

import numpy as np

from scripts.pubfigs.style import (
    GRAY,
    INK,
    LIGHT,
    MASTER,
    MM,
    PLUM,
    SARC,
    SOFT,
    T1,
    TEAL,
    TN,
    WHITE,
    Plate,
    csv,
    scale,
)


def inflation():
    p = Plate(184 * MM)
    base = "fniii_inflation/"
    reg = csv(base + "fniii_inflation_regression.csv")
    predictors = {
        "log1p(Protein_Length_aa)": "Protein length",
        "log1p(Exon_Count)": "Exon count",
        "log1p(Total_FNIII_Ig_Repeats)": "FNIII / Ig repeats",
        "Is_Sarcomeric_Signaling_FNIII_Ig": TN[SARC],
        "Is_Tier1_Surface_Adhesin": TN[T1],
    }
    p.panel(9, "A", "Partial regression coefficients")
    for i, label in enumerate(predictors.values()):
        p.text(113, 49 + i * 15, label, "right")
    for name, title, x, limits, ticks, c, marker in [
        (
            "Target_Family_HSP",
            "Fibronectin-labeled HSPs",
            121,
            (-2.6, 1.4),
            [-2, -1, 0, 1],
            PLUM,
            "o",
        ),
        (
            "Interval_Positive_Intervals",
            "Intervals per gene",
            316,
            (-0.04, 0.80),
            [0, 0.2, 0.4, 0.6, 0.8],
            INK,
            "s",
        ),
    ]:
        data = reg[reg.Model_Name == name].set_index("Predictor").loc[list(predictors)]
        p.text(x + 79, 21, title, "center", bold=True)
        p.text(
            x + 79, 32, f"n = {data.N.iloc[0]:,}, R² = {data.R2.iloc[0]:.3f}", "center"
        )
        f = scale(x, 158, *limits)
        p.axis(f, ticks, None, 121, lambda n: f"{n:g}".replace("-", "−"), limits)
        p.line(f(0), 41, f(0), 121, GRAY, 0.5, "--")
        for i, r in enumerate(data.itertuples()):
            y = 49 + i * 15
            p.whisker(f, r.CI95_Lower, r.CI95_Upper, y, c)
            p.dot(f(r.Beta), y, c, marker, 4.4)
        p.text(x + 79, 141, "Coefficient (95% CI)", "center")

    p.panel(162, "B", "Fibronectin-labeled matches removed by each exclusion")
    exclusions = csv(base + "fniii_leave_giant_out_sensitivity.csv").set_index("Cohort")
    full = exclusions.loc["All_Genes"]
    names = {
        "Excl_Sarcomeric_Signaling_Tier2": TN[SARC],
        "Excl_High_Repeats_GE5": "≥5 FNIII / Ig repeats",
        "Excl_Top1Pct_Longest": "Longest 1%",
        "Excl_Top5Pct_Longest": "Longest 5%",
    }
    p.text(
        199, 179, f"BLASTP HSPs (n = {full.Target_Family_HSPs:,})", "center", bold=True
    )
    p.text(
        389,
        179,
        f"Intervals assigned to protein models (n = {full.Target_Family_Intervals:,})",
        "center",
        bold=True,
    )
    for x in (121, 316):
        f = scale(x, 158, 0, 60)
        p.axis(f, [0, 20, 40, 60], None, 253)
        p.text(x + 79, 273, "Removed (%)", "center")
        for i, (key, label) in enumerate(names.items()):
            y = 194 + i * 16
            r = exclusions.loc[key]
            if x == 121:
                p.text(113, y, label, "right", bold=i == 3)
                lo = r.Target_Family_HSPs_Pct_Reduction_CI95_Low
                hi = r.Target_Family_HSPs_Pct_Reduction_CI95_High
                p.whisker(f, lo, hi, y, PLUM)
                p.dot(f(r.Target_Family_HSPs_Pct_Reduction), y, PLUM, size=4.4)
                p.text(f(hi) + 5, y, f"{r.Target_Family_HSPs_Pct_Reduction:.1f}")
            else:
                v = r.Target_Family_Intervals_Pct_Reduction
                p.line(f(0), y, f(v), y, SOFT, 1.4)
                p.dot(f(v), y, INK, "s", 4.4)
                p.text(f(v) + 6, y, f"{v:.1f}")

    p.panel(294, "C", "Protein length and interval count")
    d = csv(MASTER)
    ax = p.ax(32, 317, 202, 108)
    ax.set_xscale("log")
    ax.set_yscale("function", functions=(np.log1p, np.expm1))
    ax.set_ylim(-0.2, 62)
    ax.set_yticks([0, 1, 2, 5, 10, 20, 50])
    ax.set_xticks(
        [20, 50, 100, 200, 500, 1000, 5000],
        ["20", "50", "100", "200", "500", "1,000", "5,000"],
    )
    ax.minorticks_off()
    ax.set_xlabel("Protein length (amino acids)")
    ax.set_ylabel("Intervals per gene")
    # Spearman's rho is the correlation of the two average-rank vectors.
    assert d[["Protein_Length_aa", "Intervals_Per_Gene"]].notna().all().all()
    rho = d.Protein_Length_aa.rank().corr(d.Intervals_Per_Gene.rank())
    p.text(38, 324, f"Spearman ρ = {rho:.3f}")
    p.text(38, 335, f"n = {len(d):,}")
    for i, (key, label, c, m) in enumerate(
        [
            (None, "Others", SOFT, "o"),
            (SARC, "Sarcomeric / signaling", TEAL, "s"),
            (T1, "Tier 1", PLUM, "o"),
        ]
    ):
        rows = d[
            ~d.Evidence_Tier.isin([SARC, T1]) if key is None else d.Evidence_Tier == key
        ]
        ax.scatter(
            rows.Protein_Length_aa,
            rows.Intervals_Per_Gene,
            color=c,
            marker=m,
            s=5 if key is None else 12,
            edgecolors=WHITE,
            linewidth=0 if key is None else 0.35,
            rasterized=key is None,
        )
        p.key([30, 80, 188][i], 306, c, label, m)

    p.panel(294, "D", "Fibronectin-labeled HSPs by query", x=247)
    fib = d.Family_HSP_Counts_JSON.fillna("{}").map(
        lambda s: json.loads(s).get("Fibronectin", 0)
    )
    positive = fib.gt(0)
    ank = positive & d.Pfam_Names.str.contains(r"(?:^|;)Ank(?:_\d+)?(?:;|$)", na=False)
    cutoff = float(
        re.search(
            r"> ([0-9.]+) aa", exclusions.loc["Excl_Top5Pct_Longest"].Exclusion_Rule
        )[1]
    )
    giant = d.Protein_Length_aa > cutoff
    assert fib.sum() == full.Target_Family_HSPs
    p.text(260, 313, f"All labeled HSPs (n = {fib.sum():,})", bold=True)
    f = scale(260, 180, 0, 1)
    for i, (label, subset, universe) in enumerate(
        [
            (
                "No detected FNIII or Ig",
                positive & d.Total_FNIII_Ig_Repeats.eq(0),
                positive,
            ),
            ("Ankyrin repeats", ank, positive),
            ("Ankyrin repeats", ank & giant, giant),
        ]
    ):
        y = 339 + i * 27 + (24 if i == 2 else 0)
        n, total = fib[subset].sum(), fib[universe].sum()
        if i == 2:
            p.text(
                260,
                y - 25,
                f"HSPs removed with the longest 5% (n = {total:,})",
                bold=True,
            )
        p.text(260, y - 10, f"{label} ({subset.sum()} proteins)")
        p.text(474, y - 10, f"{n:,} / {total:,}", "right")
        p.stack(260, y, 180, 6, [n, total - n], [PLUM, LIGHT])
        p.text(474, y, f"{n / total:.1%}", "right")
    # The two percentages describe the same intersection, counted once per
    # protein model. Neither the BLASTP label nor the domain is a gold standard.
    fniii = d.FNIII_Count.gt(0)
    shared = (positive & fniii).sum()
    p.panel(
        466,
        "E",
        "Overlap of Fibronectin labels and detected FNIII domains in protein models",
    )
    for y, label, population, color in [
        (487, "FNIII among Fibronectin-labeled models", positive, PLUM),
        (506, "Fibronectin label among models with FNIII", fniii, TEAL),
    ]:
        total = population.sum()
        p.text(20, y, label)
        p.text(225, y, f"{shared:,} / {total:,}", "right")
        p.stack(235, y, 205, 8, [shared, total - shared], [color, LIGHT])
        p.text(474, y, f"{shared / total:.1%}", "right", bold=True)
    p.save("Fig3_fniii_length_repeat_inflation")
