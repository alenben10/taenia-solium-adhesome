"""Publication figure builder using the locked shared Iris style."""

import re

import numpy as np

from scripts.pubfigs.style import (
    AMB,
    BLUE,
    GRAY,
    JADE,
    LINK,
    NON,
    PALE,
    SARC,
    T1,
    T3,
    TC,
    TIERS,
    TM,
    TN,
    WHITE,
    Plate,
    correlation_pvalue,
    csv,
    metadata,
    scale,
    sci,
)


def inflation():
    p = Plate(630)
    base = "fniii_inflation/"
    params = metadata(base + "fniii_inflation_manifest.json")["inputs"]
    target = params["target_family"]
    reg = csv(base + "fniii_inflation_regression.csv")
    p.panel(
        15,
        "A",
        "Partial regression coefficients with HC3-robust 95% confidence intervals",
    )
    predictors = {
        "log1p(Protein_Length_aa)": "Protein length",
        "log1p(Exon_Count)": "Exon count",
        "log1p(Total_FNIII_Ig_Repeats)": "FNIII / Ig repeats",
        "Is_Sarcomeric_Signaling_FNIII_Ig": TN[SARC],
        "Is_Tier1_Surface_Adhesin": TN[T1],
    }
    for i, label in enumerate(predictors.values()):
        y = 72 + i * 21
        if i % 2:
            p.rect(10, y, 498, 21, PALE, 1)
        if i >= 3:
            p.tier(12, y, [SARC, T1][i - 3])
        else:
            p.text(12, y, label)
    for name, title, x, ticks, c in [
        ("Target_Family_HSP", target + " HSPs", 123, [-2, -1, 0, 1], BLUE),
        (
            "Interval_Positive_Intervals",
            "Intervals per gene",
            325,
            [0, 0.2, 0.4, 0.6, 0.8],
            JADE,
        ),
    ]:
        d = reg[reg.Model_Name == name].set_index("Predictor").loc[list(predictors)]
        p.text(
            x + 94,
            33,
            f"{title}    n = {d.N.iloc[0]:,}  ·  R² = {d.R2.iloc[0]:.3f}",
            "center",
            bold=True,
        )
        lo = min(d.CI95_Lower.min(), ticks[0])
        hi = max(ticks[-1], d.CI95_Upper.max())
        pad = 0.04 * (hi - lo)
        limits = (lo - pad, hi + pad)
        width = 118 if name == "Target_Family_HSP" else 107
        ci_x = x + width + 40
        f = scale(x, width, *limits)
        p.axis(f, ticks, 61, 167, lambda n: f"{n:g}".replace("-", "−"), limits)
        p.line(f(0), 61, f(0), 167, GRAY, 0.55)
        p.headers(52, [(x + width / 2, "Partial OLS β"), (ci_x, "95% CI and P")])
        for i, r in enumerate(d.itertuples()):
            y = 72 + i * 21
            p.whisker(f, r.CI95_Lower, r.CI95_Upper, y, c, cap=2.8)
            if name == "Target_Family_HSP":
                p.dot(f(r.Beta), y, c, size=4.5)
            else:
                p.dot(f(r.Beta), y, WHITE, "D", 3.3, JADE, mew=0.8)
            ci = f"[{r.CI95_Lower:.3f}, {r.CI95_Upper:.3f}]".replace("-", "−")
            p.text(ci_x, y - 5, ci, "center", bold=True)
            p.text(ci_x, y + 5, "P = " + sci(r.P_Value), "center", color=GRAY, size=7.5)
    genes = csv(base + "gene_inflation_features.csv", index_col="Gene_ID")
    positive = genes[genes.Intervals_Per_Gene > 0]
    assigned = csv(
        "wbps18_nonself/genome/gff3_reconciliation/gene_level_adhesome_summary.csv",
        index_col=0,
    ).at["Total", "Annotated_Genes"]
    p.note(
        189,
        "Outcomes and continuous predictors use ln(1 + x). Tier indicators are binary vs. all other models. Scales differ by model. P values are two-sided.",
    )
    p.note(
        200,
        f"{len(positive):,} WBPS18 models have intervals. Another {assigned - len(positive):,} GFF3-assigned genes lack WBPS18 protein models.",
    )
    p.panel(220, "B", f"{target} signal removed by protein exclusions")
    a = csv(base + "fniii_leave_giant_out_sensitivity.csv").set_index("Cohort")
    full = a.loc["All_Genes"]
    p.key(
        12,
        237,
        BLUE,
        f"{full.Target_Family_HSPs:,} BLASTP HSPs (95% CI, {params['bootstrap_iters']:,} gene bootstraps)",
        "o",
    )
    p.key(
        273,
        237,
        WHITE,
        f"{full.Target_Family_Intervals:,} gene-mapped {target} intervals",
        "D",
        JADE,
    )
    limits = (-1.8, 64)
    f = scale(161, 211, *limits)
    p.axis(f, [0, 20, 40, 60], None, 340, limits=limits)
    p.grid(f, [20, 40, 60], 260, 340)
    zero_start = 260
    p.headers(
        252,
        [
            (135, "Excluded n"),
            (267, f"Reduction from full cohort (N = {full.Genes_Retained:,}, %)"),
            (416, "HSP % (95% CI)"),
            (484, "Intervals (%)"),
        ],
    )
    for i, (name, r) in enumerate(a.drop("All_Genes").iterrows()):
        y = 270 + 20 * i
        if i % 2:
            p.rect(10, y, 498, 20, PALE, 1)
        if "Longest" in name:
            cutoff = float(re.search(r"> ([0-9.]+) aa", r.Exclusion_Rule)[1])
            label = f"Longest {re.search(r'[0-9]+', name)[0]}% (>{cutoff:,.1f} aa)"
        elif "Repeats" in name:
            label = f"≥{name.split('GE')[-1]} FNIII / Ig repeats"
        else:
            label = TN[SARC]
        if label == TN[SARC]:
            p.tier(12, y, SARC)
        else:
            p.text(12, y, label)
        p.text(135, y, full.Genes_Retained - r.Genes_Retained, "center")
        h = r.Target_Family_HSPs_Pct_Reduction
        v = r.Target_Family_Intervals_Pct_Reduction
        lo = r.Target_Family_HSPs_Pct_Reduction_CI95_Low
        hi = r.Target_Family_HSPs_Pct_Reduction_CI95_High
        # Break the grid wherever the true lower cap falls within 1 pt of zero.
        if abs(f(lo) - f(0)) < 1:
            p.grid(f, [0], zero_start, y - 8)
            zero_start = y + 1
        p.whisker(f, lo, hi, y - 3.5, BLUE, cap=3)
        p.dot(f(h), y - 3.5, BLUE, size=3.8)
        p.dot(f(v), y + 3.5, WHITE, "D", 5, JADE)
        p.text(416, y, f"{h:.1f} ({lo:.1f}–{hi:.1f})", "center")
        p.text(484, y, f"{v:.1f}", "center")
    p.grid(f, [0], zero_start, 340)
    p.panel(369, "C", "Protein length and genomic interval burden")
    assert genes.index.is_unique and genes.Evidence_Tier.isin(TIERS).all()
    assert genes.Protein_Length_aa.gt(0).all() and genes.Intervals_Per_Gene.ge(0).all()
    rho = positive.Protein_Length_aa.rank().corr(positive.Intervals_Per_Gene.rank())
    prob = correlation_pvalue(rho, len(positive))
    p.note(
        385,
        f"All {len(genes):,} models plotted; Spearman on interval-positive models "
        f"(n = {len(positive):,}): ρ = {rho:.3f}, P = {sci(prob)}",
    )
    ax = p.ax(48, 402, 303, 186)
    ax.set_xscale("log")
    ax.set_yscale("function", functions=(np.log1p, np.expm1))
    ax.set_ylim(-0.2, 62)
    ax.set_yticks([0, 1, 2, 5, 10, 20, 50])
    ax.set_xticks(
        [20, 50, 100, 200, 500, 1000, 2000, 5000],
        ["20", "50", "100", "200", "500", "1,000", "2,000", "5,000"],
    )
    ax.minorticks_off()
    ax.grid(axis="y")
    # Preserve both coordinates. Composite the dense background once at
    # export resolution and keep the three foreground tiers as vector marks.
    fills = {**TC, NON: "#D2DCE4"}
    edges = {T3: "#8C9EAE", NON: "#AAB8C4"}
    for z, t in enumerate(reversed(TIERS), start=2):
        d = genes[genes.Evidence_Tier == t]
        foreground = t in (LINK, T1, SARC)
        ax.scatter(
            d.Protein_Length_aa,
            d.Intervals_Per_Gene,
            c=fills[t],
            marker=TM[t],
            s={T1: 15, SARC: 17, LINK: 8, AMB: 9, T3: 7, NON: 7}[t],
            alpha=1 if foreground else (0.92 if t == AMB else 0.75),
            linewidths=0.4 if foreground else (0 if t == AMB else 0.35),
            edgecolors=edges.get(t, WHITE),
            rasterized=not foreground,
            zorder=z,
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
            arrowprops=dict(arrowstyle="-", lw=0.7, color=GRAY, shrinkB=3),
            zorder=10,
        )
    ax.set_xlabel("Protein length (amino acids, log scale)")
    ax.set_ylabel("Intervals per gene (log1p scale)")
    p.text(365, 414, "Evidence tier", bold=True)
    p.text(505, 414, "Models", "right", bold=True)
    for i, t in enumerate(TIERS):
        y = 434 + i * 18
        if t in edges:
            p.dot(368, y, fills[t], TM[t], 7, edges[t], mew=0.35)
            p.text(376, y, TN[t])
        else:
            p.tier(365, y, t)
        p.text(505, y, f"{genes.Evidence_Tier.eq(t).sum():,}", "right")
    p.line(365, 537, 505, 537)
    p.text(365, 550, "All models", bold=True)
    p.text(505, 550, f"{len(genes):,}", "right", bold=True)
    p.note(569, "One point per protein model.", 365)
    p.note(580, "Points can overlap at shared values.", 365)
    p.save("Fig3_fniii_length_repeat_inflation")
