"""Units of measurement, annotation overlap and varying coverage criteria."""

import numpy as np

from scripts.pubfigs.style import (
    AN,
    AUDIT,
    GRAY,
    INK,
    LIGHT,
    MM,
    PLUM,
    SOFT,
    TEAL,
    WHITE,
    Plate,
    csv,
    family,
    scale,
)


def genomic():
    p = Plate(130 * MM)
    base = "wbps18_nonself/"

    def summary(name):
        return csv(base + name + ".csv", index_col="Protein_Family")

    raw = summary("genome/adhesome_summary").loc["Unique_Total"]
    genes = summary("genome/gff3_reconciliation/gene_level_adhesome_summary")
    total = genes.loc["Total"]
    support = csv(base + "genome/loci/loci.csv", usecols=["Supporting_HSPs_Count"])
    assert len(support) == total.Total_Intervals
    p.panel(9, "A", "WBPS18 genomic search")
    f = scale(91, 104, 3, 5.5)
    # The interval support totals and the overlap-pruned counts come from
    # separate summaries. Separate the groups instead of drawing a funnel.
    p.line(6, 51, 221, 51, LIGHT, 0.6)
    for y, title, n in [
        (27, "Raw HSPs", raw.Total_HSPs),
        (41, "Overlap-pruned HSPs", raw.Total_Filtered_HSPs),
        (61, "HSPs in intervals", support.Supporting_HSPs_Count.sum()),
        (75, "Intervals", total.Total_Intervals),
        (89, "Exonic intervals", total.Annotated_Exonic_Intervals),
        (103, "Annotated genes", total.Annotated_Genes),
    ]:
        x = f(np.log10(n))
        p.text(85, y, title, "right")
        p.dot(x, y, INK, size=4.5)
        p.text(
            x + 5, y, f"{n:,.0f}", bbox=dict(facecolor=WHITE, edgecolor="none", pad=0.5)
        )
    p.axis(f, [3, 4, 5], 20, 112, lambda n: f"{10**n:,}", (3, 5.5))
    p.text(f(4.25), 133, "Count (log scale)", "center")
    labels = (
        csv(
            base + "genome/gff3_reconciliation/interval_gene_reconciliation.csv",
            usecols=["Assigned_Gene_ID", "Primary_Family"],
        )
        .dropna()
        .drop_duplicates()
    )
    n_multi = labels.groupby("Assigned_Gene_ID").size().gt(1).sum()
    p.text(20, 149, f"{n_multi} genes assigned to multiple family labels", color=GRAY)

    p.panel(9, "B", "Genomic intervals and gene assignments", x=232)
    p.key(319, 25, PLUM, "Fibronectin", "o")
    p.key(402, 25, TEAL, "Lectin", "s")
    pair = genes.loc[["Fibronectin", "Lectin"]]
    f = scale(325, 127, 0, 800)
    for i, (title, counts) in enumerate(
        [
            ("All intervals", pair.Total_Intervals),
            (
                "Excluding intergenic",
                pair.Total_Intervals - pair.Unannotated_Intergenic_Intervals,
            ),
            ("Assigned to genes", pair.Overlapping_Intervals),
            ("Exonic intervals", pair.Annotated_Exonic_Intervals),
            ("Annotated genes", pair.Annotated_Genes),
        ]
    ):
        y = 43 + 22 * i
        p.text(319, y, title, "right", bold=i in (1, 4))
        for v, dy, c, m in zip(counts, (-5, 5), (PLUM, TEAL), ("o", "s")):
            p.line(f(0), y + dy, f(v), y + dy, c, 0.9)
            p.dot(f(v), y + dy, c, m, 4)
            p.text(f(v) + 5, y + dy, f"{v:,.0f}")
    p.axis(f, range(0, 801, 200), None, 144)
    p.panel(177, "C", "CDS intervals by reciprocal coverage")
    unfiltered = (
        summary("transcriptome/loci/loci_summary").drop("Total").Non_Redundant_Loci
    )
    strict = (
        summary("transcriptome_strict_70/loci/loci_summary")
        .drop("Total")
        .Non_Redundant_Loci
    )
    selected = unfiltered.nlargest(10).index
    order = strict.loc[selected].sort_values(ascending=False, kind="stable").index
    p.text(75, 195, "No minimum", "right", bold=True)
    p.text(168, 195, "At least 70%", bold=True)
    for i, k in enumerate(selected):
        y1 = 212 + i * 15
        y2 = 212 + order.get_loc(k) * 15
        c = {"Fibronectin": PLUM, "Lectin": TEAL}.get(k, GRAY)
        emph = k in ("Fibronectin", "Lectin")
        p.line(90, y1, 151, y2, c if emph else SOFT, 1 if emph else 0.5)
        for x, y, ha, off, v in [
            (90, y1, "right", -5, unfiltered[k]),
            (151, y2, "left", 5, strict[k]),
        ]:
            p.dot(x, y, c, "s" if k == "Lectin" else "o", 4)
            p.text(x + off, y, v, ha)
        p.text(66, y1, family(k), "right", bold=emph)
        p.text(171, y2, family(k), bold=emph)

    p.panel(177, "D", "Nuclear span and interval count", x=249)
    a = csv(AUDIT, index_col="Assembly").loc[list(AN), "Nuclear_bp"] / 1e6
    b = (
        csv("cross_genome_comparison_loci/loci_comparison.csv", index_col=0)
        .loc["Total", list(AN)]
        .astype(float)
    )
    ax = p.ax(292, 201, 183, 136)
    coef = np.polyfit(a, b, 1)
    ax.plot(sorted(a), np.polyval(coef, sorted(a)), lw=0.8, c=SOFT)
    ax.scatter(a, b, s=19, color=INK, edgecolors=WHITE, lw=0.5, zorder=3)
    ax.set(
        xlabel="Nuclear span (Mb)",
        ylabel="Genomic intervals",
        ylim=(4460, 4990),
        yticks=range(4500, 4901, 100),
        xlim=(112, 132),
        xticks=[115, 120, 125, 130],
    )
    ax.yaxis.set_major_formatter("{x:,.0f}")
    for k, dx, dy in [
        ("mexico", -6, 4),
        ("wbps18", 6, -4),
        ("puno_huancayo", 7, -5),
        ("huancayo", 6, -5),
    ]:
        ax.annotate(
            AN[k],
            (a[k], b[k]),
            (dx, dy),
            textcoords="offset points",
            ha="right" if dx < 0 else "left",
            va="center",
        )
    p.text(298, 205, f"Descriptive fit, R² = {np.corrcoef(a, b)[0, 1] ** 2:.3f}")
    p.save("Fig1_genomic_reconciliation_and_cross_assembly")
