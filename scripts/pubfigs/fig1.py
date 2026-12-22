"""Publication figure builder using the locked shared Iris style."""

from scripts.pubfigs.style import (
    AC,
    AM,
    AN,
    AUDIT,
    BLUE,
    GRAY,
    JADE,
    LIGHT,
    MID,
    NAVY,
    PALE,
    WHITE,
    Plate,
    csv,
    family,
    np,
    scale,
)


def genomic():
    p = Plate(634)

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
    p.panel(12, "A", "WBPS18 genomic mapping and gene reconciliation")
    p.headers(
        29,
        [
            (224, "Non-self count (log scale)"),
            (358, "Non-self"),
            (417, "Inclusive"),
            (478, "Self-match Δ"),
        ],
    )
    f = scale(135, 178, 3, 6)
    p.axis(f, [3, 4, 5, 6], 36, 96, lambda v: ["1k", "10k", "100k", "1M"][v - 3])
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
        y = 42 + 12 * i
        p.text(12, y, s)
        p.line(f(3), y, f(6), y, LIGHT, 0.5)
        p.dot(f(np.log10(a)), y, NAVY, size=6)
        for x, n in [(358, a), (417, b)]:
            p.text(x, y, f"{n:,.0f}", "center", bold=x == 358)
        p.text(478, y, f"{b / a - 1:+.2%}", "center", GRAY)
    p.note(
        117,
        "Inclusive counts retain self-matches. Gene totals include intronic matches and count each annotated gene once.",
    )
    ranked = g.nlargest(15, "Annotated_Genes")
    assignments = (
        csv(
            "wbps18_nonself/genome/gff3_reconciliation/interval_gene_reconciliation.csv",
            usecols=["Assigned_Gene_ID", "Primary_Family"],
        )
        .dropna()
        .drop_duplicates()
    )
    multiplicity = assignments.groupby("Assigned_Gene_ID").size()
    shown = assignments[assignments.Primary_Family.isin(ranked.index)]
    assert (
        len(multiplicity) == counts[-1] and len(shown) == ranked.Annotated_Genes.sum()
    )
    p.panel(
        135, "B", f"Top {len(ranked)} of {len(g)} families after GFF3 reconciliation"
    )
    p.note(
        149,
        f"Across all {len(g)} families, {(multiplicity > 1).sum()} multi-domain genes map to >1 family. "
        f"The top {len(ranked)} include {len(shown):,} assignments to {shown.Assigned_Gene_ID.nunique():,} unique genes.",
    )
    p.key(152, 163, WHITE, "Genes", "o", JADE)
    p.key(204, 163, BLUE, "Intervals", "D")
    p.headers(
        163,
        [(338, "Genes"), (385, "Intervals"), (434, "Split ratio"), (485, "Intergenic")],
    )
    f = scale(86, 228, 0, 750)
    p.axis(f, range(0, 751, 150), 170, 339)
    for i, (name, r) in enumerate(ranked.iterrows()):
        y = 176 + i * 11.2
        bold = name in ["Lectin", "Fibronectin", "Laminin"]
        if bold:
            p.rect(10, y, 498, 11.2, PALE, 1)
        p.text(12, y, family(name), bold=bold)
        p.line(f(0), y, f(r.Annotated_Genes), y, LIGHT, 0.5)
        p.line(f(r.Total_Intervals), y, f(750), y, LIGHT, 0.5)
        p.line(f(r.Annotated_Genes), y, f(r.Total_Intervals), y, MID, 1.1)
        p.dot(f(r.Total_Intervals), y, BLUE, "D", 4.1, mew=0.95)
        p.dot(f(r.Annotated_Genes), y, WHITE, size=4.8, edge=JADE)
        for x, val in [
            (338, int(r.Annotated_Genes)),
            (385, int(r.Total_Intervals)),
            (434, f"{r.Exon_Splitting_Ratio:.2f}×"),
            (485, int(r.Unannotated_Intergenic_Intervals)),
        ]:
            p.text(x, y, val, "center", bold=bold)
    p.text(200, 360, "Count (genes or intervals)", "center", size=9)
    p.note(
        372,
        "Split ratio = exonic intervals per exonic gene. Intergenic counts refer to unannotated intervals.",
    )
    p.note(
        382,
        f"{g.Annotated_Genes.idxmax()} leads by genes and {g.Total_Intervals.idxmax()} by intervals. {g.Exon_Splitting_Ratio.idxmax()} has the highest split ratio ({g.Exon_Splitting_Ratio.max():.2f}×).",
    )
    x = csv("cross_genome_comparison_loci/loci_comparison.csv", index_col=0)[list(AC)]
    top = x.drop("Total").nlargest(12, "wbps18")
    rank = top.rank(ascending=False)
    agree = rank.eq(rank.wbps18, axis=0).all(axis=1).mean()
    p.panel(398, "C", "Cross-assembly interval profiles")
    p.text(
        505,
        398,
        f"{agree:.0%} rank agreement across the top {len(top)} families",
        "right",
        GRAY,
    )
    p.note(413, "Key (top to bottom)")
    for x0, k in zip([85, 135, 179, 232], AC):
        p.key(x0, 413, AC[k], AN[k], AM[k])
    f = scale(100, 198, 0, 900)
    p.axis(f, range(0, 901, 300), 421, 607)
    for i, (name, row) in enumerate(top.iterrows()):
        y = 429 + i * 15.2
        if i % 2 == 0:
            p.rect(10, y, 288, 15.2, PALE, 1)
        p.text(12, y, family(name))
        # Leave extra room between the square and the diamond's upper point.
        for offset, k in zip([-5.9, -2.1, 2.1, 5.9], AC):
            yy = y + offset
            p.line(f(0), yy, f(row[k]), yy, AC[k], 1.15 if k == "mexico" else 0.7)
            p.dot(f(row[k]), yy, AC[k], AM[k], 4.8, mew=0.65)
    p.text(199, 627, "Non-redundant intervals", "center", size=9)
    a = csv(AUDIT, index_col="Assembly").loc[list(AC), "Nuclear_bp"] / 1e6
    b = x.loc["Total"].astype(float)
    coef = np.polyfit(a, b, 1)
    x_ax, w_ax = 356, 146
    midpoint = x_ax + w_ax / 2
    ax = p.ax(x_ax, 447, w_ax, 160)
    ax.grid(axis="y")
    ax.plot(sorted(a), np.polyval(coef, sorted(a)), lw=1, c=MID)
    for k in AC:
        ax.scatter(
            a[k], b[k], c=AC[k], marker=AM[k], s=40, edgecolors=WHITE, lw=0.6, zorder=3
        )
    p.note(432, "Four non-independent assemblies", midpoint, align="center")
    ax.set_xlabel("Nuclear span (Mb)")
    ax.set_ylabel("Total intervals")
    ax.set_ylim(4460, 4990)
    ax.set_yticks(range(4500, 4901, 100))
    ax.yaxis.set_major_formatter("{x:,.0f}")
    ax.set_xlim(112, 132)
    ax.set_xticks([115, 120, 125, 130])
    for k, dx, dy in [
        ("mexico", -6, 1),
        ("wbps18", 6, -4),
        ("puno_huancayo", 8, -6),
        ("huancayo", 6, -5),
    ]:
        ax.annotate(
            AN[k],
            (a[k], b[k]),
            (dx, dy),
            textcoords="offset points",
            ha="right" if dx < 0 else "left",
            va="center",
            fontsize=7.5,
        )
    r = np.corrcoef(a, b)[0, 1]
    p.text(
        midpoint,
        419,
        f"Descriptive linear fit (R² = {r**2:.3f}, n = {len(a)})",
        "center",
        bold=True,
        size=7.5,
    )
    p.save("Fig1_genomic_reconciliation_and_cross_assembly")
