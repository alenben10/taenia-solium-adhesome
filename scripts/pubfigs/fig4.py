"""Assembly contiguity and alignment status, including individual Tier 1 queries."""

from scripts.pubfigs.style import (
    AN,
    AUDIT,
    GRAY,
    INK,
    LIGHT,
    MASTER,
    MM,
    PLUM,
    SOFT,
    WHITE,
    Plate,
    csv,
    scale,
)


def completeness():
    p = Plate(190 * MM)
    qc = csv(AUDIT, index_col="Assembly").loc[list(AN)]
    p.panel(9, "A", "Nuclear assembly")
    p.panel(9, "B", "Protein alignments", x=213)
    cohorts = [
        ("all_proteome", "Proteome", GRAY, "o"),
        ("tier1_2_ambig", "Audit cohort", INK, "s"),
        ("tier1", "Tier 1", PLUM, "D"),
    ]
    f = scale(88, 95, 0, 180)
    g = scale(223, 110, 82, 100)
    h = scale(365, 108, 0, 6)
    p.text(f(90), 33, "Sequence N50 (kb)", "center", bold=True)
    p.text(g(91), 33, "Complete (%)", "center", bold=True)
    p.text(h(3), 33, "Fragmented (%)", "center", bold=True)
    for i, (k, r) in enumerate(qc.iterrows()):
        y = 55 + i * 24
        p.text(81, y, AN[k], "right")
        val = r.Contig_N50 / 1000
        p.line(f(0), y, f(val), y, SOFT, 1.6)
        p.dot(f(val), y, INK, size=4)
        p.text(f(val) + 5, y, f"{val:.1f}")
        for a, b in [(g(82), g(100)), (h(0), h(6))]:
            p.line(a, y, b, y, LIGHT, 0.4)
    for j, (suffix, label, color, marker) in enumerate(cohorts):
        a = csv(f"assembly_audit_{suffix}/cross_assembly_summary.csv", index_col=0).loc[
            list(AN)
        ]
        p.key(
            [192, 302, 409][j],
            163,
            color,
            f"{label} ({a.Total_Proteins_Evaluated.iloc[0]:,})",
            marker,
        )
        for i, (_, r) in enumerate(a.iterrows()):
            y = 55 + i * 24 + 5 * (j - 1)
            for xy in (g(r.Complete_Pct), h(r.Fragmented_Pct)):
                p.dot(xy, y, color, marker, 4.5, mew=0.4)
    p.axis(f, [0, 60, 120, 180], None, 139)
    p.axis(g, [82, 88, 94, 100], None, 139)
    p.axis(h, [0, 2, 4, 6], None, 139)

    _tier1_alignments(p)
    p.save("Fig4_cross_assembly_miniprot_completeness")


# Use letters as well as color so the table works in monochrome. Each entry
# gives the symbol, label, fill and text color for both the table and its key.
STATUS = {
    "Complete": ("C", "Complete", "#ebeeef", "#263338"),
    "Multi_Copy_Candidate": ("2+", "Multiple complete", "#243442", WHITE),
    "Partial_Internal": ("P", "Partial", WHITE, INK),
    "Edge_Truncated_ContigBoundary": ("E", "Sequence edge", "#f0d399", "#423612"),
    "Multi_Contig_Split": ("S", "Split", "#346f70", WHITE),
    "Intact_Frameshift_Or_Stop": ("F", "Frameshift or stop", "#9c3c29", WHITE),
}


def _tile(p, x, y, status, width=30):
    symbol, _, fill, fg = STATUS[status]
    edge = GRAY if fill == WHITE else "none"
    p.rect(x - width / 2, y, width, 11, fill, edge=edge, lw=0.55)
    p.text(x, y, symbol, "center", color=fg, bold=True)


def _header(p, y, first, columns, labels):
    p.line(5, y - 7, 477, y - 7, INK, 0.6)
    p.text(8, y, first, color=GRAY, bold=True)
    for x, label in zip(columns, labels, strict=True):
        p.text(x, y, label, "center", color=GRAY, bold=True)
    p.line(5, y + 7, 477, y + 7, LIGHT, 0.5)


def _tier1_alignments(p):
    t = csv("assembly_audit_tier1/cross_assembly_gene_matrix.csv", index_col="Gene_ID")
    calls = csv(MASTER, index_col="Gene_ID").loc[t.index, "Scolex_vs_Wall_DE"]
    t["Tissue"] = calls.map(
        {
            "Up": "Scolex",
            "Down": "Wall",
            "Not_Sig": "No call",
            "Low_Count": "No result",
            "Filtered_NA": "No result",
        }
    )
    assert t.Tissue.notna().all()
    n = len(AN)
    fields = [key + "_Status" for key in AN]
    complete = t[fields].isin(["Complete", "Multi_Copy_Candidate"])
    assert t.Assemblies_Present.eq(n).all()
    assert complete.sum(axis=1).eq(t.Assemblies_Complete).all()
    full = t[t.Assemblies_Complete.eq(n)]
    exceptions = t[t.Assemblies_Complete.lt(n)].sort_values(
        ["Assemblies_Complete", "Protein_ID"], ascending=[False, True]
    )

    p.panel(
        182,
        "C",
        "Tier 1 alignment completeness relative to the annotated protein models",
    )
    columns = [122, 211, 295, 370, 446]
    _header(
        p,
        199,
        "Complete in",
        columns,
        ["Models", "Scolex higher", "Wall higher", "No call", "No result"],
    )
    for i, count in enumerate([*range(n, -1, -1), None]):
        y = 212.5 + i * 13
        if count is None:
            group, label = t, "All"
            p.rect(5, y, 472, 13, "#eef1f4")
        else:
            group = t[t.Assemblies_Complete.eq(count)]
            label = f"{count} of {n}"
            if count == n:
                p.rect(5, y, 472, 13, "#eef6f4")
        bold = count in (n, None)
        p.text(8, y, label, bold=bold)
        totals = group.Tissue.value_counts()
        values = [
            len(group),
            *(totals.get(k, 0) for k in ("Scolex", "Wall", "No call", "No result")),
        ]
        for x, value in zip(columns, values, strict=True):
            p.text(x, y, value, "center", bold=bold)
    p.line(5, 284, 477, 284, INK, 0.6)

    # One protein in the 4/4 group has multiple qualifying placements.
    multiple = full[fields].eq("Multi_Copy_Candidate")
    assert multiple.to_numpy().sum() == 1
    protein = full.loc[multiple.any(axis=1), "Protein_ID"].item()
    assembly = next(AN[key] for key in AN if multiple[key + "_Status"].any())
    singles = full[fields].eq("Complete").all(axis=1).sum()
    p.text(
        8,
        294,
        f"Of the {len(full)} models with complete matches in all four assemblies, {singles} had one qualifying placement in each.",
    )
    p.text(
        8,
        305,
        f"{protein} had multiple qualifying placements in {assembly}. This alone does not establish gene duplication.",
    )

    p.text(
        5,
        321,
        f"The {len(exceptions)} candidates with complete alignments in fewer than four assemblies",
        bold=True,
    )
    centers = [111, 166, 242, 328]
    _header(
        p,
        338,
        "Protein ID",
        [*centers, 395, 452],
        [*AN.values(), "Complete", "Higher RNA"],
    )
    for i, row in enumerate(exceptions.itertuples()):
        y = 352 + i * 14
        p.text(8, y, row.Protein_ID)
        for x, field in zip(centers, fields, strict=True):
            _tile(p, x, y, getattr(row, field))
        p.text(395, y, f"{row.Assemblies_Complete}/{n}", "center")
        p.text(452, y, row.Tissue, "center", bold=row.Tissue in ("Scolex", "Wall"))
        p.line(5, y + 7, 477, y + 7, LIGHT, 0.35)
    for x, status in zip([13, 83, 188, 248, 344, 397], STATUS, strict=True):
        _tile(p, x, 526, status, width=15)
        p.text(x + 11, 526, STATUS[status][1])
