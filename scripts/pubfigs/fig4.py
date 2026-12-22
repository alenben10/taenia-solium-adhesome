"""Publication figure builder using the locked shared Iris style."""

import numpy as np

from scripts.pubfigs.style import AC, AM, AUDIT, GRAY, INK, PALE, Plate, csv, scale


def completeness():
    p = Plate(570)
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
        p.assembly(y, k)
        p.line(104, y, f(r.Contig_N50 / 1e3), y, AC[k], 1.6)
        p.dot(f(r.Contig_N50 / 1e3), y, AC[k], AM[k], 7)
        for x, v in [
            (315, f"{r.Contig_N50:,.0f}"),
            (380, f"{r.Nuclear_Sequences:,.0f}"),
            (438, f"{r.Nuclear_bp / 1e6:.2f}"),
            (488, int(r.MtDNA_Sequences)),
        ]:
            p.text(x, y, v, "center")
    p.panel(169, "B", "miniprot alignment classes of WBPS18 proteins by cohort")
    labels = {
        "Complete": "Single\ncomplete",
        "Multi_Copy_Candidate": "Multi-\ncopy",
        "Intact_Frameshift_Or_Stop": "Shift /\nstop",
        "Edge_Truncated_ContigBoundary": "Seq.\nedge",
        "Partial_Internal": "Internal\npartial",
        "Multi_Contig_Split": "Seq.\nsplit",
        "Unmapped": "Unmapped",
    }
    cols = [103, 147, 182, 216, 251, 285, 327]
    count_right = [115, 152, 187, 221, 256, 290, 332]
    p.headers(193, [*zip(cols, labels.values()), (432, "Fragmented (%)")])
    frag = scale(366, 105, 0, 6)
    for j, (suffix, title) in enumerate(
        [
            ("all_proteome", "Whole proteome"),
            ("tier1_2_ambig", "Tiers 1–2 and ambiguous models"),
            ("tier1", "Tier 1 surface / secreted candidates"),
        ]
    ):
        a = csv(f"assembly_audit_{suffix}/cross_assembly_summary.csv", index_col=0).loc[
            list(AC)
        ]
        assert a[list(labels)].sum(axis=1).eq(a.Total_Proteins_Evaluated).all()
        assert np.allclose(
            (a.Complete + a.Multi_Copy_Candidate) * 100 / a.Total_Proteins_Evaluated,
            a.Complete_Pct,
            atol=0.005,
        )
        assert np.allclose(
            (a.Edge_Truncated_ContigBoundary + a.Multi_Contig_Split)
            * 100
            / a.Total_Proteins_Evaluated,
            a.Fragmented_Pct,
            atol=0.005,
        )
        y0 = 216 + j * 106
        p.rect(12, y0, 493, 16, PALE)
        p.text(
            16, y0, f"{title} (n = {a.Total_Proteins_Evaluated.iloc[0]:,})", bold=True
        )
        p.line(frag(0), y0 + 11, frag(0), y0 + 92, GRAY, 0.7)
        p.grid(frag, [3, 6], y0 + 11, y0 + 92)
        if j == 2:
            p.axis(frag, [0, 3, 6], None, y0 + 92)
        for i, (k, r) in enumerate(a.iterrows()):
            y = y0 + 22 + 20 * i
            if i % 2:
                p.rect(12, y, 493, 19, "#F7F9FB", z=1)
            p.assembly(y, k)
            for x, col in zip(count_right, labels, strict=True):
                p.text(
                    x,
                    y,
                    f"{r[col]:,.0f}",
                    "right",
                    INK if r[col] else GRAY,
                    bold=col == "Complete",
                )
            p.rect(frag(0), y, frag(r.Fragmented_Pct) - frag(0), 8, AC[k], z=4)
            p.text(504, y, f"{r.Fragmented_Pct:.2f}", "right", bold=True)
    p.note(
        544,
        "Counts are per WBPS18 query protein. Multi-copy denotes ≥2 complete candidate "
        "placements (summed with single complete in Table 2).",
    )
    p.note(
        556,
        "Fragmentation combines sequence-edge truncations and multisequence splits. "
        "Shift / stop denotes a full-span alignment with a frameshift or stop.",
    )
    p.save("Fig4_cross_assembly_miniprot_completeness")


