"""Anatomical DESeq2 estimates and their sensitivity to design and background."""

import numpy as np

from scripts.pubfigs.style import (
    BLUE,
    CAL,
    GRAY,
    INK,
    LIGHT,
    MID,
    MM,
    ORANGE,
    PAIR,
    PLUM,
    SOFT,
    T1,
    WHITE,
    Plate,
    csv,
    scale,
)


def expression():
    p = Plate(180 * MM)
    d = csv(CAL + f"de_{PAIR}.csv")
    d = d[d.DE_Tested]
    genes = csv("revision_statistics/S9h_Tissue.csv").sort_values(
        "log2FC", ascending=False
    )
    assert set(genes.Gene_ID) == set(
        d.loc[(d.Evidence_Tier == T1) & d.DE_Status.isin(["Up", "Down"]), "Gene_ID"]
    )
    p.panel(9, "A", f"Scolex versus vesicular wall (n = {len(d):,})")
    ax = p.ax(32, 35, 175, 107)
    ax.set(
        xlim=(-9, 9),
        ylim=(-1, 43),
        yticks=[0, 10, 20, 30, 40],
        xticks=range(-8, 9, 2),
        xlabel="log₂ fold change",
        ylabel="−log₁₀ BH-adjusted P",
    )
    for v in (-1, 1):
        ax.axvline(v, ls="--", c=MID, lw=0.5)
    ax.axhline(-np.log10(0.05), ls="--", c=MID, lw=0.5)
    bg = d[~d.Gene_ID.isin(genes.Gene_ID)]
    ax.scatter(
        bg.log2FC, -np.log10(bg.padj), color=SOFT, s=4, linewidth=0, rasterized=True
    )
    for tissue, color, m, x, title in [
        ("Wall", ORANGE, "s", 25, "Wall"),
        ("Scolex", BLUE, "o", 125, "Scolex"),
    ]:
        z = genes[genes.Higher_In == tissue]
        p.key(x, 23, color, f"Tier 1, {title.lower()} ({len(z)})", m)
        ax.scatter(
            z.log2FC,
            -np.log10(z.BH_P),
            color=color,
            marker=m,
            s=14,
            edgecolors=WHITE,
            linewidth=0.35,
            zorder=3,
        )

    p.panel(9, "B", "Tier 1 enrichment among scolex increases", x=218)
    p.key(302, 23, PLUM, "Nominal pairs", "o")
    p.key(396, 23, WHITE, "Unpaired", "s", INK)
    data = csv("revision_statistics/S9f_Adjustments.csv").set_index(["Model", "Design"])
    controls = csv("revision_statistics/S9i_Controls.csv").set_index(
        ["Comparison", "Design"]
    )
    f = scale(315, 136, -1, 3)
    p.line(f(0), 33, f(0), 142, MID, 0.5, "--")
    for i, (source, model, title) in enumerate(
        [
            (data, "Overall", "All tested genes"),
            (controls, "Tier 1 vs other SP/TM", "SP or TM subset"),
            (data, "Topology_CMH", "Topology strata"),
            (data, "Topology_Length_Abundance", "Topology, length\nand abundance"),
        ]
    ):
        y = 44 + i * 28
        p.text(309, y, title, "right")
        for offset, design, c, marker in [
            (-5, "Paired", PLUM, "o"),
            (5, "Unpaired", INK, "s"),
        ]:
            r = source.loc[model, design]
            p.whisker(f, np.log2(r.CI_Lower), np.log2(r.CI_Upper), y + offset, c)
            p.dot(
                f(np.log2(r.OR)),
                y + offset,
                PLUM if offset < 0 else WHITE,
                marker,
                4.4,
                c,
                0.75,
            )
            p.text(474, y + offset, f"{r.OR:.2f}", "right")
    p.axis(f, range(-1, 4), None, 142, lambda k: f"{2**k:g}")
    p.text(f(1), 162, "Odds ratio (95% CI)", "center")

    p.panel(188, "C", "Tier 1 tissue differences")
    p.key(17, 206, BLUE, "Higher in scolex", "o")
    p.key(17, 220, ORANGE, "Higher in vesicular wall", "s")
    f = scale(82, 121, -10, 5)
    p.line(f(0), 233, f(0), 479, GRAY, 0.5, "--")
    checks = [
        ("Salmon_Unpaired_Status", "Salmon, U"),
        ("RSEM_Paired_Status", "RSEM, P"),
        ("RSEM_Unpaired_Status", "RSEM, U"),
        ("Unpaired_Moderated_t_Status", "Moderated t, U"),
    ]
    for j, (_, label) in enumerate(checks):
        p.text(220 + j * 15, 231, label, rotation=90, rotation_mode="anchor")
    for i, r in enumerate(genes.itertuples()):
        y = 239 + i * 10.1
        scolex = r.Higher_In == "Scolex"
        color = BLUE if scolex else ORANGE
        if i and genes.Higher_In.iloc[i - 1] != r.Higher_In:
            p.line(7, y - 5.05, 272, y - 5.05, LIGHT, 0.5)
        p.text(76, y, r.Gene_ID, "right")
        p.whisker(f, r.CI_Lower, r.CI_Upper, y, color, cap=1.6)
        p.dot(f(r.log2FC), y, color, "o" if scolex else "s", 3.6, mew=0.3)
        p.line(212, y, 271, y, LIGHT, 0.4)
        for j, (col, _) in enumerate(checks):
            kept = getattr(r, col) == ("Up" if scolex else "Down")
            p.dot(
                220 + j * 15,
                y,
                INK if kept else WHITE,
                size=3.5,
                edge=INK if kept else MID,
                mew=0.5,
            )
    p.axis(f, [-10, -5, 0, 5], None, 479, lambda n: str(n).replace("-", "−"))
    p.text(f(-2.5), 499, "Paired log₂ fold change (95% CI)", "center")
    p.key(216, 485, INK, "Both criteria met", "o")
    p.key(216, 499, WHITE, "One or both missed", "o", MID)

    p.panel(188, "D", "Salmon mapping by library", x=300)
    qc = csv("rnaseq_salmon/salmon_qc_summary.tsv", sep="\t")
    f = scale(374, 100, 0, 65)
    for v, title in [(10, "10%"), (30, "30%")]:
        p.text(f(v), 213, title, "center")
        p.line(f(v), 221, f(v), 479, MID, 0.55, "--")
    blocks = [
        (
            228,
            "Anatomical",
            [
                ("scolex", "Scolex"),
                ("vesicular_wall", "Vesicular wall"),
                ("racemose_wall", "Human subarachnoid\ncyst wall"),
            ],
        ),
        (
            309,
            "Culture",
            [
                ("non_cultured_0h", "Uncultured"),
                ("nonevag_TApos_6h", "TA+ 6 h"),
                ("nonevag_TAneg_6h", "TA− 6 h"),
                ("evag_TApos_24_48h", "TA+ 24–48 h"),
                ("evag_TAneg_24_48h", "TA− 24–48 h"),
                ("evag_TApos_120h", "TA+ POST"),
                ("evag_TAneg_120h", "TA− POST"),
            ],
        ),
        (448, "Egg-derived", [("single_egg", "2 eggs/library")]),
    ]
    observed = 0
    for y0, header, conditions in blocks:
        p.text(306, y0, header, bold=True)
        for j, (condition, label) in enumerate(conditions):
            y = y0 + 17 * (j + 1)
            values = qc.loc[qc.condition == condition, "percent_mapped"]
            observed += len(values)
            p.text(369, y, label, "right")
            p.line(f(0), y, f(65), y, LIGHT, 0.4)
            color = {"scolex": BLUE, "vesicular_wall": ORANGE}.get(condition, INK)
            for k, v in enumerate(values):
                p.dot(
                    f(v), y + 4 * (k - (len(values) - 1) / 2), color, size=3.9, mew=0.35
                )
    assert observed == len(qc)
    p.axis(f, [0, 20, 40, 60], None, 479, limits=(0, 65))
    p.text(f(32.5), 499, "Mapped fragments (%)", "center")
    p.save("Fig5_within_study_rnaseq_expression")
