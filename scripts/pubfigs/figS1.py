"""Concordance with the reference engine and the original pairing sensitivity."""

from scripts.pubfigs.style import (
    BLUE,
    CAL,
    GRAY,
    INK,
    LIGHT,
    MM,
    ORANGE,
    PAIR,
    PLUM,
    SOFT,
    Plate,
    csv,
    metadata,
    scale,
)


def sensitivity():
    p = Plate(150 * MM)
    base = "g4_engine_benchmark/"
    criteria = metadata(base + "g4_prespecified_criteria.json")
    thresholds = criteria["prespecified_acceptance_criteria"]
    n = criteria["heldout_scaffolds"]["count"]
    p.panel(9, "A", f"Search concordance on {n} benchmark scaffolds")
    p.line(335, 8, 353, 8, GRAY, 0.6, "--")
    p.text(358, 8, "Prespecified minimum")
    series = [
        ("tm0_vs_blastx", "MMseqs2 GPU vs. BLASTX"),
        ("diamond_vs_blastx", "DIAMOND vs. BLASTX"),
        ("diamond_rc_f15_vs_blastx", "DIAMOND RC F15 vs. BLASTX"),
        ("cpu_min50_vs_gpu", "MMseqs2 CPU vs. GPU"),
    ]
    values = []
    for i, (key, label) in enumerate(series):
        metrics = metadata(base + f"scaffolds_{key}/benchmark_metrics.json")
        ov = metrics["locus_overlap"]
        values.append(
            [
                ov["interval_f1"],
                ov["bp_f1"],
                metrics["filtered_hsps_spearman_rho"],
                metrics["loci_spearman_rho"],
            ]
        )
        p.text(122, 56 + 21 * i, label, "right", bold=i == 0)
    tests = [
        ("Interval F1", "interval_f1_min_at_iou_0_5", [0, 0.5, 1]),
        ("Base-pair F1", "bp_f1_min", [0, 0.5, 1]),
        ("HSP counts\nSpearman ρ", "family_hsp_spearman_min", [0.9, 0.95, 1]),
        ("Interval counts\nSpearman ρ", "family_loci_spearman_min", [0.9, 0.95, 1]),
    ]
    for j, (title, key, ticks) in enumerate(tests):
        origin = 133 + 89 * j
        f = scale(origin, 50, ticks[0], ticks[-1])
        p.text(origin + 25, 32, title, "center", bold=True)
        p.axis(f, ticks, None, 132, lambda n: f"{n:g}")
        p.line(f(thresholds[key]), 43, f(thresholds[key]), 132, GRAY, 0.55, "--")
        for i, scores in enumerate(values):
            y = 56 + 21 * i
            c = PLUM if i == 0 else GRAY
            if ticks[0] == 0:
                p.line(origin, y, f(scores[j]), y, c if i == 0 else SOFT, 1)
            p.dot(f(scores[j]), y, c, size=4.8)
            p.text(origin + 56, y, f"{scores[j]:.3f}", bold=i == 0)

    def assigned(engine):
        return set(
            csv(
                base + f"gff3_{engine}/interval_gene_reconciliation.csv",
                usecols=["Assigned_Gene_ID"],
            ).Assigned_Gene_ID.dropna()
        )

    ref, cand = assigned("blastx"), assigned("mmseqs")
    counts = [len(ref - cand), len(ref & cand), len(cand - ref)]
    p.text(4, 164, "Annotated genes", bold=True)
    p.stack(133, 164, 255, 9, counts, [INK, SOFT, PLUM])
    p.text(403, 164, f"Jaccard {counts[1] / sum(counts):.1%}")
    for x, c, label, n in zip(
        [133, 229, 310],
        [INK, SOFT, PLUM],
        ["BLASTX only", "Shared", "MMseqs2 only"],
        counts,
    ):
        p.key(x, 180, c, f"{label} ({n})")

    pair = csv(CAL + f"pairing_sensitivity_{PAIR}.csv")
    libraries = csv("revision_statistics/S9g_Libraries.csv", index_col="SRR")
    scolex = sorted(libraries.loc[libraries.Tissue == "scolex", "Label"])
    walls = set(libraries.loc[libraries.Tissue == "vesicular_wall", "Label"])
    p.panel(
        209,
        "B",
        f"Pair assignments in the moderated t analysis (n = {pair.N_Tested.iloc[0]:,} genes)",
    )
    p.text(7, 229, "Design", bold=True)
    for j, name in enumerate(scolex):
        p.text(77 + 21 * j, 229, name, "center", bold=True)
    p.key(142, 229, BLUE, "Higher in scolex")
    p.key(227, 229, ORANGE, "Higher in wall")
    p.text(397, 229, "Overlap with nominal", "center", bold=True)
    f = scale(143, 162, 0, 1000)
    g = scale(337, 109, 0, 1)
    for i, r in enumerate(pair.itertuples()):
        unpaired = r.Mode.startswith("Unpaired")
        title = (
            "Nominal pairs"
            if r.Is_Nominal_Pairing
            else ("Unpaired" if unpaired else f"Alternative {r.Permutation_Index}")
        )
        y = 251 + i * 21 + (6 if unpaired else 0)
        if unpaired:
            p.line(6, y - 14, 476, y - 14, LIGHT, 0.55)
            assignment = dict.fromkeys(scolex, "—")
        else:
            assignment = {}
            for pair_key in r.Pairing_Map.split("|"):
                a, b = pair_key.split(":")
                assignment[libraries.at[a, "Label"]] = libraries.at[b, "Label"]
            assert sorted(assignment) == scolex and set(assignment.values()) == walls
        p.text(7, y, title, bold=r.Is_Nominal_Pairing)
        for j, name in enumerate(scolex):
            p.text(
                77 + 21 * j, y, assignment[name], "center", bold=r.Is_Nominal_Pairing
            )
        p.stack(f(0), y, f(r.N_Total_DE) - f(0), 8, [r.N_Up, r.N_Down], [BLUE, ORANGE])
        p.text(f(r.N_Total_DE) + 5, y, f"{r.N_Total_DE:,}")
        p.line(g(0), y, g(r.Jaccard_Vs_Nominal), y, SOFT, 1.4)
        p.dot(g(r.Jaccard_Vs_Nominal), y, INK, size=4)
        p.text(g(r.Jaccard_Vs_Nominal) + 5, y, f"{r.Jaccard_Vs_Nominal:.3f}")
    p.axis(f, [0, 250, 500, 750, 1000], None, 398, lambda n: f"{n:,}")
    p.axis(g, [0, 0.25, 0.5, 0.75, 1], None, 398)
    p.text(f(500), 417, "Differentially expressed genes", "center")
    p.text(g(0.5), 417, "Jaccard index", "center")
    p.save("FigS1_g4_engine_benchmark_and_pairing_sensitivity")
