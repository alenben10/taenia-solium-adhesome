"""Publication figure builder using the locked shared Iris style."""

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch
from matplotlib.transforms import Affine2D

from scripts.pubfigs.style import (
    BLUE,
    CAL,
    GRAY,
    JADE,
    LIGHT,
    MID,
    PAIR,
    PALE,
    WHITE,
    WINE,
    Plate,
    csv,
    metadata,
    scale,
)


def sensitivity():
    p = Plate(494)
    folder = "g4_engine_benchmark/"
    gate = metadata(folder + "g4_gate_decision.json")
    n = next(k for k in gate if k.startswith("heldout_scaffolds")).split("_")[2]
    p.panel(15, "A", f"G4 engine concordance on {n} held-out scaffolds")
    p.text(12, 43, "Candidate vs. reference", color=GRAY, bold=True, size=7.5)
    p.text(286, 15, "Concordance", bold=True, size=7.5)
    # Steepen the ramp between 0.615 and 0.681 for legible black and white labels.
    concordance = LinearSegmentedColormap.from_list(
        "concordance",
        [
            (0, "#F4F7FA"),
            (1 / 3, "#AAC5D4"),
            (0.61, "#6592B0"),
            (0.69, "#365F7F"),
            (1, "#112C4C"),
        ],
    )
    # Overlap adjacent swatches to prevent white seams in antialiased PDF proofs.
    bar = scale(345, 94, 0, 1)
    for i in range(120):
        x = bar(i / 120)
        p.rect(x, 12, min(94 / 120 + 0.5, bar(1) - x), 7, concordance(i / 119))
    for tick in (0, 0.5, 1.0):
        p.line(bar(tick), 15.5, bar(tick), 17.5, GRAY)
        p.text(bar(tick), 23, tick, "center", size=7.5)
    centers = (227, 289, 351, 413)
    p.headers(
        43,
        [
            (170, "Intervals\n(cand./ref.)"),
            (centers[0], "Interval F1"),
            (centers[1], "Base-pair F1"),
            (centers[2], "Family count\nPearson r"),
            (centers[3], "Primary family\nagreement"),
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
            centers,
            [
                ov["interval_f1"],
                ov["bp_f1"],
                metrics["loci_pearson_r"],
                ov["primary_family_agreement"],
            ],
        ):
            color = concordance(val)
            p.rect(x - 30.5, y, 61, 23, color)
            rgb = np.asarray(color[:3])
            linear = np.where(
                rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4
            )
            luminance = linear @ [0.2126, 0.7152, 0.0722]
            p.text(
                x,
                y,
                f"{val:.3f}",
                "center",
                WHITE if luminance < 0.179 else "#000000",
                bold=True,
            )
        count = ov["merged_candidate_count"]
        if count:
            p.fig.add_artist(
                FancyBboxPatch(
                    (475 - 11, p.h - y - 6.5),
                    22,
                    13,
                    boxstyle="round,pad=0,rounding_size=6.5",
                    transform=Affine2D().scale(1 / 72) + p.fig.dpi_scale_trans,
                    facecolor="#F7E8ED",
                    edgecolor=WINE,
                    linewidth=0.5,
                )
            )
        p.text(475, y, count, "center", WINE if count else GRAY, bold=bool(count))
    p.note(
        173,
        "Darker shading indicates higher concordance. Merged candidate intervals flag potential intron bridging.",
    )
    p.note(
        186,
        "RC F15: range culling with frameshift penalty 15. Final row compares CPU (≥50 aa) vs. GPU (≥30 aa).",
    )
    pair = csv(CAL + f"pairing_sensitivity_{PAIR}.csv")
    p.panel(
        211,
        "B",
        f"{pair.BioProject.iloc[0]} pairing sensitivity for scolex vs. vesicular wall",
    )
    f = scale(102, 151, 0, 1000)
    g = scale(317, 150, 0, 1)
    p.headers(
        236,
        [
            (f(500), "Differentially expressed genes"),
            (g(0.5), "Jaccard vs. nominal pairing"),
        ],
    )
    p.axis(f, [0, 250, 500, 750, 1000], 248, 393, lambda n: f"{n:,}")
    p.axis(g, [0, 0.25, 0.5, 0.75, 1.0], 248, 393)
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
        if r.Is_Nominal_Pairing:
            p.rect(12, y, 493, 18, PALE, 1)
        p.rect(
            102,
            y,
            f(r.N_Total_DE) - 102,
            9,
            BLUE if r.Is_Nominal_Pairing else "#7393AA",
            4,
        )
        p.text(271, y, r.N_Total_DE, "center")
        p.line(g(0), y, g(r.Jaccard_Vs_Nominal), y, JADE, 1)
        p.dot(
            g(r.Jaccard_Vs_Nominal),
            y,
            JADE if r.Is_Nominal_Pairing else WHITE,
            size=5,
            edge=JADE,
        )
        p.text(503, y, f"{r.Jaccard_Vs_Nominal:.3f}", "right")
    nominal = pair[pair.Is_Nominal_Pairing].squeeze()
    overlap = nominal.Primary_Engine_DE_Overlap
    de = csv(CAL + f"de_{PAIR}.csv")
    tested = de[de.DE_Tested]
    primary = tested.DE_Status.isin(["Up", "Down"]).sum()
    params = metadata(CAL + "rnaseq_analysis_manifest.json")["parameters"]
    assert pair.N_Tested.eq(nominal.N_Tested).all()
    p.note(
        418,
        f"Moderated t-test calls: BH P ≤ {params['fdr_threshold']:g}, "
        f"|log₂ FC| ≥ {params['lfc_threshold']:g} ({nominal.N_Tested:,} genes tested). "
        "Cyst pairing is inferred from sample labels.",
    )
    p.line(12, 431, 505, 431, LIGHT)
    p.text(12, 445, "Shared across pairings", bold=True)
    p.text(258, 445, "Nominal calls also detected by DESeq2", bold=True)
    p.text(12, 462, f"{nominal.Robust_DE_All_Pairings_Count} genes", bold=True, size=10)
    p.text(
        258,
        462,
        f"{overlap} / {nominal.N_Total_DE}  ({overlap / nominal.N_Total_DE:.1%})",
        bold=True,
        size=10,
    )
    p.note(
        479,
        f"Intersection of all {pair.Mode.str.endswith('Paired').sum()} paired call sets. Unpaired calls excluded.",
    )
    p.note(
        479,
        f"Primary DESeq2 called {primary:,} / {len(tested):,} tested genes (Figure 5).",
        258,
    )
    p.save("FigS1_g4_engine_benchmark_and_pairing_sensitivity")
