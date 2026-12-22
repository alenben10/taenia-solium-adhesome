"""Publication figure builder using the locked shared Iris style."""

import numpy as np
import pandas as pd

from scripts.pubfigs.fig5 import short_domain
from scripts.pubfigs.style import (
    BLUE,
    CAL,
    GRAY,
    JADE,
    LIGHT,
    MASTER,
    MID,
    NON,
    PALE,
    T1,
    TIERS,
    WHITE,
    WINE,
    Plate,
    csv,
    metadata,
    scale,
    sci,
)


def validation():
    p = Plate(632)
    orth = csv("orthology_context/orthology_summary_by_tier.csv", index_col=0).loc[
        TIERS
    ]
    # Direct count columns double as the key. Ordered luminance expresses
    # progressively narrower recorded scope. Missing records are separate.
    scopes = {
        "Broad_Eukaryotic_Observed": ("Broad\neuk.", "#172C46"),
        "Broad_Metazoan_Or_Platyhelminth": ("Broad meta.\n/ platy.", "#335D81"),
        "Platyhelminth_Observed": ("Platy.", "#618BA4"),
        "Cestode_Observed": ("Cestode", "#90AFBD"),
        "Taenia_Observed_Only": ("Taenia\nonly", "#BDD0D8"),
        "No_WBPS_Ortholog_Recorded": ("No\nrecord", "#DCE4EB"),
    }
    assert orth.N_Unclassified_Ortholog_Observed.eq(0).all()
    p.panel(15, "A", "Observed WBPS18 Compara ortholog scope")
    p.note(
        32,
        "Broad eukaryotic and broad metazoan / platyhelminth are separate classes. Missing records alone cannot establish lineage specificity.",
    )
    cols = [288, 326, 362, 394, 424, 450]
    p.headers(
        60,
        [
            (131, "Genes"),
            (209.5, "Share of genes (%)"),
            (489, "Broad meta.\n/ platy. (%)"),
        ],
    )
    for x, (title, c) in zip(cols, scopes.values()):
        p.rect(x - 9, 45, 18, 4, c, edge=MID, lw=0.45, z=4.5)
        p.text(x, 60, title, "center", GRAY, True, 7.5)
    bar_width = 123
    f = scale(148, bar_width, 0, 100)
    ticks = [0, 25, 50, 75, 100]
    for tick in ticks:
        p.line(f(tick), 74, f(tick), 176, MID, 0.6, "--", 0.35, z=1)
    p.axis(f, ticks, None, 176)
    for i, (k, r) in enumerate(orth.iterrows()):
        y = 82 + i * 17
        p.tier(12, y, k)
        counts = [r["N_" + s] for s in scopes]
        assert sum(counts) == r.Total_Genes
        p.stack(f(0), y, bar_width, 10, counts, [c for _, c in scopes.values()])
        p.rect(f(0), y, bar_width, 10, "none", edge=MID, lw=0.45, z=4.5)
        p.text(131, y, f"{r.Total_Genes:,}", "center")
        for x, n in zip(cols, counts):
            p.text(x, y, f"{n:,}", "center")
        p.text(
            489,
            y,
            f"{100 * r.N_Broad_Metazoan_Or_Platyhelminth / r.Total_Genes:.1f}",
            "center",
            bold=True,
        )
    ms = csv("cyst_proteomics/proteomics_support_by_tier.csv")
    ms = ms[ms.Comparator_Tier == NON].set_index("Evidence_Tier").loc[TIERS]
    p.panel(203, "B", "Larval cyst proteomics support")
    p.text(505, 203, "Navarrete-Perea et al. (2017)", "right", GRAY)
    p.key(12, 220, BLUE, "Any detection", "o")
    p.key(112, 220, WHITE, "≥2 peptides", "D", JADE)
    p.headers(
        237,
        [
            (211, "Detection rate (%)"),
            (317, "Any (%)"),
            (368, "≥2 pep. (%)"),
            (418, "OR"),
            (474, "BH FDR"),
        ],
    )
    f = scale(140, 144, 0, 70)
    p.axis(f, [0, 20, 40, 60], 247, 344, limits=(0, 70))
    reference = ms.at[NON, "Any_Detected_Pct"]
    p.line(f(reference), 247, f(reference), 344, GRAY, 0.75, "--", 0.7)
    p.line(257, 220, 272, 220, GRAY, 0.75, "--", 0.7)
    p.note(220, f"Non-adhesin detection ({reference:.1f}%)", 277)
    for i, (k, r) in enumerate(ms.iterrows()):
        y = 255 + i * 16
        p.tier(12, y, k)
        a, b = r.Any_Detected_Pct, r.HighConf_2Pep_Pct
        # Offset the two outcomes vertically, preserving exact ties.
        p.line(f(a), y - 3.5, f(b), y + 3.5, GRAY, 1.1)
        p.dot(f(a), y - 3.5, BLUE, "o", 5.8)
        p.dot(f(b), y + 3.5, WHITE, "D", 4.8, JADE)
        for x, n in [(317, a), (368, b)]:
            p.text(x, y, f"{n:.1f}", "center")
        sig = k != NON and r.BH_FDR_Greater < 0.05
        p.text(
            418, y, f"{r.Odds_Ratio:.2f}" if k != NON else "Ref.", "center", bold=sig
        )
        p.text(
            474,
            y,
            sci(r.BH_FDR_Greater) if k != NON else "—",
            "center",
            bold=sig,
            size=8,
        )
    p.note(
        365,
        "Odds ratios and one-sided Fisher tests compare any detection with non-adhesins. Bold OR and BH FDR indicate BH FDR < 0.05.",
    )
    m = csv(MASTER, index_col="Gene_ID")
    t = m[m.Evidence_Tier == T1]
    cutoff = metadata(CAL + "rnaseq_analysis_manifest.json")["parameters"]["min_tpm"]
    tracks = pd.DataFrame(
        {
            "Domain + topology": t.Evidence_Tier.eq(T1),
            f"RNA ≥{cutoff:g} TPM": t.filter(regex="TPM$").ge(cutoff).any(axis=1),
            "Scolex upregulated": t.Scolex_vs_Wall_DE.eq("Up"),
            "Broad meta. / platy.": t.Observed_Ortholog_Scope.eq(
                "Broad_Metazoan_Or_Platyhelminth"
            ),
            "Cyst MS detection": t.Detected_in_Cyst_Proteome,
        }
    )
    p.panel(
        382,
        "C",
        f"Evidence overlap among Tier 1 surface and secreted candidates (n = {len(t)})",
    )
    baseline, max_height = 464, 44
    first_row, row_step = 481, 15.5
    frame_top = baseline - max_height - 12
    frame_bottom = first_row + (len(tracks.columns) - 1) * row_step + 11
    p.text(12, baseline - 5, "Evidence", bold=True)
    p.text(122, baseline - 5, "Total", "center", bold=True)
    p.text(327, 398, "Genes per exact combination", "center", bold=True)
    for i, (label, n) in enumerate(tracks.sum().items()):
        y = first_row + i * row_step
        p.text(12, y, label)
        p.text(122, y, n, "center", bold=True)
        p.rect(150, y, 355, 12, PALE if i % 2 == 0 else WHITE)
    combos = tracks.value_counts()
    assert combos.sum() == len(t)
    gene = tracks.index[tracks.all(axis=1)].item()
    lead = t.loc[tracks["Scolex upregulated"], "Scolex_vs_Wall_log2FC"].idxmax()
    # Highlight entire intersections. The 4/5 example shares its column with other genes.
    highlights = {
        tuple(tracks.loc[lead]): (WINE, "D", "#FAF1F4"),
        tuple(tracks.loc[gene]): (JADE, "s", "#E5F4F0"),
    }
    assert combos.loc[tuple(tracks.loc[gene])] == 1
    ordered = sorted(combos.items(), key=lambda item: all(item[0]))
    p.line(150, baseline, 505, baseline, MID, 0.55, z=2.75)
    for x, (key, n) in zip(np.linspace(168, 486, len(combos)), ordered):
        h = n * max_height / combos.max()
        c, marker, fill = highlights.get(key, (BLUE, "o", None))
        if key in highlights:
            p.rect(
                x - 14,
                (frame_top + frame_bottom) / 2,
                28,
                frame_bottom - frame_top,
                fill,
                z=2.5,
                edge=c,
            )
        p.rect(x - 9, baseline - h / 2, 18, h, c, z=3)
        p.text(x, baseline - 8 - h, n, "center", bold=True)
        loc = np.flatnonzero(key)
        p.line(
            x,
            first_row + loc.min() * row_step,
            x,
            first_row + loc.max() * row_step,
            c,
            1.2,
        )
        for i, on in enumerate(key):
            p.dot(
                x,
                first_row + i * row_step,
                c if on else LIGHT,
                marker if on else "o",
                size=7 if on else 4.5,
            )
    broad = tracks["Broad meta. / platy."].sum()
    euk = t.index[t.Observed_Ortholog_Scope.eq("Broad_Eukaryotic_Observed")].item()
    p.note(
        567,
        "Filled symbols mark shared evidence. RNA detection requires the threshold in any condition mean in the integrated catalog.",
    )
    p.note(
        579,
        f"The {broad} genes have broad metazoan / platyhelminth orthologs. One more Tier 1 gene ({euk}) is broad eukaryotic.",
    )
    for y, k, info in [
        (
            598,
            lead,
            f"{short_domain(t.at[lead, 'Domain_Architecture'])} · Largest Tier 1 scolex log₂ FC ({t.at[lead, 'Scolex_vs_Wall_log2FC']:+.2f}). No matched cyst MS record.",
        ),
        (
            618,
            gene,
            f"{t.at[gene, 'Domain_Architecture']} · Scolex upregulation and {int(t.at[gene, 'Proteomics_Peptide_Count'])} cyst MS peptides.",
        ),
    ]:
        c, marker, fill = highlights[tuple(tracks.loc[k])]
        p.rect(12, y, 13, 13, fill, edge=c)
        p.dot(18.5, y, c, marker, 7)
        p.text(30, y, k, bold=True)
        p.text(108, y, f"{tracks.loc[k].sum()}/{len(tracks.columns)} layers", bold=True)
        n = combos.loc[tuple(tracks.loc[k])]
        membership = f"1 of {n}" if n > 1 else "Unique"
        p.text(160, y, f"{membership}  ·  {info}")
    p.save("Fig6_orthology_and_cyst_proteomics")
