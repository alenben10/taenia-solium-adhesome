"""Overlapping properties of the catalogue and coverage by a whole-cyst dataset."""

import numpy as np
import pandas as pd

from scripts.pubfigs.style import (
    CAL,
    GRAY,
    INK,
    LIGHT,
    MASTER,
    MM,
    PLUM,
    SOFT,
    T1,
    TIERS,
    TN,
    WHITE,
    Plate,
    csv,
    metadata,
    scale,
)


def validation():
    p = Plate(135 * MM)
    d = csv(MASTER, index_col="Gene_ID")
    broad = ["Broad_Metazoan_Or_Platyhelminth", "Broad_Eukaryotic_Observed"]
    p.panel(9, "A", "Broad ortholog scope")
    p.panel(9, "B", "Detection in whole-cyst proteomics", x=289)
    p.key(20, 26, GRAY, "Non-flatworm metazoans")
    p.key(147, 26, SOFT, "Fungal outgroup")
    p.key(303, 26, INK, "Any detection", "o")
    p.key(389, 26, WHITE, "≥2 peptides", "s", INK)
    f = scale(119, 126, 0, 100)
    g = scale(303, 146, 0, 70)
    for i, k in enumerate(TIERS):
        y = 45 + i * 18
        group = d[d.Evidence_Tier == k]
        val = group.Observed_Ortholog_Scope.value_counts(normalize=True).reindex(
            broad, fill_value=0
        )
        p.text(113, y, TN[k], "right", bold=k == T1)
        p.stack(f(0), y, f(100) - f(0), 8, [*val, 1 - val.sum()], [GRAY, SOFT, WHITE])
        p.text(f(100 * val.sum()) + 4, y, f"{100 * val.sum():.1f}", bold=k == T1)
        c = PLUM if k == T1 else INK
        any_ms = 100 * group.Detected_in_Cyst_Proteome.mean()
        high_ms = 100 * group.Proteomics_HighConf_2Peptides.mean()
        p.line(g(0), y, g(70), y, LIGHT, 0.4)
        p.line(g(high_ms), y + 2.3, g(any_ms), y - 2.3, c, 0.8)
        p.dot(g(high_ms), y + 2.3, WHITE, "s", 4, c, 0.7)
        p.dot(g(any_ms), y - 2.3, c, "o", 4.5, mew=0.3)
        p.text(g(any_ms) + 6, y - 2.3, f"{any_ms:.1f}", bold=k == T1)
    p.axis(f, [0, 25, 50, 75, 100], None, 148)
    p.axis(g, [0, 20, 40, 60], None, 148, limits=(0, 70))
    p.text(f(50), 168, "Either broad class (%)", "center")
    p.text(g(35), 168, "Proteins detected (%)", "center")

    t = d[d.Evidence_Tier == T1]
    min_tpm = metadata(CAL + "rnaseq_analysis_manifest.json")["parameters"]["min_tpm"]
    tpm = t[
        [
            "Scolex_Mean_TPM",
            "VesicularWall_Mean_TPM",
            "NonCultured_0h_TPM",
            "Evag_TApos_24_48h_TPM",
            "Evag_TApos_120h_TPM",
        ]
    ]
    attributes = pd.DataFrame(
        {
            "Inclusion by domain + topology": t.Evidence_Tier.eq(T1),
            f"Mean TPM ≥{min_tpm:g} in any of five focal groups": tpm.ge(min_tpm).any(
                axis=1
            ),
            "Higher RNA in scolex": t.Scolex_vs_Wall_DE.eq("Up"),
            "Either broad class": t.Observed_Ortholog_Scope.isin(broad),
            "Cyst protein detected": t.Detected_in_Cyst_Proteome,
        }
    )
    combinations = attributes.value_counts()
    gene = attributes.index[attributes.all(axis=1)].item()
    p.panel(193, "C", f"Concurrent attributes in Tier 1 (n = {len(t)})")
    left = 176
    p.text(left - 24, 242, "Proteins", "right")
    v = scale(277, -67, 0, 25)
    p.line(left, v(0), left, v(25), INK, 0.5)
    for count in (0, 10, 20):
        p.line(left - 3, v(count), left, v(count), INK, 0.5)
        p.text(left - 5, v(count), count, "right")
    p.line(left, 277, 475, 277, INK, 0.5)
    for i, (name, count) in enumerate(attributes.sum().items()):
        y = 294 + i * 18
        p.text(left - 5, y, f"{name} ({count})", "right", color=GRAY if i == 0 else INK)
        p.line(left, y, 475, y, LIGHT, 0.45)
    ordered = sorted(combinations.items(), key=lambda item: all(item[0]))
    for x, (flags, n) in zip(np.linspace(left + 18, 456, len(ordered)), ordered):
        color = PLUM if all(flags) else INK
        p.rect(x - 8, (v(n) + 277) / 2, 16, 277 - v(n), color)
        p.text(x, v(n) - 6, n, "center")
        # The constant first row records selection, not another observation.
        selected = np.flatnonzero(flags[1:]) + 1
        if len(selected) > 1:
            p.line(x, 294 + 18 * selected.min(), x, 294 + 18 * selected.max(), color, 1)
        for i, yes in enumerate(flags):
            if i == 0:
                p.dot(x, 294, SOFT, size=4)
                continue
            p.dot(
                x,
                294 + 18 * i,
                color if yes else WHITE,
                size=5,
                edge=color if yes else SOFT,
                mew=0.55,
            )
        if all(flags):
            p.text(x + 15, 232, gene, "right", color=PLUM, bold=True)
            p.line(x, 239, x, v(n) - 13, PLUM, 0.55)
    p.save("Fig6_orthology_and_cyst_proteomics")
