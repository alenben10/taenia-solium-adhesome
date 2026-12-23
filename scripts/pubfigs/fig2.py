"""Catalogue composition and overlap of similarity labels with retained domains."""

import numpy as np
import pandas as pd

from scripts.pubfigs.style import (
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
    scale,
)


def proteome():
    p = Plate(135 * MM)
    cat = csv(MASTER)
    t = cat[cat.Evidence_Tier == T1]
    counts = cat.Evidence_Tier.value_counts()
    p.panel(9, "A", f"WBPS18 proteins (n = {len(cat):,})")
    f = scale(120, 98, 1, 4)
    for i, k in enumerate(TIERS):
        y = 31 + i * 17
        n = counts[k]
        x = f(np.log10(n))
        p.text(114, y, TN[k], "right", bold=k == T1)
        p.dot(x, y, PLUM if k == T1 else INK, size=4.5)
        p.text(
            x + 5,
            y,
            f"{n:,}",
            bold=k == T1,
            bbox=dict(facecolor=WHITE, edgecolor="none", pad=0.5),
        )
    p.axis(f, range(1, 5), 24, 130, lambda v: f"{10**v:,}")
    p.text(f(2.5), 152, "Proteins (log scale)", "center")

    p.panel(9, "B", "Cadherin evidence in Tier 1", x=256)
    flags = pd.DataFrame(
        {
            "Cadherin label": t.Legacy_Regex_Families.str.contains(
                r"(?:^|;)Cadherin(?:;|$)", na=False
            ),
            "Protocadherin label": t.Legacy_Regex_Families.str.contains(
                r"(?:^|;)Protocadherin(?:;|$)", na=False
            ),
            "Pfam domain": t.Pfam_Accessions.str.contains(
                "PF00028|PF08266|PF16184", na=False
            ),
        }
    )
    # One column per observed combination, including the no-evidence group.
    groups = flags.value_counts().sort_index(ascending=False)
    p.text(329, 64, "Proteins", "right")
    v = scale(95, -60, 0, 45)
    p.line(345, v(0), 345, v(45), INK, 0.5)
    for n in (0, 20, 40):
        p.line(342, v(n), 345, v(n), INK, 0.5)
        p.text(340, v(n), n, "right")
    p.line(345, 95, 476, 95, INK, 0.5)
    for j, label in enumerate(flags):
        p.text(341, 110 + 17 * j, f"{label} ({flags[label].sum()})", "right")
        p.line(345, 110 + 17 * j, 476, 110 + 17 * j, LIGHT, 0.4)
    for i, (key, n) in enumerate(groups.items()):
        x = 356 + i * 22
        c = PLUM if all(key) else INK
        p.rect(x - 5, (v(n) + 95) / 2, 10, 95 - v(n), c if any(key) else SOFT)
        p.text(x, v(n) - 6, n, "center")
        active = np.flatnonzero(key)
        if len(active):
            p.line(x, 110 + 17 * active.min(), x, 110 + 17 * active.max(), c, 1)
        else:
            p.text(x - 10, v(n) + 5, "None of the three", "right", color=GRAY)
        for j, flag in enumerate(key):
            p.dot(
                x,
                110 + 17 * j,
                c if flag else WHITE,
                size=4.5,
                edge=c if flag else SOFT,
                mew=0.5,
            )

    p.panel(177, "C", "Retained domain architectures and predicted topology in Tier 1")
    cols = ["Secreted", "Secreted_TM", "Transmembrane"]
    arch = pd.crosstab(t.Domain_Architecture, t.Topology_Class)[cols]
    ranked = arch.sum(axis=1).sort_values(ascending=False, kind="stable")
    main = arch.loc[ranked[ranked >= 3].index]
    pooled = arch.drop(main.index)
    pooled_counts = pooled.sum()
    main.loc[f"{len(pooled)} architectures, {pooled_counts.sum()} proteins"] = (
        pooled_counts
    )
    positions = [120, 237, 347]
    for x, key, label in zip(
        positions, cols, ["Signal peptide only", "Signal peptide + TM", "TM only"]
    ):
        p.text(x, 196, f"{label} ({arch[key].sum()})", bold=True)
    for i, (name, row) in enumerate(main.iterrows()):
        y = 215 + i * 15
        p.text(113, y, name, "right")
        for x, n in zip(positions, row):
            start = x + 6 * n + 13 if n else x
            if start < x + 88:
                p.line(start, y, x + 95, y, LIGHT, 0.4, z=1)
            for j in range(n):
                p.rect(x + 6 * j, y, 4.7, 6.2, PLUM if "Cadherin" in name else GRAY)
            if n:
                p.text(x + 6 * n + 3, y, n)
    p.key(120, 371, PLUM, "Cadherin-related architecture shown separately")
    p.key(312, 371, GRAY, "Other or pooled architecture")
    p.save("Fig2_proteome_deconvolution_architecture")
