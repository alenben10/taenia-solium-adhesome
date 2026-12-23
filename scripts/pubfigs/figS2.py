"""Six anatomical libraries, with each measurement visible and no assumed pairing."""

import numpy as np

from .style import BLUE, CAL, INK, LIGHT, ORANGE, PALE, Plate, csv, scale


def libraries():
    samples = csv("revision_statistics/S9g_Libraries.csv").sort_values("Label")
    genes = csv("revision_statistics/S9h_Tissue.csv").sort_values(
        "log2FC", ascending=False
    )
    tpm = csv(CAL + "expression_tpm_matrix.csv", index_col="Gene_ID")
    values = np.log2(1 + tpm.loc[genes.Gene_ID, samples.SRR])
    p = Plate(502)
    p.panel(9, "A", "Representation of the six tissue libraries")
    p.dot(239, 9, INK)
    p.text(245, 9, "Salmon mapped")
    p.dot(326, 9, "white", marker="s", edge=INK, mew=0.9)
    p.text(333, 9, "RSEM expected counts")
    for x, label in [
        (21, "Tissue"),
        (80, "GEO"),
        (112, "Run"),
        (403, "Salmon"),
        (445, "RSEM"),
    ]:
        p.text(x, 26, label, bold=True, align="center" if x > 350 else "left")
    x_pct = scale(196, 179, 12, 20)
    for tick in range(12, 21, 2):
        x = x_pct(tick)
        p.line(x, 30, x, 108, PALE)
        p.text(x, 117, tick, align="center")
    p.line(196, 108, 375, 108, INK, 0.5)
    p.text(285, 129, "Share of processed fragments (%)", align="center")
    for i, row in enumerate(samples.itertuples()):
        scolex = row.Tissue == "scolex"
        color = BLUE if scolex else ORANGE
        y = 37 + 12.5 * i
        if i % 3 == 0:
            p.text(21, y, "Scolex" if scolex else "Vesicular wall", color=color)
        p.text(80, y, row.Label)
        p.text(112, y, row.SRR)
        a, b = row.Salmon_Mapped_Pct, row.RSEM_Counts_Per_Processed_Pct
        p.line(x_pct(a), y, x_pct(b), y, color, 0.8)
        p.dot(x_pct(a), y, color, size=5.5)
        p.dot(x_pct(b), y, "white", marker="s", edge=color, mew=1, size=4.5)
        for x, val in [(403, a), (445, b)]:
            p.text(x, y, f"{val:.2f}", align="center")
    p.panel(152, "B", "Expression by library")
    for i, sample in enumerate(samples.itertuples()):
        x = 202 + i * 43
        p.dot(x, 152, BLUE if i < 3 else ORANGE, marker="os^"[i % 3], size=5.4)
        p.text(x + 6, 152, sample.Label)
    x_tpm = scale(116, 303, 0, np.ceil(values.to_numpy().max()))
    for tick in range(int(np.ceil(values.to_numpy().max())) + 1):
        x = x_tpm(tick)
        p.line(x, 165, x, 468, PALE, 0.55)
        p.text(x, 477, tick, align="center")
        p.line(x, 468, x, 471, INK, 0.5)
    p.line(116, 468, x_tpm(np.ceil(values.to_numpy().max())), 468, INK, 0.5)
    p.text(267, 490, "log₂(TPM + 1)", align="center")
    last = None
    for i, (gene, row) in enumerate(values.iterrows()):
        y = 172 + i * 12.5
        tissue = genes.iloc[i].Higher_In
        if i:
            divider = tissue != last
            p.line(
                21,
                y - 6.25,
                469 if divider else 419,
                y - 6.25,
                LIGHT if divider else PALE,
                0.7 if divider else 0.4,
            )
        if tissue != last:
            p.text(
                430, y, tissue, color=BLUE if tissue == "Scolex" else ORANGE, bold=True
            )
            last = tissue
        p.text(21, y, gene)
        for j, val in enumerate(row):
            p.dot(
                x_tpm(val),
                y + 3.55 * (j % 3 - 1),
                BLUE if j < 3 else ORANGE,
                marker="os^"[j % 3],
                size=3.9,
                mew=0.35,
            )
    p.save("FigS2_anatomical_libraries")
