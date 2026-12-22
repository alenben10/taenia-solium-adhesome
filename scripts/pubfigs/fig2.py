"""Publication figure builder using the locked shared Iris style."""

import matplotlib as mpl
import pandas as pd
from matplotlib.patches import Polygon

from scripts.pubfigs.style import (
    AMB,
    BLUE,
    GRAY,
    LIGHT,
    LINK,
    MASTER,
    NON,
    PALE,
    SARC,
    T1,
    T3,
    TC,
    TIERS,
    TM,
    TN,
    TOPO,
    TOPO_MARK,
    WHITE,
    Plate,
    csv,
    family,
    scale,
)

TIER_ORDER = TIERS[:-1]
AMB_HATCH = "////"


def _tier_stack(p, x, y, width, height, counts):
    values = [counts[k] for k in TIER_ORDER]
    p.stack(x, y, width, height, values, [TC[k] for k in TIER_ORDER])
    if counts[AMB]:
        # Overlay only the ambiguous segment, under the shared white separators.
        unit = width / sum(values)
        left = x + unit * sum(values[: TIER_ORDER.index(AMB)])
        p.rect(
            left,
            y,
            unit * counts[AMB],
            height,
            "none",
            edge=GRAY,
            lw=0.25,
            hatch=AMB_HATCH,
        )


def _tier_marker(p, x, y, tier, size):
    if tier != AMB:
        p.dot(x, y, TC[tier], TM[tier], size, edge=GRAY if tier == T3 else WHITE)
        return
    # Line2D markers cannot be hatched. Retain the shared upward triangle.
    r = size / 2
    p.fig.add_artist(
        Polygon(
            [p.pos(x, y - r), p.pos(x - r, y + r), p.pos(x + r, y + r)],
            transform=p.fig.transFigure,
            facecolor=TC[AMB],
            edgecolor=GRAY,
            linewidth=0.35,
            hatch=AMB_HATCH,
            zorder=7,
        )
    )


def _topology_marker(p, x, y, key):
    edge = "#9E7B28" if key == "Secreted_TM" else WHITE
    p.dot(x, y, TOPO[key], TOPO_MARK[key], 6.5, edge=edge, mew=0.5)


def proteome():
    with mpl.rc_context({"hatch.linewidth": 0.5}):
        _draw_proteome()


def _draw_proteome():
    p = Plate(632)
    s = csv("proteome_deconvolution/deconvolution_summary.csv")
    cat = csv("proteome_deconvolution/adhesome_gene_catalog.csv")
    allp = s[s.Category_Type == "Overall_Proteome"].iloc[0]
    hom = s[s.Category_Type == "Overall_Homology_Positive"].iloc[0]
    assoc = cat[cat.Evidence_Tier != NON]
    additions = assoc[assoc.Legacy_Regex_Families.isna()]
    assert len(assoc) == hom.Total_Proteins + len(additions)
    p.panel(15, "A", "Classification of the WBPS18 proteome")
    p.text(12, 35, f"{len(cat):,} proteins", bold=True)
    p.key(121, 35, BLUE, "Adhesome-associated", "s")
    p.text(220, 35, f"{len(assoc):,}", bold=True)
    p.key(404, 35, TC[NON], f"Non-adhesins  {allp[NON]:,}", "s", GRAY)
    p.stack(12, 50, 493, 11, [len(assoc), allp[NON]], [BLUE, TC[NON]])
    p.note(
        68,
        f"Adhesome-associated proteins include {hom.Total_Proteins:,} legacy-family BLASTP hits "
        f"and {len(additions)} Pfam-screen additions ({additions.Evidence_Tier.eq(T1).sum()} in Tier 1; "
        f"{additions.Homology_HSP_Count.eq(0).sum()} with no filtered BLASTP hit).",
    )
    p.text(12, 83, "Evidence tier (associated proteins)", bold=True)
    p.text(275, 83, "Predicted topology (associated proteins)", bold=True)
    top = assoc.Topology_Class.value_counts()
    _tier_stack(p, 12, 96, 230, 9, allp)
    p.stack(275, 96, 230, 9, [top[k] for k in TOPO], TOPO.values())
    for x, keys, counts in [(12, TIER_ORDER, allp), (275, TOPO, top)]:
        for i, t in enumerate(keys):
            y = 111 + i * 11.5
            if t in TIER_ORDER:
                _tier_marker(p, x + 3, y, t, 7)
                p.text(x + 10, y, TN[t])
            else:
                label = (
                    "Ambiguous topology"
                    if t == "Ambiguous"
                    else t.replace("_TM", " + TM")
                )
                p.key(
                    x,
                    y,
                    TOPO[t],
                    label,
                    TOPO_MARK[t],
                    edge=GRAY if t == "Intracellular" else WHITE,
                )
            p.text(x + 181, y, f"{counts[t]:,}", "right")
            p.text(x + 230, y, f"{counts[t] / len(assoc):.1%}", "right", GRAY)
    p.panel(172, "B", "Evidence tiers within legacy homology families")
    # Exact counts let the reader recover very small and absent segments.
    cols = [304, 343, 382, 416, 451, 490]
    p.headers(190, [(165, "Share of family (%)"), (258, "Total"), (343, "T1 (%)")])
    for x, k, title in zip(
        [304, 382, 416, 451, 490], TIER_ORDER, ["T1", "Link", "Sarc.", "Amb.", "T3"]
    ):
        _tier_marker(p, x - 11, 190, k, 6)
        p.text(x - 5, 190, title, bold=True, color=GRAY)
    f = scale(94, 138, 0, 100)
    p.axis(f, [0, 50, 100], 200, 395)
    detected = s[(s.Category_Type == "Legacy_Family") & (s.Total_Proteins > 0)]
    shown = detected.nlargest(15, "Total_Proteins")
    for i, (_, r) in enumerate(shown.iterrows()):
        y = 206 + i * 13
        bold = r.Category_Name in ("Cadherin", "Protocadherin")
        if bold:
            p.rect(10, y, 498, 13, PALE, 1)
        p.text(12, y, family(r.Category_Name), bold=bold)
        assert sum(r[TIER_ORDER]) == r.Total_Proteins
        _tier_stack(p, f(0), y, 138, 8, r)
        p.text(258, y, r.Total_Proteins, "center")
        for x, v in zip(
            cols,
            [
                r[T1],
                f"{100 * r[T1] / r.Total_Proteins:.1f}",
                r[LINK],
                r[SARC],
                r[AMB],
                r[T3],
            ],
        ):
            p.text(x, y, v, "center", bold=bold and x <= 343)
    p.note(
        415,
        f"Top {len(shown)} of {len(detected)} detected legacy families shown. "
        "Proteins may match multiple families.",
    )
    p.note(
        425,
        "Stacks follow the tier order in A. Counts are mutually exclusive within each family.",
    )
    m = csv(MASTER)
    t = m[m.Evidence_Tier == T1]
    order = list(TOPO)[:3]
    arch = pd.crosstab(t.Domain_Architecture, t.Topology_Class)[order]
    ordered = arch.sum(axis=1).sort_values(ascending=False, kind="stable")
    keep = ordered[ordered >= 3].index
    table = arch.loc[keep]
    other = arch.drop(keep)
    assert arch.to_numpy().sum() == len(t) == allp[T1]
    p.panel(
        441, "C", f"Domain architectures of predicted Tier 1 candidates (n = {len(t)})"
    )
    p.headers(456, [(118, "Total")])
    # Counts lead their own symbol runs, including on rows with no symbols.
    count_x = dict(zip(order, [174, 295, 416], strict=True))
    for k, x in count_x.items():
        p.line(x - 34, 450, x - 34, 596, LIGHT, lw=0.55)
        _topology_marker(p, x - 4, 456, k)
        p.text(
            x + 3,
            456,
            f"{k.replace('_TM', ' + TM')} ({arch[k].sum()})",
            color=GRAY,
            bold=True,
        )
    for i, (name, row) in enumerate(table.iterrows()):
        y = 470 + 13 * i
        if i % 2 == 0:
            p.rect(10, y, 498, 13, PALE, 1)
        p.text(12, y, name)
        p.text(118, y, row.sum(), "center", bold=True)
        for k, x in count_x.items():
            p.text(x, y, row[k], "right")
            for j in range(row[k]):
                _topology_marker(p, x + 11 + 10 * j, y, k)
    totals = other.sum()
    p.line(12, 581, 505, 581)
    p.text(12, 590, f"{len(other)} other architectures", bold=True)
    p.text(118, 590, totals.sum(), "center", bold=True)
    for k, x in count_x.items():
        p.text(x, 590, totals[k], "right", bold=True)
    p.note(
        605,
        "Each symbol represents one protein. The last row pools architectures with 1–2 proteins each. "
        "Parentheses in row labels denote domain copies.",
    )
    p.note(
        617, "TM = transmembrane. Predicted topology does not establish host binding."
    )
    p.save("Fig2_proteome_deconvolution_architecture")
