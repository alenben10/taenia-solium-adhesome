"""Publication figure builder using the locked shared Iris style."""

from scripts.pubfigs.style import (
    CAL,
    GRAY,
    HEAT,
    INK,
    LINK,
    MASTER,
    PAIR,
    PALE,
    PROJECTS,
    SARC,
    STRICT,
    T1,
    TC,
    TM,
    WHITE,
    Plate,
    Rectangle,
    csv,
    metadata,
    np,
    run_within_study_de_python,
    scale,
    sci,
)


def study_bar(p, x, y, project):
    p.rect(x, y, 8, 2.5, PROJECTS[project][0])


def short_domain(value):
    if "ADAMTS" in value and "TSP" in value:
        return "ADAMTS–TSP1"
    if value.startswith("Cadherin_2-Cadherin"):
        return value.replace("Cadherin_2-", "Cad_2-")
    return value


def unpaired_flags(de, qc, params):
    """Recover gene membership omitted from the frozen aggregate sensitivity CSV.

    Use the original production estimator on the matched frozen matrices and
    refuse to annotate if the tested universe, calls or DESeq2 overlap differ.
    """
    pair = csv(CAL + f"pairing_sensitivity_{PAIR}.csv")
    ref = pair[pair.Mode.str.startswith("Unpaired")].squeeze()
    nominal = pair[pair.Is_Nominal_Pairing].squeeze()
    runs = qc.set_index("run_accession", drop=False)
    assert runs.index.is_unique
    case, ctrl = zip(*(entry.split(":") for entry in nominal.Pairing_Map.split("|")))
    counts, tpm = [
        csv(CAL + f"expression_{kind}_matrix.csv", index_col="Gene_ID")
        for kind in ("counts", "tpm")
    ]
    assert counts.index.is_unique and tpm.index.is_unique
    assert set(tpm.index) == set(counts.index)
    row = de.iloc[0]
    assert runs.loc[list(case), "condition"].eq(row.Case_Condition).all()
    assert runs.loc[list(ctrl), "condition"].eq(row.Control_Condition).all()
    result = run_within_study_de_python(
        counts,
        tpm.loc[counts.index],
        runs.loc[list(case)].to_dict("records"),
        runs.loc[list(ctrl)].to_dict("records"),
        row.BioProject,
        {"analysis_role": runs.loc[case[0], "analysis_role"]},
        dict(
            name=row.Contrast,
            case_condition=row.Case_Condition,
            control_condition=row.Control_Condition,
            paired=False,
        ),
        **{
            k: params[k]
            for k in ("min_total_counts", "prior_df", "lfc_threshold", "fdr_threshold")
        },
    )
    calls = result.set_index("Gene_ID").DE_Status
    primary = de.index[de.DE_Status.isin(["Up", "Down"])]
    assert result.DE_Tested.sum() == ref.N_Tested
    assert calls.eq("Up").sum() == ref.N_Up and calls.eq("Down").sum() == ref.N_Down
    assert (
        calls.loc[primary].isin(["Up", "Down"]).sum() == ref.Primary_Engine_DE_Overlap
    )
    return calls.eq("Up")


def volcano(p, de, up, fg, params):
    p.panel(14, "A", "Scolex vs. vesicular wall")
    project = de.BioProject.unique().item()
    study_bar(p, 12, 28, project)
    p.text(
        23,
        28,
        f"{project}  ·  {de.N_Case.iloc[0]} nominal pairs  ·  {len(de):,} tested genes",
    )
    p.note(
        40,
        f"Pairing unverified. Mapping QC ≥{params['min_mapping_rate_percent']:g}%. Host reads may bias estimates.",
    )
    fc = params["lfc_threshold"]
    fdr = params["fdr_threshold"]
    ax = p.ax(40, 49, 132, 73)
    ax.grid(axis="y")
    bg = de.drop(up.index)
    ax.scatter(
        bg.log2FC,
        -np.log10(bg.padj),
        s=2.2,
        c="#8295A6",
        alpha=0.38,
        lw=0,
        rasterized=True,
    )
    ax.set_ylim(bottom=-1)
    ax.set_xticks([-5, 0, 5])
    ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_ylabel("−log₁₀ adjusted P")
    for sign in (-1, 1):
        ax.axvline(sign * fc, ls="--", c=GRAY, lw=0.65)
    ax.axhline(-np.log10(fdr), ls="--", c=GRAY, lw=0.65)
    ax.axvline(0, c=GRAY, lw=0.45)
    p.note(91, f"|log₂ FC| ≥ {fc:g}", 180)
    p.note(103, f"Adjusted P ≤ {fdr:g}", 180)
    p.key(12, 144, TC[T1], f"{len(up)} upregulated Tier 1 genes", TM[T1])
    detail = p.ax(40, 154, 132, 68)
    detail.set(
        xlim=(0.92, 2.83),
        ylim=(1.18, 5.9),
        xticks=[1, 1.5, 2, 2.5],
        yticks=[2, 3, 4, 5],
        ylabel="−log₁₀ adjusted P",
        xlabel="log₂ fold change",
    )
    x0, x1 = detail.get_xlim()
    y0, y1 = detail.get_ylim()
    ax.add_patch(
        Rectangle((x0, y0), x1 - x0, y1 - y0, lw=0.6, ec=GRAY, fc="none", zorder=3)
    )
    detail.grid(axis="y")
    detail.axvline(fc, ls="--", c=GRAY, lw=0.6)
    detail.axhline(-np.log10(fdr), ls="--", c=GRAY, lw=0.6)
    zoom = up[
        up.log2FC.between(*detail.get_xlim())
        & (-np.log10(up.padj)).between(*detail.get_ylim())
    ]
    assert len(zoom) == len(up) - 1
    # Keep every symbol distinct in the detail at final physical size.
    coords = (
        detail.transData.transform(np.column_stack([zoom.log2FC, -np.log10(zoom.padj)]))
        * 72
        / p.fig.dpi
    )
    ij = np.triu_indices(len(coords), 1)
    assert (
        np.linalg.norm(coords[ij[0]] - coords[ij[1]], axis=1).min() > np.sqrt(10) + 0.45
    )
    p.text(248, 144, f"{len(zoom)} Tier 1 genes in box", "right", GRAY)
    for view, table, area in [(ax, up, 9), (detail, zoom, 10)]:
        view.scatter(
            table.log2FC,
            -np.log10(table.padj),
            s=area,
            c=TC[T1],
            marker=TM[T1],
            edgecolors=WHITE,
            lw=0.45,
            zorder=5,
        )
    ms = csv(MASTER, index_col="Gene_ID")
    labels = [
        "TsM_000428500",
        "TsM_000233200",
        "TsM_000086800",
        "TsM_000489300",
        "TsM_000804700",
    ]
    for gene, y in zip(labels, [64, 160, 179, 198, 217]):
        r = up.loc[gene]
        view = detail if gene in zoom.index else ax
        label = short_domain(r.Domain_Architecture)
        if "Cadherin" in label:
            label = "Cadherin"
        if "I-set" in label:
            label = "IgSF"
        if ms.at[gene, "Detected_in_Cyst_Proteome"]:
            label += f" ({int(ms.at[gene, 'Proteomics_Peptide_Count'])} peptides)"
        p.text(180, y, gene + "\n" + label, size=7.5)
        view.annotate(
            "",
            xy=(r.log2FC, -np.log10(r.padj)),
            xytext=p.pos(178, y),
            textcoords=p.fig.transFigure,
            arrowprops=dict(
                arrowstyle="-", color=GRAY, lw=0.65, shrinkA=0, shrinkB=2.2
            ),
            zorder=4,
        )
    p.note(
        259,
        f"Curated Tier 1    Fisher OR {fg.Odds_Ratio:.2f}  ·  BH FDR {sci(fg.BH_FDR_Greater)}",
    )


def woolf_interval(row):
    """Log2 odds ratio and two-sided 95% Woolf bounds for a positive 2×2 table."""
    a, b, c, d = cells = np.array(
        [
            row.In_Category_And_DE,
            row.In_Category_Not_DE,
            row.Not_Category_And_DE,
            row.Not_Category_Not_DE,
        ],
        dtype=float,
    )
    if (cells <= 0).any():
        raise ValueError("Woolf intervals require positive counts")
    estimate = np.log2(a * d / (b * c))
    assert np.isclose(estimate, np.log2(row.Odds_Ratio))
    half_width = 1.96 * np.sqrt((1 / cells).sum()) / np.log(2)
    return estimate, estimate - half_width, estimate + half_width


def enrichment(p, e1, e2, params, qc):
    p.panel(14, "B", "Within-study enrichment", 263)
    p.note(
        28,
        f"Filled = one-sided Fisher BH FDR < {params['fdr_threshold']:g}. Hollow = not significant.",
        263,
    )
    cats = {
        "Curated_Surface_Adhesin_Tier1": ("T1: Surface", TC[T1], TM[T1]),
        "Curated_Adhesome_Tier1_Plus_Tier2_Linker": ("T1 + T2 linker", GRAY, "^"),
        LINK: ("T2: Linker", TC[LINK], TM[LINK]),
        SARC: ("T2: Sarcomeric", TC[SARC], TM[SARC]),
    }
    limits = (-1.5, 5.5)
    f = scale(332, 142, *limits)
    ticks = range(-1, 6)
    project = e2.BioProject.unique().item()
    rates = qc[qc.bioproject == project].percent_mapped
    strict = params["min_mapping_rate_percent"]
    for j, (table, contrast, direction, short) in enumerate(
        [
            (e1, PAIR.split("_", 1)[1], "Up", "Scolex vs. wall"),
            (e2, "evag_TApos_24_48h_vs_non_cultured", "Down", "24–48 h TA+ vs. 0 h"),
            (
                e2,
                "evag_TApos_24_48h_vs_nonevag_TApos_6h",
                "Down",
                "24–48 h TA+ vs. 6 h TA+",
            ),
        ]
    ):
        y0 = 44 + j * 60
        p.rect(261, y0, 247, 12, PALE, 1)
        rows = table[
            (table.Contrast == contrast) & (table.Direction == direction)
        ].set_index("Category_Value")
        p.text(
            276,
            y0,
            f"{rows.BioProject.iloc[0]} · {short} · {direction.lower()}",
            size=7.5,
            bold=True,
        )
        study_bar(p, 264, y0, rows.BioProject.unique().item())
        p.text(495, y0, "OR", "center", GRAY, True)
        p.grid(f, ticks, y0 + 7, y0 + 53)
        p.line(f(0), y0 + 7, f(0), y0 + 53, INK, lw=0.8, z=3)
        assert (rows.loc[T1].BH_FDR_Greater < params["fdr_threshold"]) == (
            rows.loc["Curated_Surface_Adhesin_Tier1"].BH_FDR_Greater
            < params["fdr_threshold"]
        )
        for i, (k, (label, c, mark)) in enumerate(cats.items()):
            r = rows.loc[k]
            y = y0 + 13 + 11.5 * i
            p.text(263, y, label)
            estimate, lo, hi = woolf_interval(r)
            assert hi <= limits[1]
            x = f(estimate)
            # Keep the entire CI above the null line, including the near-zero cap.
            left = f(max(lo, limits[0]))
            p.line(left, y, f(hi), y, c, lw=1, z=5)
            p.line(f(hi), y - 2.1, f(hi), y + 2.1, c, z=5)
            if lo < limits[0]:
                for dy in (-2.1, 2.1):
                    p.line(left, y, left + 3, y + dy, c, lw=0.9, z=5)
            else:
                p.line(left, y - 2.1, left, y + 2.1, c, z=5)
            sig = r.BH_FDR_Greater < params["fdr_threshold"]
            p.dot(x, y, c if sig else WHITE, mark, 5.6, c)
            p.text(495, y, f"{r.Odds_Ratio:.2f}", "center", bold=sig, size=8)
    p.axis(f, ticks, None, 217, lambda i: str(i).replace("-", "−"), limits)
    p.text(403, 238, "log₂ odds ratio (95% Woolf CI)", "center", size=9)
    p.note(249, "Zero = OR 1. Left arrows mark CIs extending beyond the axis.", 263)
    p.note(
        259,
        f"{project}  ·  {rates.ge(strict).sum()}/{len(rates)} pass ≥{strict:g}% QC  ·  pools from one pig.",
        263,
    )


def expression_map(p, up, qc, thresholds, flags):
    p.panel(275, "C", "Scolex-upregulated Tier 1 genes by study and condition")
    p.text(506, 275, "Compare within studies only", "right", bold=True)
    projects = [
        (
            CAL,
            ["scolex", "vesicular_wall", "racemose_wall"],
            ["Scolex", "Ves.\nwall", "Rac.\nwall*"],
        ),
        (
            STRICT,
            [
                "non_cultured_0h",
                "nonevag_TAneg_6h",
                "nonevag_TApos_6h",
                "evag_TAneg_24_48h",
                "evag_TApos_24_48h",
                "evag_TAneg_120h",
                "evag_TApos_120h",
            ],
            [
                "0 h",
                "6 h\nTA−",
                "6 h\nTA+",
                "24–48 h\nTA−",
                "24–48 h\nTA+",
                "120 h\nTA−",
                "120 h\nTA+",
            ],
        ),
        ("rnaseq_egg_atlas/", ["single_egg"], ["Egg"]),
    ]
    tables = []
    x = 178
    for i, (folder, conds, labels) in enumerate(projects):
        tpm = csv(folder + "expression_tpm_matrix.csv", index_col="Gene_ID").loc[
            up.index
        ]
        group = qc[qc.condition.isin(conds)]
        assert tpm.index.is_unique and set(conds) == set(group.condition)
        assert group.run_accession.is_unique and set(group.run_accession) <= set(
            tpm.columns
        )
        proj = group.bioproject.unique().item()
        rates = group.percent_mapped
        assert i == 2 or rates.ge(thresholds[i]).all()
        tag = (
            f"QC ≥{thresholds[i]:g}%"
            if i < 2
            else f"{rates.min():.1f}–{rates.max():.1f}%"
        )
        vals = [
            np.log2(1 + tpm[group[group.condition == k].run_accession]).mean(axis=1)
            for k in conds
        ]
        # Give the longer time labels room without changing the study spans.
        widths = [23, 23, 23, 30, 30, 23, 23] if folder == STRICT else [25] * len(conds)
        w = sum(widths)
        center = x + w / 2 - (2 if i == 2 else 0)
        p.rect(x, 285, w, 1.4, PROJECTS[proj][0])
        study_bar(p, center - 34, 293, proj)
        p.text(center + 5, 293, proj, "center", bold=True)
        p.text(center, 303, tag, "center", GRAY, size=7.5)
        for width, label, column in zip(widths, labels, vals, strict=True):
            p.text(x + width / 2, 317, label, "center", size=7.5)
            tables.append((x, width, column.to_numpy()))
            x += width
        x += 25 if i == 1 else 15
    peak = np.ceil(max(t.max() for _, _, t in tables))
    assert all(np.isfinite(values).all() for _, _, values in tables)
    p.text(12, 317, "Gene", bold=True)
    p.text(79, 317, "Domains", bold=True)
    p.text(159, 317, "Scolex\nlog₂ FC", "center", bold=True)
    for i, (gene, r) in enumerate(up.iterrows()):
        y = 332 + i * 9.6
        p.text(12, y, gene + (" †" if flags.loc[gene] else ""))
        p.text(79, y, short_domain(r.Domain_Architecture), size=7.5)
        p.text(159, y, f"{r.log2FC:+.2f}", "center")
        for start, width, values in tables:
            p.rect(start, y, width - 0.6, 9, HEAT(values[i] / peak))
    p.text(12, 499, "Mean log₂(TPM + 1)", bold=True)
    p.colorbar(94, 499, 76, peak)
    p.note(
        499,
        f"† Also up in the unpaired moderated t test ({flags.loc[up.index].sum()}/{len(up)}).   * Host-confounded racemose wall.",
        185,
    )
    p.note(
        510,
        "Culture time in hours. Pools from one pig. TA = taurocholic acid. Eggs are descriptive only.",
        185,
    )


def mapping(p, qc, thresholds):
    p.panel(525, "D", f"Salmon mapping rates across {len(qc)} runs")
    p.headers(
        539,
        [
            (44, "BioProject"),
            (100, "Runs"),
            (246.5, "Mapped (%)"),
            (395, "Range (%)"),
            (471, "Mapped pairs (M)"),
        ],
    )
    assert set(qc.bioproject) == set(PROJECTS) and qc.run_accession.is_unique
    f = scale(124, 245, 0, 65)
    top, bottom = 546, 600
    p.axis(f, range(0, 61, 10), None, bottom, limits=(0, 65))
    for cut in thresholds:
        p.line(f(cut), top, f(cut), bottom, GRAY, 0.8, "--")
    # Pack in physical units along the unmeasured axis only. Allocate a
    # separate lane until a whole symbol, including its edge, has cleared.
    spacing = 4
    positions = []
    for proj, (color, _) in PROJECTS.items():
        group = qc[qc.bioproject == proj].sort_values(
            ["percent_mapped", "run_accession"]
        )
        rates = group.percent_mapped
        pairs = group.num_mapped / 1e6
        ends = []
        marks = []
        for rate in rates:
            x = f(rate)
            lane = next(
                (i for i, last in enumerate(ends) if x - last >= spacing), len(ends)
            )
            if lane == len(ends):
                ends.append(x)
            ends[lane] = x
            marks.append((x, lane))
        height = max(12, spacing * len(ends) + 2)
        y = top + height / 2
        study_bar(p, 12, y, proj)
        p.text(23, y, proj)
        for x, lane in marks:
            run_y = y + spacing * (lane - (len(ends) - 1) / 2)
            positions.append((x, run_y))
            p.dot(x, run_y, color, "|", 3.6, edge=color, mew=1.9)
        p.text(100, y, len(group), "center")
        p.text(395, y, f"{rates.min():.1f}–{rates.max():.1f}", "center")
        p.text(471, y, f"{pairs.min():.1f}–{pairs.max():.1f}", "center")
        top += height
    assert top <= bottom, top
    assert len(positions) == len(qc)
    coords = np.array(positions)
    i, j = np.triu_indices(len(coords), 1)
    assert np.max(np.abs(coords[i] - coords[j]), axis=1).min() >= spacing
    p.note(
        619,
        f"Each bar represents one run. Vertical spacing separates close values. Dashed lines mark calibrated ({thresholds[0]:g}%) and strict ({thresholds[1]:g}%) QC.",
    )


def expression():
    p = Plate(627)
    qc = csv("rnaseq_salmon/salmon_qc_summary.tsv", sep="\t")
    params = [
        metadata(folder + "rnaseq_analysis_manifest.json")["parameters"]
        for folder in (CAL, STRICT)
    ]
    de = csv(CAL + f"de_{PAIR}.csv", index_col=0).dropna(subset=["padj", "log2FC"])
    assert de.index.is_unique and de.padj.gt(0).all()
    up = de[(de.DE_Status == "Up") & (de.Evidence_Tier == T1)].sort_values(
        "log2FC", ascending=False
    )
    e1, e2 = [csv(d + "adhesome_expression_enrichment.csv") for d in (CAL, STRICT)]
    fg = e1[
        (e1.Direction == "Up")
        & (e1.Contrast == de.Contrast.iloc[0])
        & (e1.Category_Value == "Curated_Surface_Adhesin_Tier1")
    ].squeeze()
    assert fg.In_Category_And_DE == len(up)
    volcano(p, de, up, fg, params[0])
    enrichment(p, e1, e2, params[1], qc)
    thresholds = [a["min_mapping_rate_percent"] for a in params]
    expression_map(p, up, qc, thresholds, unpaired_flags(de, qc, params[0]))
    mapping(p, qc, thresholds)
    p.save("Fig5_within_study_rnaseq_expression")
