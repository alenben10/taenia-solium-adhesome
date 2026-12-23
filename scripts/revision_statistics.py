#!/usr/bin/env python3
"""Reproduce the manuscript's post hoc checks from existing expression summaries.

Run this before building figures and supplementary tables. GEO RSEM files refer
to the same specimens as the Salmon estimates. No fits pool different studies.
The original analysis files are read-only. Cached output is verified on reuse.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from analysis import analyze_rnaseq_expression as rnaseq
from analysis.deconvolve_adhesome import FNIII_PFAMS, IG_PFAMS

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_INPUTS = (
    Path(__file__).resolve(),
    Path(rnaseq.__file__),
    ROOT / "analysis/deconvolve_adhesome.py",
)
DATA = ROOT / "data/analysis"
RAW = ROOT / "data/raw"
OUT = DATA / "revision_statistics"
CAL = DATA / "rnaseq_deseq2_cal10"
QUANT = DATA / "rnaseq_salmon/quant"
MASTER = DATA / "master_integrated_adhesome_catalog.csv"
STUDY = "PRJNA1108604"
REFERENCE = CAL / f"de_{STUDY}_scolex_vs_vesicular_wall_paired.csv"
RSEM = RAW / "GSE266860_RAW.tar"
CULTURE = RAW / "GSE288552_table_reads_summary.xlsx"
PROTEOMICS = RAW / "proteomics/navarrete_perea_2017_S2_Data.xlsx"
SOURCES = {
    RSEM: (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266860/suppl/GSE266860_RAW.tar",
        "961602b2c8186aa0e7c4bd93efccf56de107f5b9d97b3fea68749db938d341ff",
    ),
    CULTURE: (
        "https://raw.githubusercontent.com/dcastanedac/ts-seq/taenia/Data/table_reads_summary.xlsx",
        "171a841847f14200babcaeca88a942794d357a3e7c2d10f87ce4c0c4cd83302f",
    ),
}
TOPOLOGIES = ("Secreted", "Secreted_TM", "Transmembrane")
TIER1 = "Tier1_Surface_Secreted_Adhesin"
SHEETS = {
    "S9e_Designs": "Anatomical enrichment by design, method and source of quantification",
    "S9f_Adjustments": "Anatomical odds ratios accounting for topology and detectability",
    "S9g_Libraries": "Same-library comparison with the original GEO estimates",
    "S9h_Tissue": "Nominal paired Tier 1 increases in scolex and wall with Wald intervals",
    "S9i_Controls": "Exploratory comparisons within and outside Tier 1",
    "S9j_Label_Sensitivity": "Whole-library label reallocations of a continuous RNA score",
    "S9k_Culture_QC": "Source study mapping denominator and separate local CDS assignment",
    "S9l_Pairing_Range": "Salmon DESeq2 ranges across five non-nominal pair assignments",
    "S10d_Audit": "Source t tests and multiplicity in the whole-cyst proteome",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare_inputs(fetch):
    for path, (url, checksum) in SOURCES.items():
        if not path.is_file():
            if not fetch:
                raise FileNotFoundError(
                    f"{path} missing. Use --fetch-inputs to retrieve it."
                )
            path.parent.mkdir(exist_ok=True, parents=True)
            with TemporaryDirectory(dir=path.parent) as folder:
                staged = Path(folder) / path.name
                with (
                    urllib.request.urlopen(url, timeout=90) as src,
                    staged.open("wb") as dst,
                ):
                    shutil.copyfileobj(src, dst)
                require(digest(staged) == checksum, f"Source changed: {url}")
                staged.replace(path)
        require(digest(path) == checksum, f"Unexpected checksum: {path}")


def run_table():
    runs = pd.read_csv(CAL / "rnaseq_qc_summary.csv").rename(columns=str.lower)
    m = runs[
        (runs.bioproject == STUDY) & runs.condition.isin(["scolex", "vesicular_wall"])
    ]
    require(
        m.run_accession.nunique() == len(m) == m.sample_alias.nunique() == 6,
        "Expected six unique anatomical libraries",
    )
    return runs, m


def library_inputs(m):
    """Read matched identifiers and distinguish assignment ratios from alignment rates."""
    summary, local, geo = [], {}, {}
    with tarfile.open(RSEM, mode="r") as tar:
        for r in m.itertuples():
            rid = r.run_accession
            (entry,) = [
                member for member in tar if member.name.startswith(r.sample_alias + "_")
            ]
            with (
                tar.extractfile(entry) as compressed,
                gzip.GzipFile(fileobj=compressed) as f,
            ):
                d = pd.read_csv(f, sep="\t", index_col="gene_id")
            loc = QUANT / rid
            v = pd.read_csv(loc / "quant.sf", sep="\t", index_col="Name").rename(
                columns={
                    "EffectiveLength": "effective_length",
                    "NumReads": "expected_count",
                    "Length": "length",
                }
            )
            require(
                d.index.is_unique and v.index.is_unique and v.index.isin(d.index).all(),
                f"Identifier mismatch: {rid}",
            )
            require(
                abs(v.expected_count.sum() - r.num_mapped) < 1,
                f"Assignment count mismatch: {rid}",
            )
            local[rid], geo[rid] = v, d
            shared = d.loc[v.index]
            summary.append(
                dict(
                    Label=entry.name.split("_")[1].split(".")[0],
                    GSM=r.sample_alias,
                    SRR=rid,
                    Salmon_Mapped_Pct=100 * r.num_mapped / r.num_processed,
                    RSEM_Counts_Per_Processed_Pct=100
                    * d.expected_count.sum()
                    / r.num_processed,
                    TPM_Spearman=shared.TPM.corr(v.TPM, method="spearman"),
                    Count_Spearman=shared.expected_count.corr(
                        v.expected_count, method="spearman"
                    ),
                    Processed=r.num_processed,
                    Salmon_Mapped=r.num_mapped,
                    RSEM_Sum=d.expected_count.sum(),
                    Shared_IDs=len(v),
                    Same_Length_IDs=shared.length.eq(v.length).sum(),
                    RSEM_IDs=len(d),
                    RSEM_Nonpositive_Effective_Length_Shared=shared.effective_length.le(
                        0
                    ).sum(),
                    Tissue=r.condition,
                    Nominal_Pair=r.sample_pair_id,
                )
            )
    return pd.DataFrame(summary), {"Salmon": local, "RSEM": geo}


def tier_flags(catalog):
    """Descriptive architecture flags, distinct from the rule assigning the tier."""
    domains = catalog.Pfam_Accessions.fillna("").str.split(";").map(set)
    labels = catalog.Legacy_Regex_Families.fillna("").str.split(";").map(set)
    return pd.DataFrame(
        {
            "Minimal_FNIII_Ig": catalog.Total_FNIII_Ig_Repeats.isin((1, 2))
            & domains.map(lambda d: d <= FNIII_PFAMS | IG_PFAMS),
            "Missing_Start": ~catalog.Has_Start_Met.astype(bool),
            "Cadherin_Domain": domains.map(
                lambda d: bool(d & {"PF00028", "PF08266", "PF16184"})
            ),
            "Both_Cadherin_Labels": labels.map(
                lambda d: {"Cadherin", "Protocadherin"} <= d
            ),
        }
    )


def contingency(selected, background, up):
    """Cross-product OR, conditional exact two-sided interval and directional Fisher P."""
    from scipy.stats import fisher_exact
    from scipy.stats.contingency import odds_ratio

    require(not (selected & background).any(), "Overlapping comparison groups")
    a, n = int((selected & up).sum()), int(selected.sum())
    c, m = int((background & up).sum()), int(background.sum())
    table = [[a, n - a], [c, m - c]]
    result = fisher_exact(table, alternative="greater")
    ci = odds_ratio(table, kind="conditional").confidence_interval()
    return dict(
        Foreground_Up=a,
        Foreground_Tested=n,
        Outside_Up=c,
        Outside_Tested=m,
        OR=result.statistic,
        CI_Lower=ci.low,
        CI_Upper=ci.high,
        Fisher_P_Greater=result.pvalue,
        Fisher_P_TwoSided=fisher_exact(table).pvalue,
    )


def design_summary(df, tier, original, source, design, method="DESeq2", common=None):
    valid = df.DE_Tested if common is None else common
    up = df.DE_Status.eq("Up")
    selected = original & valid
    return dict(
        Quantification=source,
        Design=design,
        Test=method,
        Universe="Model-specific" if common is None else "Both Salmon DESeq2 designs",
        N_Tested=valid.sum(),
        N_Up=(valid & up).sum(),
        **contingency(valid & tier, valid & ~tier, up),
        Original_Up_Still_Tested=selected.sum(),
        Original_Up_Positive=(selected & df.log2FC.gt(0)).sum(),
        Original_Up_log2FC_GE1=(selected & df.log2FC.ge(1)).sum(),
        Original_Up_Retained=(selected & up).sum(),
    )


def adjustment_summary(df, reference, tier, length, design, summary):
    import statsmodels.formula.api as smf
    from statsmodels.stats.contingency_tables import StratifiedTable

    def record(model, n, estimate, interval, p, ci_method, test):
        return dict(
            Design=design,
            Model=model,
            N_Genes=n,
            OR=estimate,
            CI_Lower=interval[0],
            CI_Upper=interval[1],
            P_Value=p,
            CI_Method=ci_method,
            Test=test,
        )

    yield record(
        "Overall",
        summary["N_Tested"],
        summary["OR"],
        [summary["CI_Lower"], summary["CI_Upper"]],
        summary["Fisher_P_Greater"],
        "Conditional exact",
        "Fisher greater",
    )
    z = pd.DataFrame(
        dict(
            tier=tier.astype(int),
            topology=reference.Topology_Class,
            length=length,
            mean_count=df[["Mean_NormCount_Case", "Mean_NormCount_Control"]].mean(
                axis=1
            ),
            up=df.DE_Status.eq("Up").astype(int),
        )
    )
    eligible = z.loc[df.DE_Tested & z.topology.isin(TOPOLOGIES)]
    strata = []
    for key in TOPOLOGIES:
        sub = eligible[eligible.topology.eq(key)]
        strata.append(pd.crosstab(sub.tier, sub.up).loc[[1, 0], [1, 0]].to_numpy())
    cmh = StratifiedTable(strata)
    yield record(
        "Topology_CMH",
        len(eligible),
        cmh.oddsratio_pooled,
        cmh.oddsratio_pooled_confint(),
        cmh.test_null_odds().pvalue,
        "Asymptotic",
        "CMH two-sided",
    )
    fit = smf.logit(
        "up ~ tier + C(topology) + np.log(length) + np.log1p(mean_count)",
        data=eligible,
        missing="raise",
    ).fit(disp=0)
    require(fit.mle_retvals["converged"], "Detectability model did not converge")
    yield record(
        "Topology_Length_Abundance",
        len(eligible),
        np.exp(fit.params["tier"]),
        np.exp(fit.conf_int().loc["tier"]).to_numpy(),
        fit.pvalues["tier"],
        "Wald",
        "Wald two-sided",
    )


def gene_intervals(df):
    """Wald test against zero: reported statistic = estimate / standard error."""
    selected = df.DE_Status.isin(["Up", "Down"])
    selected = df.loc[selected]
    require(selected.t_stat.ne(0).all(), "Undefined Wald SE")
    se = selected.log2FC / selected.t_stat
    require(se.gt(0).all() and np.isfinite(se).all(), "Invalid Wald SE")
    radius = 1.959963984540054 * se
    return pd.DataFrame(
        dict(
            log2FC=selected.log2FC,
            Wald_SE=se,
            CI_Lower=selected.log2FC - radius,
            CI_Upper=selected.log2FC + radius,
            BH_P=selected.padj,
        )
    )


def continuous_scores(tpm, runs, tier):
    """All labelings of complete library scores. Pair identity is only assumed."""
    scores = np.log2(tpm + 1)
    score = scores.loc[tier].mean(axis=0) - scores.loc[~tier].mean(axis=0)
    samples = runs.pivot(
        index="sample_pair_id", columns="condition", values="run_accession"
    )
    differences = (
        score.loc[samples.scolex].to_numpy()
        - score.loc[samples.vesicular_wall].to_numpy()
    )
    observed = differences.mean()
    paired = [
        np.mean(differences * signs)
        for signs in itertools.product((-1, 1), repeat=len(differences))
    ]
    balanced = []
    for assignment in itertools.combinations(score.index, len(differences)):
        group = score.index.isin(assignment)
        balanced.append(score[group].mean() - score[~group].mean())
    for design, values in [("Paired", paired), ("Unpaired", balanced)]:
        ge = int(np.sum(np.asarray(values) >= observed - 1e-12))
        yield dict(
            Design=design,
            Foreground=tier.sum(),
            Outside=(~tier).sum(),
            Score_Difference=observed,
            Assignments=len(values),
            At_Least_Observed=ge,
            Upper_Tail_Fraction=ge / len(values),
            Minimum_Upper_Tail=1 / len(values),
        )


def pairing_range(case, control, tier, **fit_inputs):
    """Change wall pair labels only. Summarize the five alternatives without ranking them."""
    nominal = tuple(r["sample_pair_id"] for r in control)
    require(
        len(case) == len(nominal) == len(set(nominal)) == 3
        and set(nominal) == {r["sample_pair_id"] for r in case}
        and all(pd.notna(key) and str(key).strip() for key in nominal),
        "Expected three distinct nominal pairs shared by the two tissues",
    )
    summaries = []
    branches = Counter()
    for assignment in itertools.permutations(nominal):
        if assignment == nominal:
            continue
        # Keep accession order fixed. The paired wrapper aligns all matrices by ID.
        alternate = [
            dict(run, sample_pair_id=key)
            for run, key in zip(control, assignment, strict=True)
        ]
        result = rnaseq.run_within_study_de_deseq2(
            case_runs=case, ctrl_runs=alternate, **fit_inputs
        )
        info = result.attrs["deseq2_fit"]
        branches[info["size_factor_method"], info["dispersion_fit"]] += 1
        fit = result.set_index("Gene_ID").loc[tier.index]
        tested = fit.DE_Tested
        up = fit.DE_Status.eq("Up")
        down = fit.DE_Status.eq("Down")
        inside, outside = tested & tier, tested & ~tier
        a, b = (inside & up).sum(), (inside & ~up).sum()
        c, d = (outside & up).sum(), (outside & ~up).sum()
        require(b * c > 0, "Undefined or infinite Tier 1 scolex odds ratio")
        summaries.append(
            {
                "Genes tested": tested.sum(),
                "Differentially expressed genes": (tested & (up | down)).sum(),
                "Tier 1 tested": inside.sum(),
                "Tier 1 higher in scolex": a,
                "Tier 1 higher in wall": (inside & down).sum(),
                "Tier 1 scolex OR vs other tested genes": a * d / (b * c),
            }
        )
    bounds = pd.DataFrame(summaries).agg(["min", "max"]).T
    bounds.columns = ["Minimum", "Maximum"]
    bounds.insert(0, "Non_Nominal_Assignments", len(summaries))
    records = [
        dict(size_factor_method=method, dispersion_fit=fit, count=count)
        for (method, fit), count in sorted(branches.items())
    ]
    return bounds.rename_axis("Measure").reset_index(), records


def checks(master, runs, quantifications, rscript):
    ref = pd.read_csv(REFERENCE, index_col="Gene_ID").sort_index()
    ids = ref.index
    tier = ref.Evidence_Tier.eq(TIER1)
    original = tier & ref.DE_Status.eq("Up")
    wall = tier & ref.DE_Status.eq("Down")
    out = {}
    fit_records = []
    designs, adjustments, controls = [], [], []
    tier_fits = pd.DataFrame(index=ids[tier])
    tissue = gene_intervals(ref.loc[tier]).join(
        master[["Domain_Architecture", "Scolex_Mean_TPM", "VesicularWall_Mean_TPM"]]
    )
    tissue.insert(0, "Higher_In", np.where(tissue.log2FC.gt(0), "Scolex", "Wall"))
    case, control = [
        runs[runs.condition.eq(kind)].to_dict("records")
        for kind in ("scolex", "vesicular_wall")
    ]
    study = {"analysis_role": "within_study_de"}
    params = json.loads((CAL / "rnaseq_analysis_manifest.json").read_text())[
        "parameters"
    ]
    settings = {
        k: params[k] for k in ("min_total_counts", "lfc_threshold", "fdr_threshold")
    }
    for source, libraries in quantifications.items():
        print(f"Checking {source} on {len(ids)} common genes", flush=True)
        ct, tpm, length, eff = [
            pd.DataFrame({k: v.loc[ids, col] for k, v in libraries.items()})
            for col in ("expected_count", "TPM", "length", "effective_length")
        ]
        tissue[f"{source}_Mean_TPM_Scolex_minus_Wall"] = tpm.loc[
            :, runs.loc[runs.condition.eq("scolex"), "run_accession"]
        ].mean(axis=1) - tpm.loc[
            :, runs.loc[runs.condition.eq("vesicular_wall"), "run_accession"]
        ].mean(axis=1)
        if source == "Salmon":
            archived = pd.read_csv(CAL / "expression_counts_matrix.csv", index_col=0)
            require(
                np.allclose(ct, archived.loc[ids, ct.columns]),
                "Archived and per-run counts differ",
            )
            out["S9j_Label_Sensitivity"] = pd.DataFrame(
                continuous_scores(tpm, runs, tier)
            )
        results = {}
        for paired, design in ((True, "Paired"), (False, "Unpaired")):
            contrast = dict(
                name="scolex_vs_vesicular_wall",
                case_condition="scolex",
                control_condition="vesicular_wall",
                paired=paired,
            )
            fit_inputs = dict(
                counts_df=ct,
                tpm_df=tpm,
                bioproject=STUDY,
                study_meta=study,
                contrast=contrast,
                efflen_df=eff,
                rscript_bin=rscript,
                **settings,
            )
            fit = rnaseq.run_within_study_de_deseq2(
                case_runs=case, ctrl_runs=control, **fit_inputs
            )
            fit_records.append(
                {
                    "quantification": source,
                    "design": design,
                    "contrast": contrast["name"],
                    **fit.attrs["deseq2_fit"],
                }
            )
            fit = fit.set_index("Gene_ID").loc[ids]
            results[design] = fit
            row = design_summary(fit, tier, original, source, design)
            designs.append(row)
            if source == "Salmon":
                if paired:
                    require(
                        fit.DE_Status.eq(ref.DE_Status).all()
                        and np.allclose(
                            fit.log2FC, ref.log2FC, equal_nan=True, atol=1e-6
                        ),
                        "Paired fit fails to reproduce the archived calls",
                    )
                    require(
                        length.nunique(axis=1).eq(1).all(), "Inconsistent CDS lengths"
                    )
                    print("Checking five alternative Salmon pairings", flush=True)
                    out["S9l_Pairing_Range"], alternative_branches = pairing_range(
                        case, control, tier, **fit_inputs
                    )
                adjustments.extend(
                    adjustment_summary(fit, ref, tier, length.iloc[:, 0], design, row)
                )
                eligible = ref.Topology_Class.isin(TOPOLOGIES) & fit.DE_Tested
                hit = fit.DE_Status.eq("Up")
                controls.append(
                    dict(
                        Design=design,
                        Comparison="Tier 1 vs other SP/TM",
                        **contingency(eligible & tier, eligible & ~tier, hit),
                    )
                )
            tier_fits[f"{source}_{design}_Status"] = fit.DE_Status
            tier_fits[f"{source}_{design}_log2FC"] = fit.log2FC
            tier_fits[f"{source}_{design}_BH_P"] = fit.padj
        tissue = tissue.join(tier_fits.filter(like=f"{source}_"))
        if source == "Salmon":
            common = results["Paired"].DE_Tested & results["Unpaired"].DE_Tested
            for design, fit in results.items():
                designs.append(
                    design_summary(fit, tier, original, source, design, common=common)
                )
            moderated = rnaseq.run_within_study_de_python(
                ct,
                tpm,
                case,
                control,
                STUDY,
                study,
                dict(contrast, paired=False),
                prior_df=params["prior_df"],
                **settings,
            ).set_index("Gene_ID")
            designs.append(
                design_summary(
                    moderated, tier, original, source, "Unpaired", "Moderated t"
                )
            )
            tissue["Unpaired_Moderated_t_Status"] = moderated.DE_Status
            tissue["Unpaired_Moderated_t_log2FC"] = moderated.log2FC
            tissue["Unpaired_Moderated_t_BH_P"] = moderated.padj
    flags = tier_flags(master.loc[ids])
    fg = tier & ref.DE_Tested
    bg = ~tier & ref.DE_Tested
    cad = flags.Cadherin_Domain
    strict = fg & ~(flags.Minimal_FNIII_Ig | flags.Missing_Start)
    for label, selected, background in [
        ("Exclude minimal domains and missing starts vs original outside", strict, bg),
        ("Cadherin domains vs other Tier 1", fg & cad, fg & ~cad),
        ("Non-cadherin Tier 1 vs original outside", fg & ~cad, bg),
    ]:
        controls.append(
            dict(
                Design="Paired",
                Comparison=label,
                **contingency(selected, background, ref.DE_Status.eq("Up")),
            )
        )
    require(len(tissue) == original.sum() + wall.sum(), "Tissue summary mismatch")
    out.update(
        S5_DESeq2=tier_fits.reset_index(),
        S9e_Designs=pd.DataFrame(designs),
        S9f_Adjustments=pd.DataFrame(adjustments),
        S9h_Tissue=tissue.sort_values("log2FC", ascending=False).reset_index(),
        S9i_Controls=pd.DataFrame(controls),
    )
    return out, fit_records, alternative_branches


def culture_qc(runs):
    """Join by condition and declared replicate. Never infer matches from raw totals."""
    source = pd.read_excel(CULTURE)
    source[["Timepoint", "Treatment"]] = source[["Timepoint", "Treatment"]].ffill()
    mappings = {
        "non_cultured_0h": "NC",
        "nonevag_TAneg_6h": "PRE_SAT_",
        "nonevag_TApos_6h": "PRE_AT_",
        "evag_TAneg_24_48h": "EV_SAT_",
        "evag_TApos_24_48h": "EV_AT_",
        "evag_TAneg_120h": "POST_SAT_",
        "evag_TApos_120h": "POST_AT_",
    }
    g = runs[runs.bioproject.eq("PRJNA1218421")].copy()
    g["Sample name"] = g.condition.map(mappings) + g.sample_title.str.extract(
        r"replicate (\d+)$", expand=False
    )
    g = g[
        [
            "Sample name",
            "run_accession",
            "sample_alias",
            "num_processed",
            "num_mapped",
            "percent_mapped",
        ]
    ]
    audit = source.merge(g, on="Sample name", how="inner", validate="one_to_one")
    require(len(audit) == len(g) == len(source), "Incomplete source QC rows")
    ratio = (
        100 * audit["Uniquely mapped fragments"] / audit["Total reads after trimming"]
    )
    require(
        np.allclose(ratio, audit["Successfully mapped reads (%)"]),
        "Unexpected culture denominator",
    )
    audit["Recalculated_Unique_Per_Trimmed_Pct"] = ratio
    audit["Original_Raw_Equals_Local_Processed"] = audit["Total raw reads"].eq(
        audit.num_processed
    )
    audit["Original_Raw_Total_Duplicated"] = audit["Total raw reads"].duplicated(
        keep=False
    )
    return audit.rename(
        columns={
            "run_accession": "SRR",
            "sample_alias": "GSM",
            "num_processed": "Salmon_Processed",
            "num_mapped": "Salmon_Mapped",
            "percent_mapped": "Salmon_Mapped_Pct",
        }
    )


def proteomics_checks(master):
    """Compare nominal two-sided t tests with the published column before any BH adjustment."""
    from scipy.stats import ttest_ind

    sheet = pd.read_excel(PROTEOMICS, sheet_name="Taenia solium proteins", header=None)
    require(
        sheet.iloc[0, 13] == "T test" and sheet.iloc[0, 0] == "Protein ID",
        "Unexpected source columns",
    )
    require(
        sheet.iloc[1, 2:11].tolist()
        == [
            "SM1 Log",
            "SM2 Log",
            "SM3 Log",
            "SM4 Log",
            "SM5 Log",
            "CNS1 Log",
            "CNS2 Log",
            "CNS3 Log",
            "CNS5 Log",
        ],
        "Source sample order changed",
    )
    data = sheet.iloc[2:, :14].dropna(subset=[0]).set_index(0)
    data.index.name = "Gene_ID"
    require(
        data.index.is_unique and len(data) == 3368,
        "Unresolved source duplicates or incomplete rows",
    )
    selected = master.loc[master.Evidence_Tier.eq(TIER1)]
    published = data[13].astype(float)
    ttest = ttest_ind(
        data.loc[:, 2:6].to_numpy(float),
        data.loc[:, 7:10].to_numpy(float),
        equal_var=True,
        axis=1,
    ).pvalue
    error = (published - ttest).abs()
    require(
        error.max() < 1e-7 and error.notna().all(),
        "Reported P differs from recomputed nominal t test",
    )
    ids = published.index.intersection(selected.index)
    require(
        np.allclose(
            published.loc[ids],
            selected.loc[ids, "Proteomics_PValue"],
            rtol=1e-8,
            atol=0,
        ),
        "Tier 1 P values differ from source",
    )
    tests = pd.DataFrame(
        {
            "Published_P": published,
            "Recomputed_T_P": ttest,
            "BH_All_Parasite_Proteins": rnaseq.benjamini_hochberg(published.to_numpy()),
        }
    ).loc[ids]
    tests["BH_Detected_Tier1"] = rnaseq.benjamini_hochberg(tests.Published_P.to_numpy())
    detected = selected.index.isin(ids)
    z = contingency(
        selected.Scolex_vs_Wall_DE.eq("Down"),
        selected.Scolex_vs_Wall_DE.eq("Up"),
        pd.Series(detected, index=selected.index),
    )
    audit = pd.DataFrame(
        [
            dict(
                Source_Protein_Rows=len(data),
                Unique_Protein_IDs=data.index.nunique(),
                Duplicate_IDs_Affecting_Tier1=int(data.index.duplicated().sum()),
                Max_Absolute_T_P_Difference=error.max(),
                Detected_Tier1=len(ids),
                P_LT05=int(tests.Published_P.lt(0.05).sum()),
                BH_Detected_Tier1_LT05=int(tests.BH_Detected_Tier1.lt(0.05).sum()),
                BH_All_Parasite_Proteins_Tier1_LT05=int(
                    tests.BH_All_Parasite_Proteins.lt(0.05).sum()
                ),
                Wall_Detected=z["Foreground_Up"],
                Wall_Total=z["Foreground_Tested"],
                Scolex_Detected=z["Outside_Up"],
                Scolex_Total=z["Outside_Tested"],
                Detection_OR=z["OR"],
                Exact_CI_Lower=z["CI_Lower"],
                Exact_CI_Upper=z["CI_Upper"],
                Detection_Fisher_P_TwoSided=z["Fisher_P_TwoSided"],
            )
        ]
    )
    return audit, tests.reset_index()


def inputs(m):
    return [
        *SCRIPT_INPUTS,
        CAL / "rnaseq_qc_summary.csv",
        CAL / "rnaseq_analysis_manifest.json",
        CAL / "expression_counts_matrix.csv",
        REFERENCE,
        MASTER,
        PROTEOMICS,
        RSEM,
        CULTURE,
        *(QUANT / rid / "quant.sf" for rid in m.run_accession),
    ]


def relative(path):
    return path.relative_to(ROOT).as_posix()


def verified_source_manifest(raw):
    """Verify the scripts against the fit manifest or the exact RC1-to-RC2 record."""
    manifest = json.loads(raw)
    archived = {k: v for k, v in manifest["inputs"].items() if k.endswith(".py")}
    current = {relative(p): digest(p) for p in SCRIPT_INPUTS}
    if archived != current:
        # RC1 predates fit logging. Keep the original run manifest byte-for-byte
        # and allow only the two recorded script changes for that specific run.
        pins = json.loads((ROOT / "scripts/rc1_source_provenance.json").read_text())
        require(
            hashlib.sha256(raw).hexdigest() == pins["rc1_manifest_sha256"],
            "Rebuild revision statistics: stale script inputs",
        )
        for name, pair in pins["scripts"].items():
            require(archived.get(name) == pair["rc1_sha256"], f"Wrong RC1 source: {name}")
            archived[name] = pair["rc2_sha256"]
        require(archived == current, "Rebuild revision statistics: stale RC2 scripts")
    return manifest


def validated_outputs():
    """Allow offline reuse of the cache. Verify every available input plus every output."""
    path = OUT / "analysis_manifest.json"
    if not path.exists():
        raise FileNotFoundError(
            "Run python scripts/revision_statistics.py --fetch-inputs before building tables."
        )
    manifest = verified_source_manifest(path.read_bytes())
    _, m = run_table()
    for p in inputs(m):
        if p in SCRIPT_INPUTS or (p in SOURCES and not p.exists()):
            continue
        require(
            digest(p) == manifest["inputs"][relative(p)],
            f"Rebuild revision statistics: stale input {p}",
        )
    for name in [*SHEETS, "S5_DESeq2", "S10c_Proteomics_Adjustments"]:
        path = OUT / f"{name}.csv"
        require(
            digest(path) == manifest["outputs"][path.name], f"Stale statistics: {path}"
        )
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch-inputs",
        action="store_true",
        help="Retrieve missing, checksum-verified original summaries from GEO and the archived study repository.",
    )
    args = parser.parse_args()
    prepare_inputs(args.fetch_inputs)
    rscript = rnaseq.resolve_rscript_binary()
    if rscript is None:
        raise RuntimeError("Set RSCRIPT_BIN to an Rscript with DESeq2 1.50.2.")
    version = subprocess.check_output(
        [rscript, "-e", 'cat(as.character(packageVersion("DESeq2")))'], text=True
    ).strip()
    import scipy
    import statsmodels

    runs, m = run_table()
    summary, quant = library_inputs(m)
    master = pd.read_csv(MASTER, index_col="Gene_ID")
    frames, fit_records, alternative_branches = checks(master, m, quant, rscript)
    frames["S9g_Libraries"] = summary
    frames["S9k_Culture_QC"] = culture_qc(runs)
    frames["S10d_Audit"], frames["S10c_Proteomics_Adjustments"] = proteomics_checks(
        master
    )
    manifest = {
        "scope": "Exploratory sensitivity analyses of published and archived summaries. The two quantifications share the same six libraries.",
        "deseq2_fits": fit_records,
        "salmon_non_nominal_pairing_fit_counts": alternative_branches,
        "versions": {
            "DESeq2": version,
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
        },
        "sources": {relative(p): url for p, (url, _) in SOURCES.items()},
        "inputs": {relative(p): digest(p) for p in inputs(m)},
        "outputs": {},
    }
    OUT.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=OUT) as tmp:
        for name, frame in frames.items():
            path = Path(tmp) / f"{name}.csv"
            frame.to_csv(path, index=False, lineterminator="\n")
            manifest["outputs"][path.name] = digest(path)
            print(f"{name}: {len(frame)} rows")
        for path in Path(tmp).iterdir():
            path.replace(OUT / path.name)
        path = Path(tmp) / "analysis_manifest.json"
        path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        path.replace(OUT / path.name)
    validated_outputs()


if __name__ == "__main__":
    main()
