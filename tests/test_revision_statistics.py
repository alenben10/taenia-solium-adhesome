"""Check the published summaries in a clean checkout without R or any raw inputs."""

from __future__ import annotations

import itertools
import json
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest

from scripts import revision_statistics as stats


def published(section):
    return pd.read_csv(
        stats.ROOT / f"manuscript/supplementary_tables/Table_{section}.csv"
    )


def test_benchmark_and_overlap_sensitivity():
    engine = published("S2").set_index("Comparison").loc["scaffolds_tm0_vs_blastx"]
    assert engine.wbps18_gff3_shared_genes == 23
    assert engine.wbps18_gff3_gene_jaccard == pytest.approx(23 / 33)
    assert not engine.Meets_All_Numerical_Criteria
    assert engine.meets_family_loci_spearman_min
    assert not engine.meets_family_hsp_spearman_min
    s4 = published("S4").query("Library == 'nonself'").set_index("Protein_Family")
    assert (s4.Exonic_Intervals_GE50pct <= s4.Annotated_Exonic_Intervals).all()
    assert (s4.Exonic_Genes_GE50pct <= s4.Annotated_Exonic_Genes).all()
    assert s4.loc["Total", "Exonic_Intervals_GE50pct"] == 4205
    fib, lectin = s4.loc["Fibronectin"], s4.loc["Lectin"]
    assert fib.Total_Intervals > lectin.Total_Intervals
    assert fib.Nonintergenic_Intervals < lectin.Nonintergenic_Intervals
    ank = published("S7d_Ankyrin").iloc[0]
    assert (
        ank.HSPs_GE90pct
        <= ank.HSPs_GE50pct
        <= ank.Any_Ankyrin_Overlap
        <= ank.Fibronectin_Labeled_HSPs
    )


def test_category_denominators_and_multiplicity():
    df = published("S9c_Enrichment")
    assert len(df) == 1221
    assert df.Included_In_Original_S9c.sum() == 195
    assert (
        df.Outside_Tested + df.Category_Total_Tested == df.Background_Total_Tested
    ).all()
    np.testing.assert_allclose(
        df.Outside_DE_Rate, df.Not_Category_And_DE / df.Outside_Tested
    )
    keys = ["BioProject", "Contrast", "Category_Type", "Direction"]
    assert not df.duplicated([*keys, "Category_Value"]).any()
    for _, group in df.groupby(keys):
        assert group.BH_Family_Size.eq(len(group)).all()
    selected = (
        df.BioProject.eq("PRJNA1218421")
        & df.Category_Type.eq("Evidence_Tier")
        & df.Direction.isin(["Up", "Down"])
    )
    extra = df.Culture_108_Directional_Tier_BH_P
    assert selected.sum() == 108
    assert extra.notna().equals(selected)
    np.testing.assert_allclose(
        extra[selected],
        stats.rnaseq.benjamini_hochberg(
            df.loc[selected, "Fisher_P_Greater"].to_numpy()
        ),
        atol=1e-12,
    )


def test_tier_flags_designs_and_intervals():
    tier = published("S5").set_index("Gene_ID")
    assert tier.index.is_unique and len(tier) == 87
    flags = stats.tier_flags(tier)
    pd.testing.assert_frame_equal(flags, tier[flags.columns])
    assert (flags.Both_Cadherin_Labels & flags.Cadherin_Domain).sum() == 37
    assert flags.Minimal_FNIII_Ig.sum() == 19
    assert tier.Tissue_TPM_GE1.sum() == 61
    assert tier.Integrated_Without_Egg_TPM_GE1.sum() == 68
    assert tier.Integrated_With_Egg_TPM_GE1.sum() == 71
    tissue = published("S9h_Tissue").set_index("Gene_ID")
    assert tissue.Higher_In.value_counts().to_dict() == {"Scolex": 17, "Wall": 7}
    np.testing.assert_allclose(
        tissue.log2FC, tier.loc[tissue.index, "Scolex_vs_Wall_log2FC"]
    )
    np.testing.assert_allclose(
        tissue.CI_Upper - tissue.log2FC, tissue.Wald_SE * 1.959963984540054
    )
    np.testing.assert_allclose(
        tissue.log2FC - tissue.CI_Lower, tissue.Wald_SE * 1.959963984540054
    )
    models = published("S9e_Designs")
    for fit in models[models.Universe.eq("Model-specific")].itertuples():
        if fit.Test == "Moderated t":
            label = "Unpaired_Moderated_t_DE"
        elif fit.Quantification == "Salmon" and fit.Design == "Paired":
            label = "Scolex_vs_Wall_DE"
        else:
            label = f"{fit.Quantification}_{fit.Design}_Status"
        hit = tier[label].eq("Up")
        assert hit.sum() == fit.Foreground_Up
        assert hit[tier.Scolex_Up_DESeq2].sum() == fit.Original_Up_Retained
        assert fit.Foreground_Tested + fit.Outside_Tested == fit.N_Tested
        assert fit.Foreground_Up + fit.Outside_Up == fit.N_Up
    common = models[models.Universe.ne("Model-specific")]
    assert len(common) == 2 and common.N_Tested.eq(9121).all()


def test_fisher_interval_and_nonoverlapping_reference():
    pytest.importorskip("scipy", minversion="1.11")
    tier = np.arange(9133) < 76
    up = (np.arange(9133) < 17) | (np.arange(9133) >= 9133 - 649)
    expected = stats.contingency(tier, ~tier, up)
    estimate = published("S9e_Designs").iloc[0]
    for name, value in expected.items():
        assert estimate[name] == pytest.approx(value)
    with pytest.raises(ValueError, match="Overlapping"):
        stats.contingency(tier, tier, up)


def test_permutations_change_library_labels_as_units():
    # Duplicating the gene profiles cannot increase the number of labelings.
    runs = pd.DataFrame(
        dict(
            run_accession=list("abcdef"),
            sample_pair_id=[1, 2, 3] * 2,
            condition=["scolex"] * 3 + ["vesicular_wall"] * 3,
        )
    )
    tpm = pd.DataFrame([[3, 3, 3, 0, 0, 0]] * 10 + [[1] * 6], columns=list("abcdef"))
    checks = list(stats.continuous_scores(tpm, runs, tpm.index < 10))
    assert [r["Assignments"] for r in checks] == [8, 20]
    assert all(
        r["At_Least_Observed"] == 1 and r["Score_Difference"] == 2 for r in checks
    )
    reported = published("S9j_Label_Sensitivity")
    np.testing.assert_allclose(reported.Upper_Tail_Fraction, [3 / 8, 4 / 20])


def test_pairing_range_varies_only_the_covariate_and_summarizes_all_five(monkeypatch):
    def samples(labels):
        return [
            dict(run_accession=label, sample_pair_id=number)
            for number, label in enumerate(labels, 1)
        ]

    case, control = samples("abc"), samples("def")
    tier = pd.Series([True] * 3 + [False] * 4, index=list("ABCDEFG"))
    counts = pd.DataFrame(0, index=tier.index, columns=list("abcdef"))
    observed = []

    def simulated(case_runs, ctrl_runs, counts_df, contrast):
        assert counts_df is counts and contrast == {"paired": True}
        assert case_runs == samples("abc")
        assert [r["run_accession"] for r in ctrl_runs] == list("def")
        observed.append(tuple(r["sample_pair_id"] for r in ctrl_runs))
        # Reverse the result order to exercise identifier alignment. The untested
        # gene G must not contribute to the outside odds.
        extra = len(observed) == 1
        status = [
            "Up",
            "Up" if extra else "Down",
            "Not_Sig",
            "Up",
            "Down",
            "Not_Sig",
            "Low_Count",
        ]
        frame = pd.DataFrame(
            dict(Gene_ID=tier.index, DE_Tested=[True] * 6 + [False], DE_Status=status)
        ).iloc[::-1]
        frame.attrs["deseq2_fit"] = dict(
            size_factor_method="default",
            dispersion_fit="gene_wise_fallback" if extra else "standard",
        )
        return frame

    monkeypatch.setattr(stats.rnaseq, "run_within_study_de_deseq2", simulated)
    bounds, branches = stats.pairing_range(
        case, control, tier, counts_df=counts, contrast={"paired": True}
    )
    assert control == samples("def")
    assert len(observed) == 5
    assert set(observed) == set(itertools.permutations([1, 2, 3])) - {(1, 2, 3)}
    assert {b["dispersion_fit"]: b["count"] for b in branches} == {
        "gene_wise_fallback": 1,
        "standard": 4,
    }
    assert list(bounds) == ["Measure", "Non_Nominal_Assignments", "Minimum", "Maximum"]
    assert bounds.Non_Nominal_Assignments.eq(5).all()
    assert bounds.set_index("Measure")[["Minimum", "Maximum"]].T.to_dict("list") == {
        "Genes tested": [6, 6],
        "Differentially expressed genes": [4, 4],
        "Tier 1 tested": [3, 3],
        "Tier 1 higher in scolex": [1, 2],
        "Tier 1 higher in wall": [0, 1],
        "Tier 1 scolex OR vs other tested genes": [1, 4],
    }
    with pytest.raises(ValueError, match="three distinct nominal pairs"):
        stats.pairing_range(case, [control[0]] * 3, tier)


def test_archived_anatomical_fits_and_unranked_pairing_bounds():
    folder = "data/analysis/revision_statistics/"
    with ZipFile(stats.ROOT / "data/derived_tables.zip") as archive:
        record = json.loads(archive.read(folder + "analysis_manifest.json"))
        archived = pd.read_csv(archive.open(folder + "S9l_Pairing_Range.csv"))
    assert all(
        record["inputs"][stats.relative(path)] == stats.digest(path)
        for path in stats.SCRIPT_INPUTS
    )
    fits = record["deseq2_fits"]
    assert len(fits) == 4
    assert {(r["quantification"], r["design"]) for r in fits} == set(
        itertools.product(("Salmon", "RSEM"), ("Paired", "Unpaired"))
    )
    assert all(
        r["size_factor_method"] == "default" and r["dispersion_fit"] == "standard"
        for r in fits
    )
    alternatives = record["salmon_non_nominal_pairing_fit_counts"]
    assert sum(r["count"] for r in alternatives) == 5
    assert all(
        set(r) == {"size_factor_method", "dispersion_fit", "count"}
        for r in alternatives
    )
    pd.testing.assert_frame_equal(archived, published("S9l_Pairing_Range"))
    assert archived.Measure.nunique() == len(archived) == 6
    assert archived.Non_Nominal_Assignments.eq(5).all()
    assert (archived.Minimum <= archived.Maximum).all()


def test_original_denominators_and_proteomics():
    libraries = published("S9g_Libraries")
    assert libraries.SRR.nunique() == libraries.GSM.nunique() == 6
    np.testing.assert_allclose(
        libraries.Salmon_Mapped_Pct, 100 * libraries.Salmon_Mapped / libraries.Processed
    )
    np.testing.assert_allclose(
        libraries.RSEM_Counts_Per_Processed_Pct,
        100 * libraries.RSEM_Sum / libraries.Processed,
    )
    culture = published("S9k_Culture_QC")
    assert len(culture) == 21
    np.testing.assert_allclose(
        culture.Recalculated_Unique_Per_Trimmed_Pct,
        culture["Successfully mapped reads (%)"],
    )
    detected = published("S10c_Detected")
    audit = published("S10d_Audit").iloc[0]
    assert audit.Duplicate_IDs_Affecting_Tier1 == 0
    assert len(detected) == audit.Detected_Tier1 == 21
    np.testing.assert_allclose(
        detected.Proteomics_PValue, detected.Recomputed_T_P, atol=1e-7
    )
    np.testing.assert_allclose(
        detected.BH_Detected_Tier1,
        stats.rnaseq.benjamini_hochberg(detected.Proteomics_PValue.to_numpy()),
    )
    assert detected.BH_All_Parasite_Proteins.lt(0.05).sum() == 0
    assert detected.BH_Detected_Tier1.lt(0.05).sum() == 4
