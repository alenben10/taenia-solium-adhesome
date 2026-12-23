#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas>=2", "openpyxl>=3.1"]
# ///
"""Rebuild and verify the manuscript tables from archived outputs and statistical checks."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import sys
import textwrap
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.hyperlink import Hyperlink

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from analysis.analyze_rnaseq_expression import (
    benjamini_hochberg,
    run_within_study_de_python,
)
from scripts import revision_statistics as revision

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
DATA = ROOT / "data/analysis"
CAL = DATA / "rnaseq_deseq2_cal10"
DEST = ROOT / "manuscript/supplementary_tables"
TIER1 = "Tier1_Surface_Secreted_Adhesin"
FAMILY = "Protein_Family"
METAZOA_SOURCE = "Broad_Metazoan_Or_Platyhelminth"
METAZOA_LABEL = "Non_Flatworm_Metazoa"
TITLES = {
    "S1": "reference_inputs_and_uniprot_library",
    "S2": "g4_engine_concordance_benchmark",
    "S3": "phase_a_genomes_transcriptome_crossover",
    "S4": "wbps18_gff3_gene_reconciliation",
    "S5": "tier1_surface_secreted_adhesins_catalog",
    "S6": "tier2_ambiguous_and_pfam_rescues",
    "S7": "fniii_inflation_ols_and_bootstrap",
    "S8": "cross_assembly_qc_and_miniprot",
    "S9": "rnaseq_qc_deseq2_enrichment_pairing",
    "S10": "orthology_and_cyst_proteomics",
}


def read(path):
    return pd.read_csv(
        path,
        sep="\t" if path.suffix == ".tsv" else ",",
        keep_default_na=False,
        na_values=["", "nan", "NaN"],
    )


def meta(path):
    return json.loads(path.read_text())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def join(left, right, keys):
    result = left.merge(
        right, on=keys, validate="one_to_one", how="outer", indicator=True
    )
    require(result["_merge"].eq("both").all(), f"Unmatched records on {keys}")
    return result.drop(columns="_merge")


def verified_figures():
    """Check rendered files and all source tables referenced by the current plates."""
    path = ROOT / "figures/figures_manifest.json"
    figures = meta(path)
    require(figures, "Empty figure manifest")
    hashes = {}
    for fig in figures.values():
        require(fig["sources"] and fig["files"], "Missing figure sources or outputs")
        for source, checksum in fig["sources"].items():
            require(
                revision.digest(ROOT / source) == checksum,
                f"Stale figure source: {source}",
            )
        for file, stats in fig["files"].items():
            require(
                revision.digest(path.parent / file) == stats["sha256"],
                f"Stale figure checksum: {file}",
            )
            hashes[file] = stats["sha256"]
    return hashes


def refresh_provenance():
    """Keep the original record while linking the verified figure set to the new edition."""
    revision.validated_outputs()
    verified_figures()
    path = DATA / "production_provenance_manifest.json"
    prov = meta(path)
    (tracked,) = [
        r for r in prov["manifests"] if r["path"] == "figures/figures_manifest.json"
    ]
    figures = ROOT / tracked["path"]
    current = revision.digest(figures)
    if tracked["sha256"] == current:
        return
    prov.setdefault(
        "original_publication",
        {
            "production_manifest_sha256": revision.digest(path),
            "figure_manifest": tracked.copy(),
        },
    )
    tracked.update(sha256=current, size_bytes=figures.stat().st_size)
    with TemporaryDirectory(dir=path.parent) as tmp:
        staged = Path(tmp) / path.name
        staged.write_text(json.dumps(prov, indent=2) + "\n")
        staged.replace(path)


def salmon_duplicate_records():
    """Count archived identifier pairs only when both ends have the same class."""
    path = DATA / "rnaseq_salmon/salmon_index_decoy/duplicate_clusters.tsv"
    pairs = read(path)
    require(
        list(pairs.columns) == ["RetainedRef", "DuplicateRef"]
        and pairs.DuplicateRef.is_unique
        and not pairs.DuplicateRef.isin(pairs.RetainedRef).any(),
        "Invalid Salmon retained and duplicate identifier table",
    )

    def matching_pairs(pattern):
        return pairs.apply(lambda ids: ids.str.fullmatch(pattern, na=False)).all(axis=1)

    cds = matching_pairs(r"TsM_[0-9]+")
    decoys = matching_pairs(r"pathogen_TSM_contig_[0-9]+")
    require((cds | decoys).all(), "Unknown or mixed Salmon duplicate identifiers")
    return {
        "Salmon_duplicate_clusters_path": path.relative_to(ROOT).as_posix(),
        "Salmon_duplicate_clusters_SHA256": revision.digest(path),
        "Salmon_duplicate_pairs": len(pairs),
        "Salmon_collapsed_CDS_pairs": int(cds.sum()),
        "Salmon_collapsed_genomic_decoy_pairs": int(decoys.sum()),
    }


def references():
    stats = revision.validated_outputs()
    checks = [
        line.split(maxsplit=1)
        for line in (RAW / "inputs_sha256.txt").read_text().splitlines()
    ]
    inputs = pd.DataFrame(checks, columns=["SHA256", "Input_Path"])[
        ["Input_Path", "SHA256"]
    ]
    path = DATA / "production_provenance_manifest.json"
    prov = meta(path)
    summary = {k: prov[k] for k in ("study", "created_utc")}
    # Keep the historical decision record intact. Use the measured benchmark
    # outcomes for reporting rather than its interpretation of intron bridging.
    for key, value in prov["gates"].items():
        if key.startswith("G4_"):
            summary[key] = (
                "Conditional allocation. The GPU MMseqs2 comparison against BLASTX "
                "detected no merged scaffold intervals. See S2 for discrepancies."
            )
        else:
            summary[f"Archived_{key}"] = value
    summary["UniProt_raw_SHA256"] = (
        next((RAW / "uniprot").glob("*inclusive_raw.fasta.sha256"))
        .read_text()
        .split()[0]
    )
    summary["Referenced_manifests"] = len(prov["manifests"])
    summary[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    if "original_publication" in prov:
        previous = prov["original_publication"]
        summary["Original_production_SHA256"] = previous["production_manifest_sha256"]
        summary["Original_figures_SHA256"] = previous["figure_manifest"]["sha256"]
    summary["Revision_statistics_SHA256"] = revision.digest(
        revision.OUT / "analysis_manifest.json"
    )
    for key, url in stats["sources"].items():
        summary[f"{key}_source"] = url
        summary[f"{key}_SHA256"] = stats["inputs"][key]
    summary.update({f"Revision_{k}": v for k, v in stats["versions"].items()})
    for row in stats["deseq2_fits"]:
        key = f"Anatomical_refit_{row['quantification']}_{row['design']}"
        summary[key] = (
            f"Size factors {row['size_factor_method']}, dispersion {row['dispersion_fit']}"
        )
    summary["Alternative_Salmon_pairings"] = " | ".join(
        f"{row['count']} fits with {row['size_factor_method']} size factors "
        f"and {row['dispersion_fit']} dispersion"
        for row in stats["salmon_non_nominal_pairing_fit_counts"]
    )
    tracked = {r["path"]: r["sha256"] for r in prov["manifests"]}
    rna = "data/rnaseq_manifest.json"
    require(revision.digest(ROOT / rna) == tracked[rna], "Stale RNA run metadata")
    summary["RNA_run_metadata_SHA256"] = tracked[rna]
    blastp = RAW / "blast_xml/wbps18_proteome_nonself_blastp.xml.manifest.json"
    require(
        revision.digest(blastp) == tracked[str(blastp.relative_to(ROOT))],
        "Unexpected BLASTP output manifest",
    )
    summary["WBPS18_Nonself_BLASTP_XML_SHA256"] = meta(blastp)["output_sha256"]
    comparison = meta(DATA / "wbps18_transcript_record_check.json")
    for source, digest in comparison["inputs"].items():
        require(
            dict(inputs.values)[source] == digest, f"Unexpected reference: {source}"
        )
    summary.update(comparison["counts"])
    summary.update(salmon_duplicate_records())
    path = ROOT / "figures/figures_manifest.json"
    for source in (path, DATA / "cyst_proteomics/proteomics_support_manifest.json"):
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        require(
            digest == tracked[str(source.relative_to(ROOT))],
            f"Stale provenance: {source}",
        )
        summary[source.name] = digest
    summary["Cyst_proteomics_source"] = meta(
        DATA / "cyst_proteomics/proteomics_support_manifest.json"
    )["source_citation"]
    summary.update(verified_figures())
    libraries = []
    for label in ("nonself", "inclusive"):
        ref = meta(RAW / f"reference_library_manifest_{label}.json")
        summary[f"{label}_sha256"] = ref["output_fasta"]["sha256"]
        summary.update({f"{label}_{k}": v for k, v in ref["redundancy_audit"].items()})
        counts = read(RAW / f"reference_library_table2_{label}.csv")
        libraries.append(
            counts.rename(columns={"DB_Unique_Proteins": f"{label}_DB_Unique_Proteins"})
        )
    families = join(*libraries, FAMILY)
    return inputs, families, pd.DataFrame(summary.items(), columns=["Item", "Value"])


def benchmark_annotation(folder):
    """Compare exact intergenic coordinates independently of the IoU benchmark."""

    def intergenic(method):
        frame = read(folder / f"gff3_{method}/interval_gene_reconciliation.csv")
        coords = frame.loc[
            frame.Reconciliation_Class.eq("Unannotated_Intergenic"),
            ["SeqID", "Strand", "Locus_Start", "Locus_End"],
        ]
        require(not coords.duplicated().any(), "Duplicate intergenic interval")
        return set(coords.itertuples(index=False, name=None))

    reference, candidate = intergenic("blastx"), intergenic("mmseqs")
    return dict(
        wbps18_gff3_intergenic_ref=len(reference),
        wbps18_gff3_intergenic_cand=len(candidate),
        wbps18_gff3_intergenic_exact_matches=len(reference & candidate),
    )


def benchmark():
    folder = DATA / "g4_engine_benchmark"
    gate = meta(folder / "g4_gate_decision.json")
    design = meta(folder / "g4_prespecified_criteria.json")
    engines = {
        "tm0": "mmseqs2_gpu_tm0_alt0",
        "tm0_alt10": "mmseqs2_gpu_tm0_alt10",
        "diamond": "diamond_very_sensitive",
        "diamond_rc_f15": "diamond_very_sensitive_range_culling_F15",
        "cpu_min50": "mmseqs_cpu_min50",
    }
    rows = []
    for path in sorted(folder.glob("*/benchmark_metrics.json")):
        name = path.parent.name
        sample, comparison = name.split("_", 1)
        engine = engines[comparison.split("_vs_")[0]]
        key = "heldout_" + sample
        decision = next(v for k, v in gate.items() if k.startswith(key))
        if sample == "scaffolds" and engine == engines["diamond"]:
            engine += "_default"
        details = decision.get(engine, {})
        metrics = meta(path)
        overlap = metrics.pop("locus_overlap")
        annotation = {}
        if name == "scaffolds_tm0_vs_blastx":
            annotation = benchmark_annotation(folder)
            diagnosis = (
                f"{details['wbps18_gff3_exonic_fraction']:.1%} exonic fraction. "
                f"BLASTX had {annotation['wbps18_gff3_intergenic_ref']} intergenic intervals "
                f"and MMseqs2 had {annotation['wbps18_gff3_intergenic_cand']}. "
                f"Of these, {annotation['wbps18_gff3_intergenic_exact_matches']} "
                "matched exactly in sequence ID, coordinates and strand. "
                "No mergers or strand mismatches were detected under the benchmark criteria."
            )
        elif name == "scaffolds_cpu_min50_vs_gpu":
            diagnosis = "CPU versus GPU implementation comparison with different length settings."
        elif sample == "cds":
            diagnosis = (
                "CDS comparison against BLASTX. See Note S1 for the coverage example."
            )
        else:
            diagnosis = (
                f"Detected {overlap['merged_candidate_count']} merged candidate intervals. "
                f"Interval recall was {overlap['interval_recall']:.1%}."
            )
        rows.append(
            dict(
                Comparison=name,
                Queries=design[key]["count"],
                Engine=engine,
                **metrics,
                **overlap,
                Gate_Status=gate["status"],
                **{k: v for k, v in details.items() if k.startswith("wbps18_")},
                **annotation,
                Diagnosis=diagnosis,
                Production_Allocation=gate["production_engine_allocation"][
                    (
                        "full_genome_assemblies_phase_a"
                        if sample == "scaffolds"
                        else "wbps18_cds_transcriptome_phase_a"
                    )
                ].partition("; benchmarked")[0],
            )
        )
    result = pd.DataFrame(rows)
    result["split_reference_rate"] = (
        result.split_reference_count / result.reference_loci
    )
    result["merged_candidate_rate"] = (
        result.merged_candidate_count / result.candidate_loci
    )
    ref = result.wbps18_gff3_unique_genes_ref
    cand = result.wbps18_gff3_unique_genes_cand
    shared = (result.wbps18_gff3_gene_recall * ref).round()
    result["wbps18_gff3_shared_genes"] = shared
    result["wbps18_gff3_ref_only_genes"] = ref - shared
    result["wbps18_gff3_cand_only_genes"] = cand - shared
    result["wbps18_gff3_gene_jaccard"] = shared / (ref + cand - shared)
    criteria = design["prespecified_acceptance_criteria"]
    passed = []
    for field, rule in {
        "strand_mismatch_count": "strand_mismatch_count_max",
        "bp_f1": "bp_f1_min",
        "interval_f1": "interval_f1_min_at_iou_0_5",
        "loci_spearman_rho": "family_loci_spearman_min",
        "filtered_hsps_spearman_rho": "family_hsp_spearman_min",
        "split_reference_rate": "split_reference_rate_max",
        "merged_candidate_rate": "merged_candidate_rate_max",
    }.items():
        passed.append(f"meets_{rule}")
        bound = criteria[rule]
        result[passed[-1]] = (
            result[field].le(bound)
            if rule.endswith("_max")
            else result[field].ge(bound)
        )
    result["Meets_All_Numerical_Criteria"] = result[passed].all(axis=1)
    return result


def overlap_sensitivity(summary, intervals):
    """Distinguish zero overlap from the 1–14 bp tail in the intronic class."""
    exonic = intervals[intervals.Reconciliation_Class.eq("Annotated_Exonic")].copy()
    intronic = intervals[intervals.Reconciliation_Class.eq("Annotated_Intronic")].copy()
    fields = ["Exon_Overlap_bp", "CDS_Overlap_bp"]
    intronic["bp"] = intronic[fields].max(axis=1)
    require(intronic.bp.between(0, 14).all(), "Invalid intronic assignment")
    exonic["fraction"] = exonic[fields].max(axis=1) / exonic.Locus_Span_nt
    require(exonic.fraction.between(0, 1).all(), "Invalid fractional overlap")
    rows = []
    for row in summary.itertuples():
        group = (
            exonic
            if row.Protein_Family == "Total"
            else exonic[exonic.Primary_Family.eq(row.Protein_Family)]
        )
        below = (
            intronic
            if row.Protein_Family == "Total"
            else intronic[intronic.Primary_Family.eq(row.Protein_Family)]
        )
        zero = below[below.bp.eq(0)]
        boundary = below[below.bp.gt(0)]
        assigned = set(group.Assigned_Gene_ID) | set(zero.Assigned_Gene_ID)
        require(
            len(group) == row.Annotated_Exonic_Intervals
            and group.Assigned_Gene_ID.nunique() == row.Annotated_Exonic_Genes
            and len(below) == row.Annotated_Intronic_Intervals
            and len(assigned | set(boundary.Assigned_Gene_ID)) == row.Annotated_Genes,
            f"Inconsistent assignments for {row.Protein_Family}",
        )
        strict = group[group.fraction.ge(0.5)]
        rows.append(
            dict(
                Nonintergenic_Intervals=row.Total_Intervals
                - row.Unannotated_Intergenic_Intervals,
                Intronic_No_Exon_Or_CDS_Overlap=len(zero),
                Intronic_Overlap_1_to_14_bp=len(boundary),
                Genes_Excluding_1_to_14_bp_Intervals=len(assigned),
                Q1_Exonic_Overlap_Fraction=group.fraction.quantile(0.25),
                Median_Exonic_Overlap_Fraction=group.fraction.median(),
                Q3_Exonic_Overlap_Fraction=group.fraction.quantile(0.75),
                Exonic_Intervals_GE50pct=len(strict),
                Exonic_Genes_GE50pct=strict.Assigned_Gene_ID.nunique(),
            )
        )
    return pd.concat(
        [
            summary.rename(
                columns={"Exon_Splitting_Ratio": "Intervals_Per_Exonic_Gene"}
            ),
            pd.DataFrame(rows, index=summary.index),
        ],
        axis=1,
    )


def phase_a(families, assemblies):
    base = DATA / "wbps18_nonself"
    combined = join(
        families[[FAMILY]],
        read(base / "crossover/crossover_summary_all_families.csv"),
        FAMILY,
    )
    # The crossover summaries lack a deduplicated total across family labels.
    combined = combined.convert_dtypes()
    combined.loc[len(combined), FAMILY] = "Unique_Total"
    profiles = {a: DATA / f"{a}_nonself/genome" for a in assemblies}
    profiles.update(
        {
            "wbps18_inclusive": DATA / "wbps18_inclusive/genome",
            "CDS_diagnostic": base / "transcriptome",
            "CDS_transcriptome_strict_70": base / "transcriptome_strict_70",
            "CDS_inclusive": DATA / "wbps18_inclusive/transcriptome",
        }
    )
    for name, folder in profiles.items():
        hits = read(folder / "adhesome_summary.csv")
        loci = read(folder / "loci/loci_summary.csv")
        intervals = read(folder / "loci/loci.csv")
        # The summary filters overlapping HSPs within a hit. Interval support
        # is aggregated independently and grouped by the interval's primary label.
        hits = hits[hits[FAMILY] != "Category_Assignment_Sum"].rename(
            columns={"Total_Filtered_HSPs": "Overlap_Pruned_HSPs"}
        )
        loci = loci[[FAMILY, "Non_Redundant_Loci"]].set_index(FAMILY)
        grouped = intervals.groupby("Primary_Family").Supporting_HSPs_Count
        sizes, support = grouped.size(), grouped.sum()
        sizes.loc["Total"] = len(intervals)
        support.loc["Total"] = intervals.Supporting_HSPs_Count.sum()
        require(
            intervals.Locus_ID.is_unique
            and sizes.reindex(loci.index, fill_value=0)
            .eq(loci.Non_Redundant_Loci)
            .all()
            and sizes.index.isin(loci.index).all(),
            f"Inconsistent interval totals for {name}",
        )
        loci["Interval_Supporting_HSPs"] = support.reindex(loci.index, fill_value=0)
        loci = loci.rename(index={"Total": "Unique_Total"}).reset_index()
        frame = join(hits, loci, FAMILY)
        combined = join(
            combined,
            frame.rename(columns={c: f"{name}_{c}" for c in frame if c != FAMILY}),
            FAMILY,
        )
    genes = []
    for label in ("nonself", "inclusive"):
        folder = DATA / f"wbps18_{label}/genome/gff3_reconciliation"
        frame = overlap_sensitivity(
            read(folder / "gene_level_adhesome_summary.csv"),
            read(folder / "interval_gene_reconciliation.csv"),
        )
        frame.insert(0, "Library", label)
        genes.append(frame)
    total = combined[FAMILY].eq("Unique_Total")
    combined = pd.concat([combined[~total], combined[total]], ignore_index=True)
    return combined, pd.concat(genes, ignore_index=True)


def candidate_sensitivity(surface):
    """Reconstruct gene-level calls from the full matrices before selecting Tier 1."""
    study = "PRJNA1108604"
    name = "scolex_vs_vesicular_wall_paired"
    key = f"{study}_{name}.csv"
    primary = read(CAL / f"de_{key}").set_index("Gene_ID")
    runs = read(CAL / "rnaseq_qc_summary.csv").rename(columns=str.lower)
    conditions = runs.set_index("run_accession").condition
    runs = runs[runs.bioproject == study].set_index("run_accession", drop=False)
    counts = read(CAL / "expression_counts_matrix.csv").set_index("Gene_ID")
    tpm = read(CAL / "expression_tpm_matrix.csv").set_index("Gene_ID")
    checks = read(CAL / f"pairing_sensitivity_{key}")
    params = meta(CAL / "rnaseq_analysis_manifest.json")["parameters"]
    settings = {
        k: params[k]
        for k in ("min_total_counts", "prior_df", "lfc_threshold", "fdr_threshold")
    }
    nominal = checks.loc[checks.Is_Nominal_Pairing, "Pairing_Map"].item()
    primary_de = primary.DE_Status.isin(["Up", "Down"])

    def samples(ids, condition):
        group = runs.loc[list(ids)].copy()
        require(group.condition.eq(condition).all(), f"Unexpected condition for {ids}")
        group["sample_pair_id"] = range(1, len(group) + 1)
        return group.to_dict("records")

    paired_up = []
    for row in checks.itertuples():
        paired = row.Pairing_Map != "unpaired"
        pairs = row.Pairing_Map if paired else nominal
        case, control = zip(*(pair.split(":") for pair in pairs.split("|")))
        contrast = dict(
            name=name,
            case_condition="scolex",
            control_condition="vesicular_wall",
            paired=paired,
        )

        result = run_within_study_de_python(
            counts,
            tpm,
            samples(case, "scolex"),
            samples(control, "vesicular_wall"),
            study,
            {"analysis_role": "within_study_de"},
            contrast,
            **settings,
        ).set_index("Gene_ID")
        up = result.DE_Status.eq("Up")
        de = result.DE_Status.isin(["Up", "Down"])
        require(
            up.sum() == row.N_Up
            and result.DE_Status.eq("Down").sum() == row.N_Down
            and result.DE_Tested.sum() == row.N_Tested
            and (primary_de & de).sum() == row.Primary_Engine_DE_Overlap,
            f"Pairing mismatch: {pairs}",
        )
        if paired:
            paired_up.append(up)
        else:
            unpaired = result
            separated = tpm[list(case)].min(axis=1) > tpm[list(control)].max(axis=1)
    require(
        len(paired_up) == 6 and len(checks) == 7,
        "Expected six pairings and one unpaired fit",
    )
    calls = pd.concat(paired_up, axis=1)
    require(
        calls.all(axis=1).sum() == checks.Robust_Up_All_Pairings_Count.iat[0],
        "Invariant calls",
    )
    genes = surface.Gene_ID
    status = genes.map(primary.DE_Status)
    require(status.eq(surface.Scolex_vs_Wall_DE).all(), "Tier 1 primary DE calls")
    unpaired_status = genes.map(unpaired.DE_Status)
    flags = pd.DataFrame(
        {
            "Scolex_Up_DESeq2": status.eq("Up"),
            "Vesicular_Wall_Enriched_DESeq2": status.eq("Down"),
            "Unpaired_Moderated_t_DE": unpaired_status,
            "Unpaired_Moderated_t_log2FC": genes.map(unpaired.log2FC),
            "Unpaired_Moderated_t_padj": genes.map(unpaired.padj),
            "Scolex_Up_Unpaired_Robust": status.eq("Up") & unpaired_status.eq("Up"),
            "Scolex_Up_Pairings_of_6": genes.map(calls.sum(axis=1)),
            "Scolex_Up_All_6_Pairings": genes.map(calls.all(axis=1)),
            "Min_Scolex_TPM_Above_Max_Wall_TPM": genes.map(separated),
        }
    )
    pos = surface.columns.get_loc("Scolex_vs_Wall_DE") + 1
    tissue = ["Scolex_Mean_TPM", "VesicularWall_Mean_TPM"]
    integrated = tissue + [
        "NonCultured_0h_TPM",
        "Evag_TApos_24_48h_TPM",
        "Evag_TApos_120h_TPM",
    ]
    flags["Tissue_TPM_GE1"] = surface[tissue].ge(1).any(axis=1)
    flags["Integrated_Without_Egg_TPM_GE1"] = surface[integrated].ge(1).any(axis=1)
    flags["Integrated_With_Egg_TPM_GE1"] = (
        surface[integrated + ["Egg_Mean_TPM"]].ge(1).any(axis=1)
    )
    all_means = tpm.loc[genes].T.groupby(conditions).mean().T
    require(all_means.shape[1] == 10, "Unexpected number of non-egg conditions")
    flags["All_Conditions_Without_Egg_TPM_GE1"] = genes.map(all_means.ge(1).any(axis=1))
    flags["All_Conditions_With_Egg_TPM_GE1"] = (
        flags.All_Conditions_Without_Egg_TPM_GE1 | surface.Egg_Mean_TPM.ge(1)
    )
    fits = read(revision.OUT / "S5_DESeq2.csv").set_index("Gene_ID")
    require(
        fits.index.is_unique
        and len(fits) == len(genes)
        and genes.map(fits.Salmon_Paired_Status).eq(status).all(),
        "Inconsistent anatomical DESeq2 summaries",
    )
    for col in fits:
        if not col.startswith("Salmon_Paired_"):
            flags[col] = genes.map(fits[col])
    return pd.concat(
        [
            surface.iloc[:, :pos],
            revision.tier_flags(surface),
            flags,
            surface.iloc[:, pos:],
        ],
        axis=1,
    )


def ankyrin_overlap():
    records = read(DATA / "ankyrin_overlap.csv")
    fraction = records.Ankyrin_overlap / records.Query_span
    require(
        fraction.between(0, 1).all() and records.HSPs.gt(0).all(),
        "Invalid archived overlap fractions",
    )
    fractions = fraction.repeat(records.HSPs)
    positive = fractions[fractions.gt(0)]
    return pd.DataFrame(
        [
            dict(
                Fibronectin_Labeled_HSPs=len(fractions),
                Any_Ankyrin_Overlap=len(positive),
                Q1_Fraction_Among_Overlaps=positive.quantile(0.25),
                Median_Fraction_Among_Overlaps=positive.median(),
                Q3_Fraction_Among_Overlaps=positive.quantile(0.75),
                HSPs_GE50pct=fractions.ge(0.5).sum(),
                HSPs_GE90pct=fractions.ge(0.9).sum(),
            )
        ]
    )


def hitchhiking(master, sensitivity):
    """Count overlapping query cohorts using the title-based family assignment."""
    fib = master.Family_HSP_Counts_JSON.fillna("{}").map(
        lambda x: json.loads(x).get("Fibronectin", 0)
    )
    positive = fib.gt(0)
    zero = positive & master.Total_FNIII_Ig_Repeats.eq(0)
    ank = positive & master.Pfam_Names.str.contains(
        r"(?:^|;)Ank(?:_\d+)?(?:;|$)", na=False
    )
    sarc = master.Evidence_Tier.eq("Tier2_Sarcomeric_Signaling_FNIII_Ig")
    longest = sensitivity.set_index("Cohort").loc["Excl_Top5Pct_Longest"]
    cutoff = float(re.search(r"> ([0-9.]+) aa", longest.Exclusion_Rule)[1])
    giant = master.Protein_Length_aa.gt(cutoff)
    require(
        fib[~giant].sum() == longest.Target_Family_HSPs,
        "Length exclusion differs from S7b",
    )
    rows = []
    for group, mask, reference, denominator in [
        ("No FNIII or Ig domain", zero, "All Fibronectin HSPs", fib.sum()),
        (
            "Ankyrin repeats (including hits to FANK1)",
            ank,
            "All Fibronectin HSPs",
            fib.sum(),
        ),
        (
            f"Ankyrin repeats and length >{cutoff:,.1f} aa",
            ank & giant,
            "Fibronectin HSPs removed with longest 5%",
            fib[giant].sum(),
        ),
        (
            "Tier 2 sarcomeric/signaling",
            sarc,
            "All library HSPs in this tier",
            master.loc[sarc, "Homology_HSP_Count"].sum(),
        ),
    ]:
        count = fib[mask].sum()
        rows.append(
            dict(
                Query_Group=group,
                Proteins=mask.sum(),
                All_Library_HSPs=master.loc[mask, "Homology_HSP_Count"].sum(),
                Regex_Fibronectin_HSPs=count,
                Denominator=reference,
                Reference_HSPs=denominator,
                Share_Pct=round(100 * count / denominator, 1),
            )
        )
    # Keep reported target counts separate from the qualifying HSP counts.
    # A title containing “ankyrin” can contribute multiple Fibronectin HSPs.
    queries = master.loc[ank | sarc, ["Protein_ID", "Homology_HSP_Count"]].copy()
    queries["Query_Group"] = sarc.loc[queries.index].map(
        {True: "Tier 2 sarcomeric/signaling", False: "Ankyrin repeats"}
    )
    queries["Fibronectin_Labeled_HSPs"] = fib.loc[queries.index]
    audit = join(
        queries,
        read(DATA / "ankyrin_title_audit.csv"),
        ["Protein_ID", "Fibronectin_Labeled_HSPs"],
    )
    require(
        not (ank & sarc).any()
        and audit.Protein_ID.is_unique
        and audit.Reported_Targets.between(1, 500).all()
        and audit.Fibronectin_HSPs_With_Ankyrin_In_Title.between(
            0, audit.Fibronectin_Labeled_HSPs
        ).all(),
        "Inconsistent title and target counts",
    )
    audit["At_500_Target_Limit"] = audit.Reported_Targets.eq(500)
    audit = audit.sort_values(["Query_Group", "Protein_ID"])
    return pd.DataFrame(rows), audit


def catalogs(master):
    ids = ["Protein_ID", "Gene_ID", "Protein_Length_aa"]
    rescue = read(
        DATA / "proteome_deconvolution/pfam_positive_blastp_negative_audit.csv"
    )
    audit = read(DATA / "assembly_audit_tier1/cross_assembly_gene_matrix.csv")
    master["Pfam_Rescue"] = master.Protein_ID.isin(rescue.Protein_ID)
    surface = join(master[master.Evidence_Tier == TIER1], audit, ids)
    other = master[
        master.Evidence_Tier.isin(
            [
                "Tier2_Intracellular_Adhesome_Linker",
                "Tier2_Sarcomeric_Signaling_FNIII_Ig",
                "Ambiguous_Incomplete",
            ]
        )
    ]
    both = pd.concat([surface, other])
    join(
        both[both.Pfam_Rescue][ids + ["Evidence_Tier"]],
        rescue[ids + ["Evidence_Tier"]],
        ids + ["Evidence_Tier"],
    )
    join(
        both[ids],
        read(DATA / "assembly_audit_tier1_2_ambig/cross_assembly_gene_matrix.csv")[ids],
        ids,
    )
    cohorts = []
    for group, catalog in (
        ("all_proteome", master),
        ("tier1_2_ambig", both),
        ("tier1", surface),
    ):
        folder = DATA / f"assembly_audit_{group}"
        frame = join(
            read(folder / "assembly_qc_summary.csv"),
            read(folder / "cross_assembly_summary.csv"),
            "Assembly",
        )
        require(frame.Total_Proteins_Evaluated.eq(len(catalog)).all(), group)
        frame.insert(0, "Cohort", group)
        cohorts.append(frame)
    return candidate_sensitivity(surface), other, pd.concat(cohorts, ignore_index=True)


def salmon_run_qc():
    """Reconcile each published run with the archived Salmon counters and design."""
    qc = read(DATA / "rnaseq_salmon/salmon_qc_summary.tsv")
    runs = pd.DataFrame(meta(ROOT / "data/rnaseq_manifest.json")["runs"])
    keys = ["run_accession", "bioproject", "condition", "sample_pair_id"]
    require(
        len(qc) == qc.run_accession.nunique() == 32,
        "Expected 32 distinct Salmon runs",
    )
    details = join(qc, runs[keys + ["sample_alias", "confounding_note"]], keys)
    qc = details.set_index("run_accession").loc[qc.run_accession].reset_index()
    qc = qc.rename(columns={"confounding_note": "sampling_note"})
    qc["archived_condition"] = qc.condition
    qc["condition"] = qc.condition.replace({"single_egg": "egg_derived"})
    decoys = []
    for row in qc.itertuples():
        path = (
            DATA / "rnaseq_salmon/quant" / row.run_accession / "aux_info/meta_info.json"
        )
        info = meta(path)
        require(
            info["num_processed"] == row.num_processed > 0
            and info["num_mapped"] == row.num_mapped
            and 0 <= info["num_decoy_fragments"] <= row.num_processed,
            f"Inconsistent Salmon counts for {row.run_accession}",
        )
        decoys.append(info["num_decoy_fragments"])
    # Report the original decoy counter separately. It overlaps other filters.
    pos = qc.columns.get_loc("percent_mapped") + 1
    qc.insert(pos, "num_decoy_fragments", decoys)
    qc.insert(
        pos + 1,
        "percent_decoy_fragments",
        100 * qc.num_decoy_fragments / qc.num_processed,
    )
    return qc


def expression():
    qc = salmon_run_qc()
    contrasts = {}
    for profile in ("strict30", "cal10"):
        folder = DATA / f"rnaseq_deseq2_{profile}"
        manifest = meta(folder / "rnaseq_analysis_manifest.json")
        flags = read(folder / "rnaseq_qc_summary.csv").set_index("Run_Accession")
        qc[profile + "_Included"] = qc.run_accession.map(flags.Included_In_Analysis)
        for study, block in manifest["studies"].items():
            for item in block["outputs"]:
                if item["status"] != "completed":
                    continue
                key = study, item["contrast"]
                design = item["Study_Design_Note"]
                if study == "PRJNA1218421":
                    design = (
                        design.split(" (n=")[0]
                        + ". Pooled parenchymatous RNA after vesicle removal in all groups, four parasites per library from one pig."
                    )
                elif item["paired"]:
                    design = "Porcine scolex vs vesicular wall. Pairing inferred from replicate numbers. File pairing and host independence remain unconfirmed."
                row = contrasts.setdefault(
                    key,
                    dict(
                        BioProject=study,
                        Contrast=key[1],
                        Role=item["role"],
                        Paired=item["paired"],
                        Host_Confounding=item["host_confounding_flag"],
                        Test=item["statistical_test"],
                        Design=design,
                    ),
                )
                detail = pd.read_csv(
                    folder / item["file"],
                    usecols=["DE_Tested", "DE_Status", "N_Case", "N_Control"],
                )
                row.update(
                    N_Case=detail.N_Case.iat[0], N_Control=detail.N_Control.iat[0]
                )
                for k, count in {
                    "n_tested": detail.DE_Tested.sum(),
                    "n_up": detail.DE_Status.eq("Up").sum(),
                    "n_down": detail.DE_Status.eq("Down").sum(),
                }.items():
                    require(count == item[k], f"{profile} {key} {k}")
                    row[f"{profile}_{k}"] = count
    params = meta(CAL / "rnaseq_analysis_manifest.json")["parameters"]
    enrichment = read(CAL / "adhesome_expression_enrichment.csv")
    keys = ["BioProject", "Contrast", "Category_Type", "Direction"]
    require(
        not enrichment.duplicated([*keys, "Category_Value"]).any(),
        "Duplicate enrichment tests",
    )
    enrichment["BH_Family_Size"] = enrichment.groupby(keys).Category_Value.transform(
        "size"
    )
    for _, family in enrichment.groupby(keys):
        for tail in ("Greater", "TwoSided"):
            adjusted = benjamini_hochberg(family[f"Fisher_P_{tail}"].to_numpy())
            require(
                (family[f"BH_FDR_{tail}"] - adjusted).abs().lt(1e-10).all(),
                f"Cannot reconstruct BH family for {tail}",
            )
    tests = (
        enrichment.BioProject.eq("PRJNA1218421")
        & enrichment.Category_Type.eq("Evidence_Tier")
        & enrichment.Direction.isin(["Up", "Down"])
    )
    require(tests.sum() == 9 * 6 * 2, "Incomplete directional culture tier tests")
    enrichment.loc[tests, "Culture_108_Directional_Tier_BH_P"] = benjamini_hochberg(
        enrichment.loc[tests, "Fisher_P_Greater"].to_numpy()
    )
    enrichment["Included_In_Original_S9c"] = (
        enrichment.BH_FDR_Greater <= params["fdr_threshold"]
    ) | enrichment.Category_Value.str.contains("Tier1")
    enrichment["Outside_Tested"] = (
        enrichment.Not_Category_And_DE + enrichment.Not_Category_Not_DE
    )
    enrichment["Outside_DE_Rate"] = (
        enrichment.Not_Category_And_DE / enrichment.Outside_Tested
    )
    require(
        (enrichment.Category_Total_Tested + enrichment.Outside_Tested)
        .eq(enrichment.Background_Total_Tested)
        .all(),
        "Enrichment denominators inconsistent",
    )
    pairing = pd.concat(
        [read(p) for p in sorted(CAL.glob("pairing_sensitivity_*.csv"))]
    )
    return (
        qc,
        pd.DataFrame(contrasts.values()).convert_dtypes(),
        enrichment,
        pairing,
    )


def sections():
    inputs, libraries, provenance = references()
    master = read(DATA / "master_integrated_adhesome_catalog.csv")
    master["Observed_Ortholog_Scope"] = master.Observed_Ortholog_Scope.replace(
        {METAZOA_SOURCE: METAZOA_LABEL}
    )
    surface, other, qc = catalogs(master)
    phase, genes = phase_a(libraries, qc.Assembly.unique())
    fniii = DATA / "fniii_inflation"
    sensitivity = read(fniii / "fniii_leave_giant_out_sensitivity.csv")
    title_groups, title_audit = hitchhiking(master, sensitivity)
    salmon, contrasts, enrichment, pairing = expression()
    cyst = DATA / "cyst_proteomics"
    support = read(cyst / "adhesome_proteomics_support.csv")
    detected = support[
        (support.Evidence_Tier == TIER1) & support.Detected_in_Cyst_Proteome
    ]
    join(
        surface[surface.Detected_in_Cyst_Proteome][["Protein_ID"]],
        detected[["Protein_ID"]],
        "Protein_ID",
    )
    detected = join(
        detected, read(revision.OUT / "S10c_Proteomics_Adjustments.csv"), "Gene_ID"
    )
    require(
        (detected.Proteomics_PValue - detected.Published_P).abs().lt(1e-10).all(),
        "Mismatched protein P values",
    )
    detected = detected.drop(columns="Published_P")
    scope = read(DATA / "orthology_context/orthology_summary_by_tier.csv")
    scope["N_Broad_Combined"] = (
        scope.N_Broad_Eukaryotic_Observed + scope.N_Broad_Metazoan_Or_Platyhelminth
    )
    scope["Pct_Broad_Combined"] = (
        100 * scope.N_Broad_Combined / scope.Total_Genes
    ).round(2)
    scope = scope.rename(columns=lambda key: key.replace(METAZOA_SOURCE, METAZOA_LABEL))
    revision_tables = {
        name: (title, read(revision.OUT / f"{name}.csv"))
        for name, title in revision.SHEETS.items()
    }
    return {
        "S1a_Inputs": ("Frozen input files and SHA-256 checksums", inputs),
        "S1b_UniProt": ("UniProt family counts by library", libraries),
        "S1c_Provenance": (
            "Archived decisions, source checksums and revision provenance",
            provenance,
        ),
        "S2_G4": ("Search engine benchmark", benchmark()),
        "S3_Phase_A": (
            "Overlap-pruned HSPs and interval support by family and in total",
            phase,
        ),
        "S4_GFF3": ("Gene reconciliation by library, including totals", genes),
        "S5_Tier1": ("Tier 1 catalog with assembly and pairing sensitivity", surface),
        "S6_Tier2_Ambiguous": ("Tier 2 and ambiguous catalog", other),
        "S7a_HC3": (
            "HC3 regression coefficients",
            read(fniii / "fniii_inflation_regression.csv"),
        ),
        "S7b_Bootstrap": (
            "Leave-giant-out sensitivity",
            sensitivity,
        ),
        "S7c_Fibronectin_Hitchhiking": (
            "Fibronectin title matches by query architecture",
            title_groups,
        ),
        "S7d_Ankyrin": (
            "Fraction of the query span overlapping ankyrin annotations",
            ankyrin_overlap(),
        ),
        "S7e_Query_Audit": (
            "Reported targets and qualifying HSPs with ankyrin in the reference title",
            title_audit,
        ),
        "S8_Assembly_QC": ("Assembly QC and miniprot support by cohort", qc),
        "S9a_Salmon_QC": (
            "Run-level CDS assignment, decoy counts, sampling and inclusion",
            salmon,
        ),
        "S9b_DESeq2": ("Within-study contrasts by QC threshold", contrasts),
        "S9c_Enrichment": (
            "All enrichment tests under the relaxed 10% threshold",
            enrichment,
        ),
        "S9d_Pairing": (
            "Moderated t sensitivity across pair assignments and without pairing",
            pairing,
        ),
        **{
            name: value
            for name, value in revision_tables.items()
            if name.startswith("S9")
        },
        "S10a_Orthology": (
            "Observed Compara scope and combined broad categories",
            scope,
        ),
        "S10b_Proteomics": (
            "Larval cyst evidence by tier",
            read(cyst / "proteomics_support_by_tier.csv"),
        ),
        "S10c_Detected": ("Tier 1 proteins detected in cysts", detected),
        "S10d_Audit": revision_tables["S10d_Audit"],
    }


def glossary():
    """Reader definitions for archived field names, category values and denominators."""
    rows = [
        (
            "Total Transcriptomic Hits",
            "Distinct reference hits from the predicted coding sequence (CDS) search. "
            "These counts provide no measurement of RNA abundance.",
            "S3_Phase_A",
        ),
        (
            "Non_Redundant_Loci",
            "Merged alignment intervals by primary family label. Several intervals can map to one gene.",
            "S3_Phase_A",
        ),
        (
            "Annotated_Intronic_Intervals",
            "Gene overlaps below the 15 bp exon or CDS threshold. Of 38 in the non-self search, "
            "35 had no exon or CDS overlap and three overlapped 7, 9 or 13 bp.",
            "S4_GFF3",
        ),
        (
            TIER1,
            "A candidate protein model with qualifying domains and a predicted signal peptide (SP) "
            "or transmembrane segment (TM). Localization and adhesive function remain untested.",
            "S5_Tier1",
        ),
        (
            "Secreted",
            "Predicted SP without a predicted TM. Secretion remains unconfirmed.",
            "S5_Tier1",
        ),
        (
            "Secreted_TM",
            "Predicted SP and at least one predicted TM.",
            "S5_Tier1",
        ),
        (
            "Transmembrane",
            "At least one predicted TM without a predicted SP.",
            "S5_Tier1",
        ),
        (
            "Intracellular",
            "Neither SP nor TM was predicted. The cellular compartment is unknown.",
            "S6_Tier2_Ambiguous",
        ),
        (
            "Tier2_Intracellular_Adhesome_Linker",
            "Plaque or cytoskeletal candidates and models with qualifying adhesion domains "
            "but no predicted SP or TM. Localization remains unresolved.",
            "S6_Tier2_Ambiguous",
        ),
        (
            "Tier2_Sarcomeric_Signaling_FNIII_Ig",
            "FNIII or Ig models with signaling or sarcomeric features, or high-repeat "
            "models without predicted SP or TM.",
            "S6_Tier2_Ambiguous",
        ),
        (
            "Non_Adhesin",
            "Outside the sequence-based catalog. An adhesion role remains possible.",
            "S9c_Enrichment",
        ),
        (
            "Complete",
            "One intact alignment covering ≥85% of the annotated model at ≥70% identity. "
            "The underlying gene model could itself be incomplete.",
            "S8_Assembly_QC",
        ),
        (
            "Contig_N50",
            "N50 of nuclear assembly sequences as deposited, including scaffolds. "
            "Sequences at least this long account for at least half the nuclear assembly length.",
            "S8_Assembly_QC",
        ),
        (
            "vesicular_cyst_1 … vesicular_cyst_3",
            "Nominal wall–scolex pairs inferred from replicate numbers. "
            "The file-to-cyst key and host independence remain unconfirmed.",
            "S9a_Salmon_QC",
        ),
        (
            "single_egg",
            "Archived code for egg_derived. Each library used two eggs. "
            "Both aliquots came from one stool specimen.",
            "S9a_Salmon_QC",
        ),
        (
            "num_decoy_fragments",
            "Salmon fragments discarded in favor of genomic decoys. "
            "The count overlaps filtering counters and cannot quantify host RNA.",
            "S9a_Salmon_QC",
        ),
        (
            "percent_decoy_fragments",
            "100 × num_decoy_fragments / num_processed. Adding this percentage to percent_mapped "
            "does not yield a genome alignment rate.",
            "S9a_Salmon_QC",
        ),
        (
            "Not_Sig",
            "Tested but missed one or both call criteria. A call required BH-adjusted P ≤0.05 "
            "and absolute estimated log₂ fold change ≥1.",
            "S9h_Tissue",
        ),
        (
            "Scolex_Up_Unpaired_Robust",
            "Met both scolex-up criteria in the nominally paired DESeq2 and unpaired moderated t analyses. "
            "See Salmon_Unpaired_Status for unpaired DESeq2.",
            "S5_Tier1",
        ),
        (
            "Scolex_Up_Pairings_of_6",
            "Number of the six possible pairings that met both scolex-up criteria "
            "under the moderated t method. All six reuse the same libraries.",
            "S5_Tier1",
        ),
        (
            "DE_Rate_Background",
            "Overall differential expression rate among all tested genes, including those in the category.",
            "S9c_Enrichment",
        ),
        (
            "Outside_DE_Rate",
            "Differential expression rate among tested genes outside the category. "
            "This is the comparison group for Fisher’s exact test.",
            "S9c_Enrichment",
        ),
    ]
    return pd.DataFrame(rows, columns=["Field or value", "Interpretation", "Worksheet"])


def values(frame):
    for row in frame.astype(object).itertuples(index=False, name=None):
        yield tuple(None if pd.isna(x) else x for x in row)


def sheet(book, name, frame):
    ws = book.create_sheet(name)
    cover = name == "README_Index"
    ws.freeze_panes = "A2" if cover else "B2"
    ws.sheet_view.showGridLines = False
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToHeight = 0
    ws.print_title_rows = "1:1"
    accent = "133451" if cover else "106D70"
    ws.sheet_properties.tabColor = accent
    ws.append(list(frame.columns))
    for row in values(frame):
        ws.append(row)
    ws.auto_filter.ref = ws.dimensions
    heights = {}
    for col in ws.columns:
        header = col[0]
        content_width = max(
            (len(str(c.value)) + 4 for c in col[1:] if isinstance(c.value, str)),
            default=16,
        )
        width = min(58, max(content_width, min(36, len(header.value) + 5)))
        ws.column_dimensions[header.column_letter].width = width
        if not cover:
            header.value = header.value.replace("_", " ")
        for c in col:
            head = c.row == 1
            bg = accent if head else ("EAF3F5" if c.row % 2 == 0 else "FFFFFF")
            c.fill = PatternFill("solid", fgColor=bg)
            c.font = Font(
                name="Calibri",
                size=11,
                color="FFFFFF" if head else "173756",
                bold=head or c.column == 1,
            )
            c.alignment = Alignment(vertical="center", wrap_text=True)
            v = c.value
            if isinstance(v, str):
                c.data_type = "s"
                lines = len(
                    textwrap.wrap(v, max(8, int(width * 0.88) - (4 if head else 0)))
                )
                heights[c.row] = max(heights.get(c.row, 0), 16 * lines + 7)
            elif (
                isinstance(v, float)
                and v
                and (
                    abs(v) < 0.001
                    or any(
                        s in header.value.lower()
                        for s in (
                            "evalue",
                            "pvalue",
                            "p value",
                            "padj",
                            "fdr",
                            "fisher p",
                        )
                    )
                )
            ):
                c.number_format = "0.000E+00"
            elif isinstance(v, float) and not v.is_integer():
                c.number_format = "#,##0.0000##"
            elif type(v) in (int, float):
                c.number_format = "#,##0"
    for i, height in heights.items():
        ws.row_dimensions[i].height = min(405, max(height, 40 if i == 1 else 23))
    if cover or name == "Glossary":
        for cell in ws["A" if cover else "C"][1:]:
            cell.hyperlink = Hyperlink(
                ref=cell.coordinate, location=f"'{cell.value}'!A1"
            )
            cell.font = Font(
                name="Calibri", bold=True, underline="single", color="106D70"
            )


def verify(frame, rows, label):
    for i, (original, copy) in enumerate(zip(values(frame), rows, strict=True), 2):
        for a, b in zip(original, copy, strict=True):
            if isinstance(b, str):
                require(
                    b.casefold()
                    not in {"nan", "inf", "-inf", "<na>", "nat", "#n/a", "#num!"},
                    f"{label} row {i}: invalid literal {b}",
                )
            if a is None:
                ok = b is None or b == ""
            elif type(a) in (float, int):
                ok = (
                    b is not None
                    and math.isfinite(a)
                    and math.isclose(a, float(b), rel_tol=1e-14)
                )
            else:
                ok = str(a) == str(b)
            require(ok, f"{label} row {i}: {a!r} became {b!r}")


def save_workbook(book, path):
    """Exclude build timestamps from the document metadata and ZIP directory."""
    buffer = BytesIO()
    book.save(buffer)
    with ZipFile(buffer) as original, ZipFile(path, "w") as target:
        for name in original.namelist():
            content = original.read(name)
            if name == "docProps/core.xml":
                properties = ElementTree.fromstring(content)
                for key in ("created", "modified"):
                    stamp = properties.find("{http://purl.org/dc/terms/}" + key)
                    if stamp is not None:
                        properties.remove(stamp)
                content = ElementTree.tostring(properties, encoding="utf-8")
            target.writestr(ZipInfo(name), content, compress_type=ZIP_DEFLATED)


def export(folder):
    parts = sections()
    definitions = glossary()
    require(definitions.Worksheet.isin(parts).all(), "Invalid Glossary worksheet link")
    index = [
        (
            "Glossary",
            "How to read archived fields, categories and denominators",
            len(definitions),
            None,
            None,
        )
    ]
    tables = {}
    for number, title in TITLES.items():
        group = {
            name: f
            for name, (_, f) in parts.items()
            if re.match(r"S[0-9]+", name).group() == number
        }
        if len(group) == 1:
            combined = next(iter(group.values()))
        else:
            combined = pd.concat(
                [f.assign(Section=name) for name, f in group.items()], ignore_index=True
            )
            combined = combined[["Section", *combined.columns.drop("Section")]]
        tables[f"Table_{number}.csv"] = combined
        for name, frame in group.items():
            file = f"Table_{name}.csv" if len(group) > 1 else f"Table_{number}.csv"
            tables[file] = frame
            index.append(
                (name, parts[name][0], len(frame), file, f"Table_{number}.csv")
            )
    cover = pd.DataFrame(
        index, columns=["Worksheet", "Content", "Rows", "Section CSV", "Full table"]
    )
    book = Workbook()
    book.remove(book.active)
    book.properties.title = "Taenia solium adhesome | Supplementary Tables S1–S10"
    sheets = {
        "README_Index": cover,
        "Glossary": definitions,
        **{k: v for k, (_, v) in parts.items()},
    }
    for name, frame in sheets.items():
        sheet(book, name, frame)
    path = folder / "Supplementary_Tables_S1_to_S10.xlsx"
    save_workbook(book, path)
    check = load_workbook(path, data_only=False)
    require(check.sheetnames == list(sheets), "Sheet order changed")
    for name, frame in sheets.items():
        ws = check[name]
        require(ws.freeze_panes and ws.auto_filter.ref, name)
        require(all(c.data_type not in ("e", "f") for line in ws for c in line), name)
        rows = ws.values
        require(list(next(rows)) == [c.replace("_", " ") for c in frame], name)
        verify(frame, rows, name)
    check.close()
    for file, frame in tables.items():
        target = folder / file
        frame.to_csv(target, index=False, lineterminator="\n")
        with target.open(newline="") as source:
            rows = csv.reader(source)
            require(next(rows) == list(frame.columns), file)
            verify(frame, rows, file)
        print(f"{file}: {len(frame)}")
    for number, title in TITLES.items():
        shutil.copyfile(
            folder / f"Table_{number}.csv", folder / f"Table_{number}_{title}.csv"
        )
    print(f"{path.name}: {len(sheets)} worksheets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--refresh-provenance",
        action="store_true",
        help="Update the production manifest after verifying all revised plates and sources.",
    )
    if parser.parse_args().refresh_provenance:
        refresh_provenance()
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=DEST) as tmp:
        export(Path(tmp))
        for file in Path(tmp).iterdir():
            file.replace(DEST / file.name)
