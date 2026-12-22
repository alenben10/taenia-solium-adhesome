#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas>=2", "openpyxl>=3.1"]
# ///
"""Rebuild the manuscript tables from frozen outputs. Requires pandas and openpyxl."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import shutil
import sys
import textwrap
from pathlib import Path
from tempfile import TemporaryDirectory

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

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
DATA = ROOT / "data/analysis"
CAL = DATA / "rnaseq_deseq2_cal10"
DEST = ROOT / "manuscript/supplementary_tables"
TIER1 = "Tier1_Surface_Secreted_Adhesin"
FAMILY = "Protein_Family"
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


def references():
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
    summary.update(prov["gates"])
    summary["UniProt_raw_SHA256"] = (
        next((RAW / "uniprot").glob("*inclusive_raw.fasta.sha256"))
        .read_text()
        .split()[0]
    )
    summary["Referenced_manifests"] = len(prov["manifests"])
    summary[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    tracked = {r["path"]: r["sha256"] for r in prov["manifests"]}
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
    figures = meta(path)
    for fig in figures.values():
        for file, stats in fig["files"].items():
            require(
                hashlib.sha256((path.parent / file).read_bytes()).hexdigest()
                == stats["sha256"],
                f"Stale figure checksum: {file}",
            )
            summary[file] = stats["sha256"]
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
        rows.append(
            dict(
                Comparison=name,
                Queries=design[key]["count"],
                Engine=engine,
                **metrics,
                **overlap,
                Gate_Status=gate["status"],
                **{k: v for k, v in details.items() if k.startswith("wbps18_")},
                Diagnosis=details.get("diagnosis", decision.get("diagnosis")),
                Production_Allocation=gate["production_engine_allocation"][
                    (
                        "full_genome_assemblies_phase_a"
                        if sample == "scaffolds"
                        else "wbps18_cds_transcriptome_phase_a"
                    )
                ],
            )
        )
    result = pd.DataFrame(rows)
    result["split_reference_rate"] = (
        result.split_reference_count / result.reference_loci
    )
    result["merged_candidate_rate"] = (
        result.merged_candidate_count / result.candidate_loci
    )
    return result


def phase_a(families, assemblies):
    base = DATA / "wbps18_nonself"
    combined = join(
        families[[FAMILY]],
        read(base / "crossover/crossover_summary_all_families.csv"),
        FAMILY,
    )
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
        hits = hits[~hits[FAMILY].isin(["Category_Assignment_Sum", "Unique_Total"])]
        frame = join(
            hits, loci[loci[FAMILY] != "Total"][[FAMILY, "Non_Redundant_Loci"]], FAMILY
        )
        combined = join(
            combined,
            frame.rename(columns={c: f"{name}_{c}" for c in frame if c != FAMILY}),
            FAMILY,
        )
    genes = []
    for label in ("nonself", "inclusive"):
        frame = read(
            DATA
            / f"wbps18_{label}/genome/gff3_reconciliation/gene_level_adhesome_summary.csv"
        )
        frame.insert(0, "Library", label)
        genes.append(frame)
    return combined, pd.concat(genes, ignore_index=True)


def candidate_sensitivity(surface):
    """Reconstruct gene-level calls from the full matrices before selecting Tier 1."""
    study = "PRJNA1108604"
    name = "scolex_vs_vesicular_wall_paired"
    key = f"{study}_{name}.csv"
    primary = read(CAL / f"de_{key}").set_index("Gene_ID")
    runs = read(CAL / "rnaseq_qc_summary.csv").rename(columns=str.lower)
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
    return pd.concat([surface.iloc[:, :pos], flags, surface.iloc[:, pos:]], axis=1)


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
    return pd.DataFrame(rows)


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


def expression():
    qc = read(DATA / "rnaseq_salmon/salmon_qc_summary.tsv")
    contrasts = {}
    calibrated = CAL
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
                row = contrasts.setdefault(
                    key,
                    dict(
                        BioProject=study,
                        Contrast=key[1],
                        Role=item["role"],
                        Paired=item["paired"],
                        Host_Confounding=item["host_confounding_flag"],
                        Test=item["statistical_test"],
                        Design=item["Study_Design_Note"],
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
    params = meta(calibrated / "rnaseq_analysis_manifest.json")["parameters"]
    enrichment = read(calibrated / "adhesome_expression_enrichment.csv")
    tests = (
        enrichment.BioProject.eq("PRJNA1218421")
        & enrichment.Category_Type.eq("Evidence_Tier")
        & enrichment.Direction.isin(["Up", "Down"])
    )
    require(tests.sum() == 9 * 6 * 2, "Incomplete study-wide tier tests")
    enrichment.loc[tests, "Study_Wide_Tier_BH_FDR_Greater"] = benjamini_hochberg(
        enrichment.loc[tests, "Fisher_P_Greater"].to_numpy()
    )
    keep = (
        enrichment.BH_FDR_Greater <= params["fdr_threshold"]
    ) | enrichment.Category_Value.str.contains("Tier1")
    pairing = pd.concat(
        [read(p) for p in sorted(calibrated.glob("pairing_sensitivity_*.csv"))]
    )
    return (
        qc,
        pd.DataFrame(contrasts.values()).convert_dtypes(),
        enrichment[keep],
        pairing,
    )


def sections():
    inputs, libraries, provenance = references()
    master = read(DATA / "master_integrated_adhesome_catalog.csv")
    surface, other, qc = catalogs(master)
    phase, genes = phase_a(libraries, qc.Assembly.unique())
    fniii = DATA / "fniii_inflation"
    sensitivity = read(fniii / "fniii_leave_giant_out_sensitivity.csv")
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
    return {
        "S1a_Inputs": ("Frozen input files and SHA-256 checksums", inputs),
        "S1b_UniProt": ("UniProt family counts by library", libraries),
        "S1c_Provenance": (
            "Production gates, figure checksums and library audits",
            provenance,
        ),
        "S2_G4": ("Held-out engine comparisons", benchmark()),
        "S3_Phase_A": ("Genome and CDS searches with WBPS18 crossover", phase),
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
            hitchhiking(master, sensitivity),
        ),
        "S8_Assembly_QC": ("Assembly QC and miniprot support by cohort", qc),
        "S9a_Salmon_QC": ("Run-level mapping and inclusion", salmon),
        "S9b_DESeq2": ("Within-study contrasts by QC threshold", contrasts),
        "S9c_Enrichment": ("Selected calibrated enrichment tests", enrichment),
        "S9d_Pairing": ("Paired permutations and unpaired analysis", pairing),
        "S10a_Orthology": (
            "Observed Compara scope",
            read(DATA / "orthology_context/orthology_summary_by_tier.csv"),
        ),
        "S10b_Proteomics": (
            "Larval cyst evidence by tier",
            read(cyst / "proteomics_support_by_tier.csv"),
        ),
        "S10c_Detected": ("Tier 1 proteins detected in cysts", detected),
    }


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
    if cover:
        for cell in ws["A"][1:]:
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


def export(folder):
    parts = sections()
    index = []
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
            combined.insert(0, "Section", combined.pop("Section"))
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
    sheets = {"README_Index": cover, **{k: v for k, (_, v) in parts.items()}}
    for name, frame in sheets.items():
        sheet(book, name, frame)
    path = folder / "Supplementary_Tables_S1_to_S10.xlsx"
    book.save(path)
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
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=DEST) as tmp:
        export(Path(tmp))
        for file in Path(tmp).iterdir():
            file.replace(DEST / file.name)
