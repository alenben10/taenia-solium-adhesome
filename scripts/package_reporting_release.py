#!/usr/bin/env python3
"""Build or verify a local reporting release. Does not contact any external service."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile, ZipInfo

if __package__:
    from . import derived_tables
else:
    import derived_tables


ROOT = Path(__file__).resolve().parents[1]
VERSION = "1.0.0-rc.3"
RELEASE = f"taenia-solium-adhesome-{VERSION}"
INDEX = "release_manifest.json"
FIGURES = "figures/figures_manifest.json"
RNA_RUNS = "data/rnaseq_manifest.json"
PROVENANCE = "data/analysis/production_provenance_manifest.json"
PLATES = (
    "Fig1_genomic_reconciliation_and_cross_assembly",
    "Fig2_proteome_deconvolution_architecture",
    "Fig3_fniii_length_repeat_inflation",
    "Fig4_cross_assembly_miniprot_completeness",
    "Fig5_within_study_rnaseq_expression",
    "Fig6_orthology_and_cyst_proteomics",
    "FigS1_g4_engine_benchmark_and_pairing_sensitivity",
    "FigS2_anatomical_libraries",
)
TABLE_ALIASES = (
    "S1_reference_inputs_and_uniprot_library",
    "S2_g4_engine_concordance_benchmark",
    "S3_phase_a_genomes_transcriptome_crossover",
    "S4_wbps18_gff3_gene_reconciliation",
    "S5_tier1_surface_secreted_adhesins_catalog",
    "S6_tier2_ambiguous_and_pfam_rescues",
    "S7_fniii_inflation_ols_and_bootstrap",
    "S8_cross_assembly_qc_and_miniprot",
    "S9_rnaseq_qc_deseq2_enrichment_pairing",
    "S10_orthology_and_cyst_proteomics",
)
SECTIONS = """
S1a_Inputs S1b_UniProt S1c_Provenance
S7a_HC3 S7b_Bootstrap S7c_Fibronectin_Hitchhiking S7d_Ankyrin S7e_Query_Audit
S9a_Salmon_QC S9b_DESeq2 S9c_Enrichment S9d_Pairing S9e_Designs S9f_Adjustments
S9g_Libraries S9h_Tissue S9i_Controls S9j_Label_Sensitivity S9k_Culture_QC S9l_Pairing_Range
S10a_Orthology S10b_Proteomics S10c_Detected S10d_Audit
""".split()
TABLES = "manuscript/supplementary_tables"

# Deliberately enumerate inputs. Neither Git tracking nor the contents of a
# working directory determine what is distributed with the article.
FILES = sorted(
    {
        "CITATION.cff",
        "LICENSE",
        "README.md",
        "pyproject.toml",
        "config/parameters.json",
        "data/README.md",
        "data/datasets.json",
        RNA_RUNS,
        "data/raw/inputs_sha256.txt",
        "data/raw/reference_library_manifest_inclusive.json",
        "data/raw/reference_library_manifest_nonself.json",
        "data/raw/uniprot/excluded_taxid_6204_records.tsv",
        "data/analysis/g4_engine_benchmark/g4_gate_decision.json",
        derived_tables.ARCHIVE,
        derived_tables.MANIFEST,
        PROVENANCE,
        FIGURES,
        "manuscript/manuscript.md",
        "manuscript/supplementary_materials.md",
        *(
            f"manuscript/Taenia_solium_Adhesome_{part}.{ext}"
            for part in ("Manuscript", "Supplementary_Materials")
            for ext in ("pdf", "docx")
        ),
        *(f"figures/{plate}.{ext}" for plate in PLATES for ext in ("pdf", "png")),
        f"{TABLES}/Supplementary_Tables_S1_to_S10.xlsx",
        *(f"{TABLES}/Table_S{n}.csv" for n in range(1, 11)),
        *(f"{TABLES}/Table_{name}.csv" for name in (*TABLE_ALIASES, *SECTIONS)),
        "analysis/__init__.py",
        "analysis/analyze_rnaseq_expression.py",
        "analysis/deconvolve_adhesome.py",
        "src/__init__.py",
        "src/blast_parser.py",
        "src/config.py",
        "src/families.py",
        "src/hsp_filters.py",
        "scripts/build_supplementary_tables.py",
        "scripts/derived_tables.py",
        "scripts/export_manuscript_docx_pdf.py",
        "scripts/generate_publication_figures.py",
        "scripts/package_reporting_release.py",
        "scripts/revision_statistics.py",
        "scripts/rc1_source_provenance.json",
        "scripts/summarize_ankyrin_overlap.py",
        "scripts/pubfigs/__init__.py",
        "scripts/pubfigs/style.py",
        *(
            f"scripts/pubfigs/fig{number}.py"
            for number in (1, 2, 3, 4, 5, 6, "S1", "S2")
        ),
        "tests/test_consensus_tables.py",
        "tests/test_derived_tables.py",
        "tests/test_deseq2_provenance.py",
        "tests/test_manuscript_reporting.py",
        "tests/test_rc3_workbook.py",
        "tests/test_package_reporting_release.py",
        "tests/test_revision_statistics.py",
    }
)


def manifest(files):
    return {
        "release": RELEASE,
        "version": VERSION,
        "scope": "Local reporting candidate. See README.md and data/README.md for reproduction, exclusions and attribution.",
        "files": files,
    }


def fingerprint(content):
    return {"bytes": len(content), "sha256": derived_tables.digest(content)}


def check_links(files, read):
    """Check that the packaged figures, source records and archived inputs agree."""
    derived = json.loads(read(derived_tables.MANIFEST))
    if files[derived_tables.ARCHIVE]["sha256"] != derived["archive_sha256"]:
        raise ValueError("Stale reporting archive")
    sources = {entry["path"]: entry["sha256"] for entry in derived["files"]}
    sources.update({path: item["sha256"] for path, item in files.items()})
    figures = json.loads(read(FIGURES))
    if set(figures) != set(PLATES):
        raise ValueError("Unexpected figure set")
    for plate, record in figures.items():
        for ext in ("pdf", "png"):
            name = f"{plate}.{ext}"
            if record["files"][name] != files[f"figures/{name}"]:
                raise ValueError(f"Stale figure {name}")
        for name, checksum in record["sources"].items():
            if sources.get(name) != checksum:
                raise ValueError(f"Missing or stale figure input {name}")
    provenance = json.loads(read(PROVENANCE))
    tracked = {r["path"]: r["sha256"] for r in provenance["manifests"]}
    if tracked.get(FIGURES) != sources[FIGURES]:
        raise ValueError(
            "Stale figure provenance, rebuild tables with --refresh-provenance"
        )
    if tracked.get(RNA_RUNS) != sources[RNA_RUNS]:
        raise ValueError("Stale RNA run metadata in production provenance")
    for name in TABLE_ALIASES:
        table = name.split("_")[0]
        if files[f"{TABLES}/Table_{name}.csv"] != files[f"{TABLES}/Table_{table}.csv"]:
            raise ValueError(f"Stale table alias {name}")


def checksum_line(path):
    return f"{derived_tables.digest(path.read_bytes())}  {path.name}\n"


def verify(path):
    """Verify the companion checksum and each member without extracting any files."""
    expected = path.with_suffix(".zip.sha256").read_text(encoding="ascii")
    if checksum_line(path) != expected:
        raise ValueError("Release checksum mismatch")
    with ZipFile(path) as z:
        names = [f"{RELEASE}/{name}" for name in (*FILES, INDEX)]
        if z.namelist() != names or any(
            i.external_attr >> 16 != 0o100644 for i in z.infolist()
        ):
            raise ValueError("Unexpected release paths or permissions")

        def read(name):
            return z.read(f"{RELEASE}/{name}")

        files = {name: fingerprint(read(name)) for name in FILES}
        if json.loads(read(INDEX)) != manifest(files):
            raise ValueError("Release manifest mismatch")
        check_links(files, read)


def build(root, directory):
    """Stage and verify before replacing an existing local candidate."""
    root = root.resolve()
    for name in FILES:
        path = root / name
        if path.resolve() != path or not path.is_file():
            raise ValueError(f"Missing or linked release input {name}")
    inputs = json.loads((root / derived_tables.MANIFEST).read_bytes())
    derived_tables.verify(root, inputs)
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory) as temp:
        path = Path(temp) / f"{RELEASE}.zip"
        with ZipFile(path, "w") as z:
            # Fixed metadata and stored members make the ZIP independent of
            # filesystem timestamps, permissions and the local zlib version.
            files = {}
            for name in (*FILES, INDEX):
                if name == INDEX:
                    content = (json.dumps(manifest(files), indent=2) + "\n").encode()
                else:
                    content = (root / name).read_bytes()
                    files[name] = fingerprint(content)
                entry = ZipInfo(f"{RELEASE}/{name}")
                entry.create_system = 3
                entry.external_attr = 0o100644 << 16
                z.writestr(entry, content)
        checksum = path.with_suffix(".zip.sha256")
        checksum.write_bytes(checksum_line(path).encode("ascii"))
        verify(path)
        path.replace(directory / path.name)
        checksum.replace(directory / checksum.name)
    return directory / path.name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("build", "verify"))
    parser.add_argument("--output-dir", type=Path, default=ROOT / "releases")
    args = parser.parse_args()
    path = args.output_dir / f"{RELEASE}.zip"
    try:
        if args.command == "build":
            build(ROOT, args.output_dir)
        else:
            verify(path)
    except (OSError, ValueError, KeyError, BadZipFile) as exc:
        parser.error(str(exc))
    print(f"Verified {len(FILES)} files in {path}")
    print(checksum_line(path), end="")


if __name__ == "__main__":
    main()
