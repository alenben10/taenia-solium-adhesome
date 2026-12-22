"""Extract raw BLAST/MMseqs2 hit/HSP counts and optional reference DB protein counts.

Streams a BLAST XML (``-outfmt 5``) or MMseqs2 TSV file in a single pass and
writes raw per-family metrics CSVs (``raw_hit_ids.csv``, ``raw_hsps.csv``,
``raw_unique_totals.json``, and optionally ``db_protein_counts.csv``) for
downstream normalization and summary tables, separating multilabel family
assignments from exact deduplicated observation totals.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.blast_parser import extract_canonical_accession, iter_blast_hits
from src.config import DEFAULT_MATCH_MODE, PROTEIN_FAMILIES, load_config
from src.families import FamilyMatcher, MatchMode, count_database_proteins_by_family


def _count_unique_db_proteins_matching_any_family(
    fasta_path: str | Path,
    protein_families: Sequence[str],
    match_mode: MatchMode,
) -> int:
    matcher = FamilyMatcher(protein_families, match_mode=match_mode)
    seen_headers: set[str] = set()
    unique_matched = 0
    with Path(fasta_path).open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            if header in seen_headers:
                continue
            seen_headers.add(header)
            if matcher.match(header):
                unique_matched += 1
    return unique_matched


def extract_raw_metrics(
    xml_path: str | Path,
    output_dir: str | Path,
    db_fasta: str | Path | None = None,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
) -> dict[str, Path]:
    """Stream BLAST/MMseqs2 hits once to export raw Hit IDs, raw HSPs, unique totals, and optional DB counts."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    matcher = FamilyMatcher(families, match_mode=match_mode)
    hit_id_counts: dict[str, int] = {family: 0 for family in families}
    hsp_counts: dict[str, int] = {family: 0 for family in families}
    unique_accessions_by_family: dict[str, set[str]] = {family: set() for family in families}

    unique_total_hits = 0
    unique_total_hsps = 0
    all_unique_accessions: set[str] = set()

    for hit in iter_blast_hits(xml_path):
        matched_families = matcher.match(hit.hit_def)
        if not matched_families:
            continue
        num_hsps = len(hit.hsps)
        canonical_acc = extract_canonical_accession(hit.hit_id)

        unique_total_hits += 1
        unique_total_hsps += num_hsps
        if canonical_acc:
            all_unique_accessions.add(canonical_acc)

        for family in matched_families:
            hit_id_counts[family] += 1
            hsp_counts[family] += num_hsps
            if canonical_acc:
                unique_accessions_by_family[family].add(canonical_acc)

    hit_ids_df = pd.DataFrame(
        [
            (family, hit_id_counts[family], len(unique_accessions_by_family[family]))
            for family in families
        ],
        columns=["Protein_Family", "Hit_IDs", "Unique_Target_Accessions"],
    )
    hsps_df = pd.DataFrame(
        list(hsp_counts.items()),
        columns=["Protein_Family", "Hit_HSPs"],
    )

    hit_ids_path = out_dir / "raw_hit_ids.csv"
    hsps_path = out_dir / "raw_hsps.csv"
    hit_ids_df.to_csv(hit_ids_path, index=False)
    hsps_df.to_csv(hsps_path, index=False)

    unique_totals: dict[str, Any] = {
        "Total_BLAST_Hits": unique_total_hits,
        "Unique_Target_Accessions": len(all_unique_accessions),
        "Total_HSPs": unique_total_hsps,
        "Category_Assignment_Sum_Hits": int(sum(hit_id_counts.values())),
        "Category_Assignment_Sum_HSPs": int(sum(hsp_counts.values())),
    }

    written: dict[str, Path] = {
        "raw_hit_ids": hit_ids_path,
        "raw_hsps": hsps_path,
    }

    if db_fasta is not None:
        db_counts = count_database_proteins_by_family(
            db_fasta,
            protein_families=families,
            match_mode=match_mode,
        )
        db_df = pd.DataFrame(
            list(db_counts.items()),
            columns=["Protein_Family", "DB_Unique_Proteins"],
        )
        db_counts_path = out_dir / "db_protein_counts.csv"
        db_df.to_csv(db_counts_path, index=False)
        written["db_protein_counts"] = db_counts_path
        unique_totals["DB_Unique_Proteins"] = _count_unique_db_proteins_matching_any_family(
            db_fasta, families, match_mode
        )

    unique_totals_path = out_dir / "raw_unique_totals.json"
    unique_totals_path.write_text(json.dumps(unique_totals, indent=2) + "\n", encoding="utf-8")
    written["raw_unique_totals"] = unique_totals_path

    return written


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Extract raw per-family BLAST/MMseqs2 Hit IDs, HSP counts, unique totals, and optional DB protein counts."
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input BLAST XML (-outfmt 5) or MMseqs2 TSV file.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/raw/metrics",
        help="Output directory for raw metric CSVs (default: data/raw/metrics).",
    )
    parser.add_argument(
        "--db-fasta",
        default=None,
        help="Optional reference protein FASTA file for DB unique protein counts.",
    )
    parser.add_argument(
        "--match-mode",
        choices=("word", "word_plural", "substring"),
        default=None,
        help=f"Protein family matching mode (default: {DEFAULT_MATCH_MODE}).",
    )
    parser.add_argument(
        "--config",
        default=None,
        help="Optional path to pipeline JSON configuration file.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    cfg = load_config(args.config)
    written = extract_raw_metrics(
        xml_path=args.input,
        output_dir=args.output_dir,
        db_fasta=args.db_fasta,
        families=cfg.protein_families,
        match_mode=args.match_mode or cfg.default_match_mode,  # type: ignore[arg-type]
    )
    for label, path in written.items():
        print(f"Saved {label}: {path}")


if __name__ == "__main__":
    main()
