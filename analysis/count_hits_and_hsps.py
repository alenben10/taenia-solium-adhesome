"""Count total BLAST/MMseqs2 Hit IDs, unique target accessions, and total HSPs per family.

Refactors the original ``total_Hit_IDs.py`` and ``total_Hsps.py`` scripts into
a single streaming pass over BLAST XML (``-outfmt 5``) or MMseqs2 TSV output,
separating multilabel per-family assignments from exact deduplicated overall
totals.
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
from src.families import FamilyMatcher, MatchMode


def count_hits_and_hsps_with_totals(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Stream hits once and return per-family DataFrames plus exact deduplicated overall totals."""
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
    total_hsps_df = pd.DataFrame(
        list(hsp_counts.items()),
        columns=["Protein_Family", "Hit_HSPs"],
    )
    unique_totals: dict[str, Any] = {
        "Total_BLAST_Hits": unique_total_hits,
        "Unique_Target_Accessions": len(all_unique_accessions),
        "Total_HSPs": unique_total_hsps,
        "Category_Assignment_Sum_Hits": int(sum(hit_id_counts.values())),
        "Category_Assignment_Sum_HSPs": int(sum(hsp_counts.values())),
    }
    return hit_ids_df, total_hsps_df, unique_totals


def count_hits_and_hsps(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Stream BLAST XML / MMseqs2 TSV once and count Hit IDs and total HSPs per family."""
    hit_ids_df, total_hsps_df, _unique_totals = count_hits_and_hsps_with_totals(
        xml_path=xml_path,
        families=families,
        match_mode=match_mode,
    )
    return hit_ids_df, total_hsps_df


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Count total BLAST/MMseqs2 Hit IDs, unique target accessions, and total HSPs per protein family."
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
        default="data/analysis",
        help="Output directory for hit_ids.csv, total_hsps.csv, and unique_totals.json (default: data/analysis).",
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

    hit_ids_df, total_hsps_df, unique_totals = count_hits_and_hsps_with_totals(
        xml_path=args.input,
        families=cfg.protein_families,
        match_mode=args.match_mode or cfg.default_match_mode,  # type: ignore[arg-type]
    )

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    hit_ids_df.to_csv(out_dir / "hit_ids.csv", index=False)
    total_hsps_df.to_csv(out_dir / "total_hsps.csv", index=False)
    (out_dir / "unique_totals.json").write_text(
        json.dumps(unique_totals, indent=2) + "\n", encoding="utf-8"
    )

    print()
    print(hit_ids_df.to_string(index=False))
    print()
    print(total_hsps_df.to_string(index=False))
    print()
    print(f"Exact deduplicated totals: {json.dumps(unique_totals)}")
    print()


if __name__ == "__main__":
    main()
