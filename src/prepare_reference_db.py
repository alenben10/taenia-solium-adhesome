"""Deduplicate a reference adhesin FASTA by header and summarize family counts.

Reproduces the reference library curation step described in the manuscript
(removing duplicate FASTA titles equivalent to ``unique_term`` on Linux and
enumerating unique protein counts across the 25 adhesin-related families,
corresponding to Table 2), while auditing sequence-level redundancy (identical
sequences with distinct headers and conflicting sequences sharing identical
headers) and recording SHA-256 checksums for full provenance.

Writes curated outputs to ``data/raw/`` by default.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.config import DEFAULT_MATCH_MODE, PROTEIN_FAMILIES, load_config
from src.families import FamilyMatcher, MatchMode


def compute_sha256(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute the lowercase hex SHA-256 digest of a file."""
    hasher = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            hasher.update(chunk)
    return hasher.hexdigest()


def _iter_fasta_records(fasta_path: Path) -> Iterator[tuple[str, str, list[str]]]:
    """Stream ``(header_stripped, raw_header_line, seq_lines)`` from a FASTA file."""
    header: str | None = None
    raw_header_line = ""
    seq_lines: list[str] = []

    with fasta_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, raw_header_line, seq_lines
                header = line[1:].strip()
                raw_header_line = line
                seq_lines = []
            elif header is not None:
                seq_lines.append(line)

    if header is not None:
        yield header, raw_header_line, seq_lines


def _seq_digest(seq_lines: Sequence[str]) -> bytes:
    """Hash a normalized uppercase, whitespace-stripped amino-acid sequence."""
    hasher = hashlib.sha256()
    for line in seq_lines:
        cleaned = "".join(line.split()).upper()
        if cleaned:
            hasher.update(cleaned.encode("ascii", errors="replace"))
    return hasher.digest()


def deduplicate_fasta_by_title_with_audit(
    input_fastas: Sequence[str | Path],
    output_fasta: str | Path,
    counts_csv: str | Path | None = None,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    manifest_json: str | Path | None = None,
) -> tuple[int, int, pd.DataFrame, dict[str, Any]]:
    """Stream FASTA files, deduplicate identical headers, audit sequence redundancy, and count families.

    Returns ``(total_records_read, unique_records_written, family_counts_df, audit_dict)``.
    """
    matcher = FamilyMatcher(families, match_mode=match_mode)
    counts: dict[str, int] = {family: 0 for family in families}
    header_to_seq_digest: dict[str, bytes] = {}
    seq_digest_counts: dict[bytes, int] = {}

    out_path = Path(output_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    total_read = 0
    unique_written = 0
    duplicate_headers_skipped = 0
    conflicting_sequences_identical_headers = 0
    unique_matching_any_family = 0

    with out_path.open("w", encoding="utf-8") as out_fh:
        needs_newline = False
        for fasta_path in input_fastas:
            for header, raw_header_line, seq_lines in _iter_fasta_records(Path(fasta_path)):
                total_read += 1
                digest = _seq_digest(seq_lines)
                prev_digest = header_to_seq_digest.get(header)
                if prev_digest is not None:
                    duplicate_headers_skipped += 1
                    if prev_digest != digest:
                        conflicting_sequences_identical_headers += 1
                    continue

                header_to_seq_digest[header] = digest
                seq_digest_counts[digest] = seq_digest_counts.get(digest, 0) + 1
                unique_written += 1

                if needs_newline:
                    out_fh.write("\n")
                out_fh.write(raw_header_line)
                needs_newline = not raw_header_line.endswith("\n")
                for sline in seq_lines:
                    out_fh.write(sline)
                    needs_newline = not sline.endswith("\n")

                matched_families = matcher.match(header)
                if matched_families:
                    unique_matching_any_family += 1
                    for family in matched_families:
                        counts[family] += 1

    rows = list(counts.items())
    df = pd.DataFrame(rows, columns=["Protein_Family", "DB_Unique_Proteins"])
    df = df.sort_values(
        by="DB_Unique_Proteins", ascending=False, kind="mergesort"
    ).reset_index(drop=True)

    if counts_csv is not None:
        csv_path = Path(counts_csv)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(csv_path, index=False)

    identical_seq_extra_records = sum(c - 1 for c in seq_digest_counts.values() if c > 1)
    identical_seq_groups = sum(1 for c in seq_digest_counts.values() if c > 1)

    audit: dict[str, Any] = {
        "total_records_read": total_read,
        "unique_headers_written": unique_written,
        "duplicate_headers_skipped": duplicate_headers_skipped,
        "conflicting_sequences_identical_headers": conflicting_sequences_identical_headers,
        "unique_sequences": len(seq_digest_counts),
        "identical_sequences_distinct_headers": identical_seq_extra_records,
        "identical_sequence_groups": identical_seq_groups,
        "unique_proteins_matching_any_family": unique_matching_any_family,
        "category_assignment_sum": int(sum(counts.values())),
    }

    if manifest_json is not None:
        manifest: dict[str, Any] = {
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "match_mode": match_mode,
            "inputs": [
                {
                    "path": str(Path(p)),
                    "size_bytes": Path(p).stat().st_size,
                    "sha256": compute_sha256(p),
                }
                for p in input_fastas
            ],
            "output_fasta": {
                "path": str(out_path),
                "size_bytes": out_path.stat().st_size,
                "sha256": compute_sha256(out_path),
            },
            "counts_csv": (
                {
                    "path": str(Path(counts_csv)),
                    "size_bytes": Path(counts_csv).stat().st_size,
                    "sha256": compute_sha256(counts_csv),
                }
                if counts_csv is not None
                else None
            ),
            "redundancy_audit": audit,
        }
        mpath = Path(manifest_json)
        mpath.parent.mkdir(parents=True, exist_ok=True)
        mpath.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    return total_read, unique_written, df, audit


def deduplicate_fasta_by_title(
    input_fastas: Sequence[str | Path],
    output_fasta: str | Path,
    counts_csv: str | Path | None = None,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    manifest_json: str | Path | None = None,
) -> tuple[int, int, pd.DataFrame]:
    """Stream one or more FASTA files, remove identical headers, and count families.

    Returns ``(total_records_read, unique_records_written, family_counts_df)``.
    """
    total_read, unique_written, df, _audit = deduplicate_fasta_by_title_with_audit(
        input_fastas=input_fastas,
        output_fasta=output_fasta,
        counts_csv=counts_csv,
        families=families,
        match_mode=match_mode,
        manifest_json=manifest_json,
    )
    return total_read, unique_written, df


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Deduplicate reference adhesin FASTA files by header title, audit "
            "sequence-level redundancy, and generate per-family reference counts (Table 2)."
        )
    )
    parser.add_argument(
        "-i",
        "--inputs",
        nargs="+",
        required=True,
        help="One or more input UniProtKB protein FASTA files.",
    )
    parser.add_argument(
        "-o",
        "--output-fasta",
        default="data/raw/adhesin_reference_unique.fasta",
        help="Output deduplicated FASTA path (default: data/raw/adhesin_reference_unique.fasta).",
    )
    parser.add_argument(
        "--counts-csv",
        default="data/raw/reference_library_table2.csv",
        help="Output per-family counts CSV path (default: data/raw/reference_library_table2.csv).",
    )
    parser.add_argument(
        "--manifest-json",
        default=None,
        help="Optional JSON provenance manifest path (records SHA-256 checksums and sequence redundancy audit).",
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

    total_read, unique_written, df, audit = deduplicate_fasta_by_title_with_audit(
        input_fastas=args.inputs,
        output_fasta=args.output_fasta,
        counts_csv=args.counts_csv,
        families=cfg.protein_families,
        match_mode=args.match_mode or cfg.default_match_mode,  # type: ignore[arg-type]
        manifest_json=args.manifest_json,
    )

    print(
        f"\nRead {total_read} FASTA records -> wrote {unique_written} unique records to {args.output_fasta}"
    )
    print(
        "Redundancy audit: "
        f"unique_sequences={audit['unique_sequences']}, "
        f"identical_seq_distinct_headers={audit['identical_sequences_distinct_headers']}, "
        f"conflicting_seq_identical_headers={audit['conflicting_sequences_identical_headers']}"
    )
    print()
    print(df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
