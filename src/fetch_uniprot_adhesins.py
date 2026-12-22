"""Build the curated UniProtKB adhesin reference FASTA library reproducibly.

Supports two reproducible construction workflows:
1. ``--mode filter-local``: stream-filter one or more local UniProtKB FASTA
   archives (``.fasta`` or ``.fasta.gz``, e.g., archived Swiss-Prot ``2024_05``
   and TrEMBL ``2024_03``) in constant memory using ``FamilyMatcher``.
2. ``--mode rest``: stream matching sequences directly from the UniProtKB REST
   API (``https://rest.uniprot.org/uniprotkb/stream``) using the canonical
   protein-name keywords (with corrected ``Pleckstrin`` / ``Catulin`` spelling)
   and Pfam entries (``PF00041``, ``PF05720``, ``PF07675``).

Optionally excludes self-taxon entries (e.g., ``--exclude-taxid 6204`` for
*Taenia solium*) BEFORE CD-HIT clustering (writing an audit log of excluded
records), runs ``cd-hit`` (``-c 0.90 -n 5 -aS 0.80``), and performs title
deduplication with sequence-level redundancy auditing and SHA-256 checksums in
the JSON provenance manifest.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import IO, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.blast_parser import extract_canonical_accession
from src.config import DEFAULT_MATCH_MODE, PROTEIN_FAMILIES, load_config
from src.families import FAMILY_ALIASES, FamilyMatcher, MatchMode
from src.prepare_reference_db import (
    compute_sha256,
    deduplicate_fasta_by_title_with_audit,
)

UNIPROT_STREAM_URL = "https://rest.uniprot.org/uniprotkb/stream"

DEFAULT_PFAM_ACCESSIONS: tuple[str, ...] = (
    "PF00041",
    "PF05720",
    "PF07675",
)


def build_uniprot_query(
    families: Sequence[str] = PROTEIN_FAMILIES,
    pfam_accessions: Sequence[str] = DEFAULT_PFAM_ACCESSIONS,
    reviewed_only: bool = False,
    exclude_taxid: int | str | None = None,
) -> str:
    """Construct a reproducible UniProtKB boolean search query string."""
    clauses: list[str] = []
    seen: set[str] = set()

    for fam in families:
        candidates = [fam]
        for alias in FAMILY_ALIASES.get(fam.lower(), ()):
            candidates.append(alias)
        for term in candidates:
            norm = term.strip().lower()
            if norm and norm not in seen:
                seen.add(norm)
                clauses.append(f'protein_name:"{term}"')

    for pfam in pfam_accessions:
        acc = pfam.strip().upper()
        if acc and acc not in seen:
            seen.add(acc)
            clauses.append(f"xref:pfam-{acc}")

    query = "(" + " OR ".join(clauses) + ")"
    if reviewed_only:
        query = f"({query}) AND (reviewed:true)"
    if exclude_taxid is not None and str(exclude_taxid).strip():
        taxid_str = str(exclude_taxid).strip()
        query = f"({query}) AND NOT (organism_id:{taxid_str})"
    return query


def _open_text_maybe_gzip(path: Path) -> IO[str]:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def filter_local_uniprot_fastas(
    input_fastas: Sequence[str | Path],
    output_fasta: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
) -> tuple[int, int]:
    """Stream-filter local UniProtKB FASTA/FASTA.GZ files for matching families.

    Returns ``(records_scanned, records_retained)``.
    """
    matcher = FamilyMatcher(families, match_mode=match_mode)
    out_path = Path(output_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    scanned = 0
    retained = 0
    with out_path.open("w", encoding="utf-8") as out_fh:
        needs_newline = False
        for src_path in input_fastas:
            keep = False
            with _open_text_maybe_gzip(Path(src_path)) as in_fh:
                for line in in_fh:
                    if line.startswith(">"):
                        scanned += 1
                        header = line[1:].strip()
                        keep = bool(matcher.match(header))
                        if keep:
                            retained += 1
                            if needs_newline:
                                out_fh.write("\n")
                            out_fh.write(line)
                            needs_newline = not line.endswith("\n")
                    elif keep:
                        out_fh.write(line)
                        needs_newline = not line.endswith("\n")

    return scanned, retained


def filter_out_taxid(
    input_fasta: str | Path,
    output_fasta: str | Path,
    exclude_taxid: int | str,
    audit_tsv: str | Path | None = None,
) -> tuple[int, int]:
    """Remove FASTA records annotated with ``OX=<exclude_taxid>`` prior to clustering.

    Writes an optional TSV audit log (``Accession``, ``TaxID``, ``Header``) of
    every excluded record. Returns ``(records_retained, records_excluded)``.
    """
    taxid_str = str(exclude_taxid).strip()
    if not taxid_str:
        raise ValueError("exclude_taxid must be a non-empty NCBI taxonomy ID.")
    taxid_pattern = re.compile(rf"\bOX={re.escape(taxid_str)}\b")

    out_path = Path(output_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    audit_fh: IO[str] | None = None
    if audit_tsv is not None:
        audit_path = Path(audit_tsv)
        audit_path.parent.mkdir(parents=True, exist_ok=True)
        audit_fh = audit_path.open("w", encoding="utf-8")
        audit_fh.write("Accession\tTaxID\tHeader\n")

    retained = 0
    excluded = 0
    try:
        with _open_text_maybe_gzip(Path(input_fasta)) as in_fh, out_path.open(
            "w", encoding="utf-8"
        ) as out_fh:
            keep = False
            needs_newline = False
            for line in in_fh:
                if line.startswith(">"):
                    header = line[1:].strip()
                    if taxid_pattern.search(header):
                        keep = False
                        excluded += 1
                        if audit_fh is not None:
                            first_tok = header.split(None, 1)[0] if header else ""
                            acc = extract_canonical_accession(first_tok)
                            clean_header = header.replace("\t", " ")
                            audit_fh.write(f"{acc}\t{taxid_str}\t{clean_header}\n")
                    else:
                        keep = True
                        retained += 1
                        if needs_newline:
                            out_fh.write("\n")
                        out_fh.write(line)
                        needs_newline = not line.endswith("\n")
                elif keep:
                    out_fh.write(line)
                    needs_newline = not line.endswith("\n")
    finally:
        if audit_fh is not None:
            audit_fh.close()

    return retained, excluded


def stream_uniprot_rest_fasta(
    query: str,
    output_fasta: str | Path,
    timeout_seconds: int = 120,
) -> int:
    """Download matching sequences from the UniProtKB REST stream endpoint."""
    params = urllib.parse.urlencode({"format": "fasta", "query": query})
    url = f"{UNIPROT_STREAM_URL}?{params}"
    out_path = Path(output_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    record_count = 0
    at_line_start = True
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "taenia-solium-adhesome/2.0 (reproducible-research)"},
    )
    with urllib.request.urlopen(req, timeout=timeout_seconds) as resp, out_path.open(
        "wb"
    ) as out_fh:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            if at_line_start and chunk.startswith(b">"):
                record_count += 1
            record_count += chunk.count(b"\n>")
            at_line_start = chunk.endswith(b"\n")
            out_fh.write(chunk)
    return record_count


def run_cdhit_cluster(
    input_fasta: str | Path,
    output_fasta: str | Path,
    identity: float = 0.90,
    word_size: int = 5,
    threads: int = 8,
    memory_mb: int = 0,
    coverage_short: float = 0.80,
) -> Path:
    """Cluster protein sequences using CD-HIT."""
    cdhit_bin = shutil.which("cd-hit")
    if cdhit_bin is None:
        raise FileNotFoundError(
            "cd-hit not found in PATH. Install via Bioconda (`conda install -c bioconda cd-hit`)."
        )
    if not (0.0 < coverage_short <= 1.0):
        raise ValueError(f"coverage_short (-aS) must be in (0, 1], got {coverage_short}.")
    out_path = Path(output_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        cdhit_bin,
        "-i",
        str(input_fasta),
        "-o",
        str(out_path),
        "-c",
        str(identity),
        "-n",
        str(word_size),
        "-aS",
        str(coverage_short),
        "-T",
        str(threads),
        "-M",
        str(memory_mb),
    ]
    subprocess.run(cmd, check=True)
    return out_path


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Build the curated UniProtKB adhesin reference library (local archive filter or REST API)."
    )
    parser.add_argument(
        "--mode",
        choices=("filter-local", "rest", "print-query"),
        default="print-query",
        help="Execution mode: 'filter-local' (offline FASTA/FASTA.GZ), 'rest' (UniProtKB API), or 'print-query'.",
    )
    parser.add_argument(
        "-i",
        "--inputs",
        nargs="+",
        default=None,
        help="Input local UniProtKB FASTA/FASTA.GZ files (required for --mode filter-local).",
    )
    parser.add_argument(
        "-o",
        "--output-fasta",
        default="data/raw/adhesin_reference_unique.fasta",
        help="Final deduplicated reference FASTA output path.",
    )
    parser.add_argument(
        "--counts-csv",
        default="data/raw/reference_library_table2.csv",
        help="Output Table 2 per-family counts CSV path.",
    )
    parser.add_argument(
        "--manifest-json",
        default="data/raw/reference_library_manifest.json",
        help="Output JSON provenance manifest path.",
    )
    parser.add_argument(
        "--reviewed-only",
        action="store_true",
        help="For --mode rest / print-query: restrict query to Swiss-Prot reviewed entries.",
    )
    parser.add_argument(
        "--exclude-taxid",
        default=None,
        help=(
            "Optional NCBI taxonomy ID to exclude before CD-HIT clustering "
            "(e.g., 6204 to exclude Taenia solium self-matches). Writes an audit TSV."
        ),
    )
    parser.add_argument(
        "--excluded-taxid-log",
        default=None,
        help="Optional audit TSV path for excluded taxonomy ID records (default: <output_dir>/excluded_taxid_records.tsv).",
    )
    parser.add_argument(
        "--run-cdhit",
        action="store_true",
        help="Run CD-HIT (-c 0.90 -n 5 -aS 0.80) prior to header deduplication.",
    )
    parser.add_argument(
        "--cdhit-identity",
        type=float,
        default=0.90,
        help="CD-HIT sequence identity threshold (default: 0.90).",
    )
    parser.add_argument(
        "--cdhit-as",
        type=float,
        default=0.80,
        help="CD-HIT alignment coverage for the shorter sequence (-aS, default: 0.80).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=8,
        help="CPU threads for CD-HIT (default: 8).",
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
    parser = build_parser()
    args = parser.parse_args(argv)
    cfg = load_config(args.config)
    match_mode = args.match_mode or cfg.default_match_mode

    query = build_uniprot_query(
        families=cfg.protein_families,
        pfam_accessions=DEFAULT_PFAM_ACCESSIONS,
        reviewed_only=args.reviewed_only,
        exclude_taxid=args.exclude_taxid,
    )

    if args.mode == "print-query":
        print(query)
        return

    out_fasta = Path(args.output_fasta)
    raw_stage = out_fasta.with_suffix(".filtered_raw.fasta")

    if args.mode == "filter-local":
        if not args.inputs:
            parser.error("--mode filter-local requires --inputs <fasta ...>.")
        scanned, retained = filter_local_uniprot_fastas(
            args.inputs,
            raw_stage,
            families=cfg.protein_families,
            match_mode=match_mode,  # type: ignore[arg-type]
        )
        print(f"[fetch_uniprot_adhesins] Scanned {scanned} records -> retained {retained}.")
        source_meta: dict[str, object] = {
            "mode": "filter-local",
            "inputs": [
                {
                    "path": str(Path(p)),
                    "size_bytes": Path(p).stat().st_size,
                    "sha256": compute_sha256(p),
                }
                for p in args.inputs
            ],
            "records_scanned": scanned,
            "records_retained_pre_cluster": retained,
        }
    else:
        downloaded = stream_uniprot_rest_fasta(query, raw_stage)
        print(f"[fetch_uniprot_adhesins] Streamed {downloaded} records from UniProtKB REST API.")
        source_meta = {
            "mode": "rest",
            "endpoint": UNIPROT_STREAM_URL,
            "reviewed_only": bool(args.reviewed_only),
            "query": query,
            "records_streamed_pre_cluster": downloaded,
        }

    pre_cluster_stage = raw_stage
    taxid_meta: dict[str, object] | None = None
    if args.exclude_taxid is not None and str(args.exclude_taxid).strip():
        taxid_filtered_stage = out_fasta.with_suffix(".taxid_filtered.fasta")
        audit_tsv = (
            Path(args.excluded_taxid_log)
            if args.excluded_taxid_log
            else out_fasta.parent / "excluded_taxid_records.tsv"
        )
        kept_taxid, excluded_taxid = filter_out_taxid(
            input_fasta=raw_stage,
            output_fasta=taxid_filtered_stage,
            exclude_taxid=args.exclude_taxid,
            audit_tsv=audit_tsv,
        )
        print(
            f"[fetch_uniprot_adhesins] Excluded {excluded_taxid} OX={args.exclude_taxid} "
            f"records (retained {kept_taxid}); audit log -> {audit_tsv}"
        )
        pre_cluster_stage = taxid_filtered_stage
        taxid_meta = {
            "excluded_taxid": str(args.exclude_taxid).strip(),
            "records_retained": kept_taxid,
            "records_excluded": excluded_taxid,
            "audit_tsv": str(audit_tsv),
            "audit_tsv_sha256": compute_sha256(audit_tsv),
        }

    dedup_input = pre_cluster_stage
    if args.run_cdhit:
        clustered_stage = out_fasta.with_suffix(".cdhit.fasta")
        dedup_input = run_cdhit_cluster(
            pre_cluster_stage,
            clustered_stage,
            identity=args.cdhit_identity,
            threads=args.threads,
            coverage_short=args.cdhit_as,
        )

    total_read, unique_written, df, audit = deduplicate_fasta_by_title_with_audit(
        input_fastas=[dedup_input],
        output_fasta=out_fasta,
        counts_csv=args.counts_csv,
        families=cfg.protein_families,
        match_mode=match_mode,  # type: ignore[arg-type]
    )

    counts_csv_path = Path(args.counts_csv)
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "match_mode": match_mode,
        "taxid_exclusion": taxid_meta,
        "cdhit_applied": bool(args.run_cdhit),
        "cdhit_identity": args.cdhit_identity if args.run_cdhit else None,
        "cdhit_as": args.cdhit_as if args.run_cdhit else None,
        "source": source_meta,
        "dedup_records_read": total_read,
        "dedup_unique_written": unique_written,
        "redundancy_audit": audit,
        "output_fasta": str(out_fasta),
        "output_fasta_size_bytes": out_fasta.stat().st_size,
        "output_fasta_sha256": compute_sha256(out_fasta),
        "counts_csv": str(counts_csv_path),
        "counts_csv_size_bytes": counts_csv_path.stat().st_size,
        "counts_csv_sha256": compute_sha256(counts_csv_path),
    }
    manifest_path = Path(args.manifest_json)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print(f"[fetch_uniprot_adhesins] Final unique records: {unique_written} -> {out_fasta}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
