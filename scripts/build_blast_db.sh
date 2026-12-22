#!/usr/bin/env bash
# Build an NCBI protein BLAST database from a reference adhesin FASTA file.
set -euo pipefail

INPUT_FASTA=""
OUTPUT_PREFIX="data/raw/blast_db/adhesin_db"
PARSE_SEQIDS=1

usage() {
  cat <<'EOF'
Usage: scripts/build_blast_db.sh -i <input_fasta> [-o <output_prefix>] [OPTIONS]

Build a protein BLAST database using makeblastdb (-dbtype prot -parse_seqids by
default) and write a JSON provenance manifest (<output_prefix>.manifest.json).

Options:
  -i, --input <fasta>           Input protein FASTA file (required)
  -o, --output <prefix>         Output BLAST DB prefix (default: data/raw/blast_db/adhesin_db)
  --no-parse-seqids             Omit -parse_seqids when building the BLAST database
                                (fallback for FASTAs with non-standard/duplicate seqids)
  -h, --help                    Show this help message and exit

Example:
  scripts/build_blast_db.sh -i data/demo/reference_adhesins_demo.fasta -o data/raw/blast_db/adhesin_demo_db
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--input)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      INPUT_FASTA="$2"
      shift 2
      ;;
    -o|--output)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an output prefix." >&2; exit 1; }
      OUTPUT_PREFIX="$2"
      shift 2
      ;;
    --no-parse-seqids)
      PARSE_SEQIDS=0
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Error: Unknown option '$1'." >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ -z "${INPUT_FASTA}" ]]; then
  echo "Error: Input FASTA (-i) is required." >&2
  usage >&2
  exit 1
fi

if [[ ! -f "${INPUT_FASTA}" ]]; then
  echo "Error: Input FASTA file not found: ${INPUT_FASTA}" >&2
  exit 1
fi

if ! command -v makeblastdb >/dev/null 2>&1; then
  echo "Error: 'makeblastdb' not found in PATH. Install NCBI BLAST+ (see scripts/setup_env.sh)." >&2
  exit 1
fi

OUTPUT_DIR="$(dirname "${OUTPUT_PREFIX}")"
mkdir -p "${OUTPUT_DIR}"

CMD=(
  makeblastdb
  -in "${INPUT_FASTA}"
  -dbtype prot
  -out "${OUTPUT_PREFIX}"
)

if [[ "${PARSE_SEQIDS}" -eq 1 ]]; then
  CMD+=(-parse_seqids)
fi

echo "[build_blast_db] Building protein BLAST database:"
echo "  Input FASTA   : ${INPUT_FASTA}"
echo "  Output prefix : ${OUTPUT_PREFIX}"
echo "  Parse seqids  : ${PARSE_SEQIDS}"

"${CMD[@]}"

TOOL_VERSION="$(makeblastdb -version 2>/dev/null | head -n 1 || echo "unknown")"
MANIFEST_PATH="${OUTPUT_PREFIX}.manifest.json"

if command -v python3 >/dev/null 2>&1; then
  MANIFEST_PATH="${MANIFEST_PATH}" \
  TOOL_VERSION="${TOOL_VERSION}" \
  INPUT_FASTA="${INPUT_FASTA}" \
  OUTPUT_PREFIX="${OUTPUT_PREFIX}" \
  PARSE_SEQIDS="${PARSE_SEQIDS}" \
  python3 - "${CMD[@]}" <<'PY'
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

input_path = Path(os.environ["INPUT_FASTA"])
manifest = {
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "tool": "makeblastdb",
    "tool_version": os.environ["TOOL_VERSION"],
    "input_fasta": str(input_path),
    "input_size_bytes": input_path.stat().st_size if input_path.exists() else None,
    "output_prefix": os.environ["OUTPUT_PREFIX"],
    "dbtype": "prot",
    "parse_seqids": os.environ["PARSE_SEQIDS"] == "1",
    "command": sys.argv[1:],
}
Path(os.environ["MANIFEST_PATH"]).write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
PY
fi

echo "[build_blast_db] Database successfully created at ${OUTPUT_PREFIX}.* (manifest: ${MANIFEST_PATH})"
