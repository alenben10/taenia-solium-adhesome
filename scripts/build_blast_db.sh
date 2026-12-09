#!/usr/bin/env bash
# Build an NCBI protein BLAST database from a reference adhesin FASTA file.
set -euo pipefail

INPUT_FASTA=""
OUTPUT_PREFIX="data/raw/blast_db/adhesin_db"

usage() {
  cat <<'EOF'
Usage: scripts/build_blast_db.sh -i <input_fasta> [-o <output_prefix>]

Build a protein BLAST database using makeblastdb (-dbtype prot).

Options:
  -i, --input <fasta>           Input protein FASTA file (required)
  -o, --output <prefix>         Output BLAST DB prefix (default: data/raw/blast_db/adhesin_db)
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

echo "[build_blast_db] Building protein BLAST database:"
echo "  Input FASTA   : ${INPUT_FASTA}"
echo "  Output prefix : ${OUTPUT_PREFIX}"

makeblastdb \
  -in "${INPUT_FASTA}" \
  -dbtype prot \
  -out "${OUTPUT_PREFIX}"

echo "[build_blast_db] Database successfully created at ${OUTPUT_PREFIX}.*"
