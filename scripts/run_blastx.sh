#!/usr/bin/env bash
# Run NCBI BLASTX against a protein BLAST database and output XML (-outfmt 5).
set -euo pipefail

QUERY_FASTA=""
DB_PREFIX=""
OUTPUT_XML=""
THREADS="7"
EVALUE=""

usage() {
  cat <<'EOF'
Usage: scripts/run_blastx.sh -q <query_fasta> -d <db_prefix> [OPTIONS]

Run BLASTX search of nucleotide genome scaffolds or transcripts against the
adhesin protein BLAST database in XML format (-outfmt 5).

Options:
  -q, --query <fasta>           Query nucleotide FASTA file (required)
  -d, --db <prefix>             Protein BLAST database prefix (required)
  -o, --output <xml>            Output XML path (default: data/raw/blast_xml/<query_stem>_blastx.xml)
  -t, --threads <int>           Number of CPU threads (default: 7)
  -e, --evalue <float>          Optional E-value cutoff (omitted by default to match raw paper runs)
  -h, --help                    Show this help message and exit

Example:
  scripts/run_blastx.sh \
    -q taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa \
    -d data/raw/blast_db/adhesin_db \
    -o data/raw/blast_xml/transcriptome_CDS_blastx.xml \
    -t 7
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -q|--query)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      QUERY_FASTA="$2"
      shift 2
      ;;
    -d|--db)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a database prefix." >&2; exit 1; }
      DB_PREFIX="$2"
      shift 2
      ;;
    -o|--output)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an output XML path." >&2; exit 1; }
      OUTPUT_XML="$2"
      shift 2
      ;;
    -t|--threads)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a positive integer." >&2; exit 1; }
      THREADS="$2"
      shift 2
      ;;
    -e|--evalue)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an E-value threshold." >&2; exit 1; }
      EVALUE="$2"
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

if [[ -z "${QUERY_FASTA}" || -z "${DB_PREFIX}" ]]; then
  echo "Error: Both -q <query_fasta> and -d <db_prefix> are required." >&2
  usage >&2
  exit 1
fi

if [[ ! -f "${QUERY_FASTA}" ]]; then
  echo "Error: Query FASTA file not found: ${QUERY_FASTA}" >&2
  exit 1
fi

if ! [[ "${THREADS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: Thread count (-t) must be a positive integer, got '${THREADS}'." >&2
  exit 1
fi

if ! command -v blastx >/dev/null 2>&1; then
  echo "Error: 'blastx' not found in PATH. Install NCBI BLAST+ (see scripts/setup_env.sh)." >&2
  exit 1
fi

if [[ -z "${OUTPUT_XML}" ]]; then
  QUERY_BASENAME="$(basename "${QUERY_FASTA}")"
  QUERY_STEM="${QUERY_BASENAME%.*}"
  OUTPUT_XML="data/raw/blast_xml/${QUERY_STEM}_blastx.xml"
fi

OUTPUT_DIR="$(dirname "${OUTPUT_XML}")"
mkdir -p "${OUTPUT_DIR}"

CMD=(
  blastx
  -query "${QUERY_FASTA}"
  -db "${DB_PREFIX}"
  -out "${OUTPUT_XML}"
  -outfmt 5
  -num_threads "${THREADS}"
)

if [[ -n "${EVALUE}" ]]; then
  CMD+=(-evalue "${EVALUE}")
fi

echo "[run_blastx] Running BLASTX search:"
echo "  Query FASTA : ${QUERY_FASTA}"
echo "  BLAST DB    : ${DB_PREFIX}"
echo "  Output XML  : ${OUTPUT_XML}"
echo "  Threads     : ${THREADS}"
if [[ -n "${EVALUE}" ]]; then
  echo "  E-value     : ${EVALUE}"
fi

"${CMD[@]}"

echo "[run_blastx] Completed BLASTX search -> ${OUTPUT_XML}"
