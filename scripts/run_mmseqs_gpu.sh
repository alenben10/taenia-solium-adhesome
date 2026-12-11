#!/usr/bin/env bash
# Run translated MMseqs2-GPU search (BLASTX equivalent, --search-type 2) against a protein DB
# and export 15-column headered TSV compatible with src/blast_parser.py.
set -euo pipefail

QUERY_FASTA=""
DB_PREFIX=""
OUTPUT_TSV=""
THREADS="8"
EVALUE="0.001"
SENSITIVITY=""
MAX_SEQS="300"
GPU="1"
TRANSLATION_MODE="0"
TMP_DIR=""
KEEP_TMP=0

FORMAT_OUTPUT="query,target,nident,alnlen,evalue,qstart,qend,tstart,tend,bits,qlen,tlen,qheader,theader,taln"

usage() {
  cat <<'EOF'
Usage: scripts/run_mmseqs_gpu.sh -q <query_fasta> -d <db_prefix> [OPTIONS]

Run translated nucleotide-vs-protein MMseqs2 search (--search-type 2, BLASTX
equivalent) accelerated on GPU (--gpu 1 by default) and convert alignments to
a 15-column headered TSV (--format-mode 4) accepted directly by the adhesome
analysis pipeline.

Options:
  -q, --query <fasta>           Query nucleotide FASTA file (required)
  -d, --db <prefix>             Protein MMseqs2 database prefix (required; must be padded
                                via scripts/build_mmseqs_db.sh when --gpu 1)
  -o, --output <tsv>            Output TSV path (default: data/raw/mmseqs_tsv/<query_stem>_mmseqs.tsv)
  -t, --threads <int>           Number of CPU threads (default: 8)
  -e, --evalue <float>          E-value cutoff (default: 0.001)
  -s, --sensitivity <float>     Optional sensitivity parameter (controls k-mer prefilter in CPU
                                mode --gpu 0; in GPU mode --gpu 1, MMseqs2 uses exhaustive GPU
                                gapless prefiltering via ungappedprefilter)
  --max-seqs <int>              Max prefilter results per query/ORF (default: 300)
  --gpu <0|1>                   Enable CUDA GPU acceleration (default: 1)
  --translation-mode <0|1>      Query translation mode: 0 = ORFs, 1 = full 6-frame (default: 0)
  --tmp-dir <dir>               Temporary working directory (default: sibling directory next to
                                output file so scratch stays on the data drive, not /tmp)
  --keep-tmp                    Retain temporary working directory after completion
  -h, --help                    Show this help message and exit

Environment:
  MMSEQS_BIN                    Optional explicit path to the mmseqs executable

Example:
  scripts/run_mmseqs_gpu.sh \
    -q taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa \
    -d data/raw/mmseqs_db/adhesin_db \
    -o data/raw/mmseqs_tsv/transcriptome_CDS_mmseqs.tsv \
    -t 8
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
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an output TSV path." >&2; exit 1; }
      OUTPUT_TSV="$2"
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
    -s|--sensitivity)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a numeric sensitivity value." >&2; exit 1; }
      SENSITIVITY="$2"
      shift 2
      ;;
    --max-seqs)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a positive integer." >&2; exit 1; }
      MAX_SEQS="$2"
      shift 2
      ;;
    --gpu)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires 0 or 1." >&2; exit 1; }
      GPU="$2"
      shift 2
      ;;
    --translation-mode)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires 0 or 1." >&2; exit 1; }
      TRANSLATION_MODE="$2"
      shift 2
      ;;
    --tmp-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      TMP_DIR="$2"
      shift 2
      ;;
    --keep-tmp)
      KEEP_TMP=1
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

if [[ -z "${QUERY_FASTA}" || -z "${DB_PREFIX}" ]]; then
  echo "Error: Both -q <query_fasta> and -d <db_prefix> are required." >&2
  usage >&2
  exit 1
fi

if [[ ! -f "${QUERY_FASTA}" ]]; then
  echo "Error: Query FASTA file not found: ${QUERY_FASTA}" >&2
  exit 1
fi

if [[ ! -f "${DB_PREFIX}" && ! -f "${DB_PREFIX}.dbtype" ]]; then
  echo "Error: MMseqs2 database not found at prefix: ${DB_PREFIX}" >&2
  exit 1
fi

if ! [[ "${THREADS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: Thread count (-t) must be a positive integer, got '${THREADS}'." >&2
  exit 1
fi

if ! [[ "${MAX_SEQS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: --max-seqs must be a positive integer, got '${MAX_SEQS}'." >&2
  exit 1
fi

if [[ "${GPU}" != "0" && "${GPU}" != "1" ]]; then
  echo "Error: --gpu must be 0 or 1, got '${GPU}'." >&2
  exit 1
fi

if [[ "${TRANSLATION_MODE}" != "0" && "${TRANSLATION_MODE}" != "1" ]]; then
  echo "Error: --translation-mode must be 0 or 1, got '${TRANSLATION_MODE}'." >&2
  exit 1
fi

resolve_mmseqs() {
  if [[ -n "${MMSEQS_BIN:-}" ]]; then
    if [[ -f "${MMSEQS_BIN}" && -x "${MMSEQS_BIN}" ]] || command -v "${MMSEQS_BIN}" >/dev/null 2>&1; then
      echo "${MMSEQS_BIN}"
      return 0
    fi
    echo "Error: MMSEQS_BIN='${MMSEQS_BIN}' is not executable or not found." >&2
    return 1
  fi
  if command -v mmseqs >/dev/null 2>&1; then
    command -v mmseqs
    return 0
  fi
  if [[ -f "/home/berg/bin/mmseqs" && -x "/home/berg/bin/mmseqs" ]]; then
    echo "/home/berg/bin/mmseqs"
    return 0
  fi
  echo "Error: 'mmseqs' not found in PATH (or /home/berg/bin/mmseqs). Install MMseqs2 or set MMSEQS_BIN." >&2
  return 1
}

MMSEQS="$(resolve_mmseqs)"

if [[ -z "${OUTPUT_TSV}" ]]; then
  QUERY_BASENAME="$(basename "${QUERY_FASTA}")"
  QUERY_STEM="${QUERY_BASENAME%.*}"
  OUTPUT_TSV="data/raw/mmseqs_tsv/${QUERY_STEM}_mmseqs.tsv"
fi

OUTPUT_DIR="$(dirname "${OUTPUT_TSV}")"
OUTPUT_BASENAME="$(basename "${OUTPUT_TSV}")"
mkdir -p "${OUTPUT_DIR}"

AUTO_TMP=0
if [[ -z "${TMP_DIR}" ]]; then
  TMP_DIR="$(mktemp -d "${OUTPUT_DIR}/.${OUTPUT_BASENAME}.mmseqs_tmp.XXXXXX")"
  AUTO_TMP=1
else
  mkdir -p "${TMP_DIR}"
fi

cleanup() {
  if [[ "${KEEP_TMP}" -eq 0 ]]; then
    if [[ "${AUTO_TMP}" -eq 1 ]]; then
      rm -rf "${TMP_DIR}"
    else
      rm -rf "${TMP_DIR}/work" "${TMP_DIR}"/queryDB* "${TMP_DIR}"/resDB*
      rmdir "${TMP_DIR}" 2>/dev/null || true
    fi
  fi
}
trap cleanup EXIT

SEARCH_CMD=(
  "${MMSEQS}" search
  "${TMP_DIR}/queryDB"
  "${DB_PREFIX}"
  "${TMP_DIR}/resDB"
  "${TMP_DIR}/work"
  --gpu "${GPU}"
  --search-type 2
  -a
  --threads "${THREADS}"
  -e "${EVALUE}"
  --max-seqs "${MAX_SEQS}"
  --translation-mode "${TRANSLATION_MODE}"
)

if [[ -n "${SENSITIVITY}" ]]; then
  SEARCH_CMD+=(-s "${SENSITIVITY}")
fi

echo "[run_mmseqs_gpu] Running translated MMseqs2 search (--search-type 2):"
echo "  MMseqs2 bin      : ${MMSEQS}"
echo "  Query FASTA      : ${QUERY_FASTA}"
echo "  Target DB        : ${DB_PREFIX}"
echo "  Output TSV       : ${OUTPUT_TSV}"
echo "  Temporary dir    : ${TMP_DIR}"
echo "  GPU enabled      : ${GPU}"
echo "  Threads          : ${THREADS}"
echo "  E-value          : ${EVALUE}"
echo "  Max seqs         : ${MAX_SEQS}"
echo "  Translation mode : ${TRANSLATION_MODE}"
if [[ -n "${SENSITIVITY}" ]]; then
  echo "  Sensitivity (-s) : ${SENSITIVITY}"
fi

echo "[run_mmseqs_gpu] Step 1/3: Creating nucleotide query database (--dbtype 2)..."
"${MMSEQS}" createdb \
  "${QUERY_FASTA}" \
  "${TMP_DIR}/queryDB" \
  --dbtype 2 \
  --threads "${THREADS}"

echo "[run_mmseqs_gpu] Step 2/3: Running MMseqs2 search..."
"${SEARCH_CMD[@]}"

echo "[run_mmseqs_gpu] Step 3/3: Converting alignments to 15-column headered TSV..."
"${MMSEQS}" convertalis \
  "${TMP_DIR}/queryDB" \
  "${DB_PREFIX}" \
  "${TMP_DIR}/resDB" \
  "${OUTPUT_TSV}" \
  --format-mode 4 \
  --format-output "${FORMAT_OUTPUT}" \
  --threads "${THREADS}"

if [[ "${KEEP_TMP}" -eq 1 ]]; then
  echo "[run_mmseqs_gpu] Retained temporary files in: ${TMP_DIR}"
fi

echo "[run_mmseqs_gpu] Completed MMseqs2 search -> ${OUTPUT_TSV}"
