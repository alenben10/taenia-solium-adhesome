#!/usr/bin/env bash
# Run translated MMseqs2-GPU search (BLASTX equivalent, --search-type 2) against a protein DB
# and export 16-column headered TSV compatible with src/blast_parser.py.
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
MIN_LENGTH=""
ALT_ALI="0"
TMP_DIR=""
KEEP_TMP=0

FORMAT_OUTPUT="query,target,nident,alnlen,evalue,qstart,qend,tstart,tend,bits,qlen,tlen,qheader,theader,qaln,taln"

usage() {
  cat <<'EOF'
Usage: scripts/run_mmseqs_gpu.sh -q <query_fasta> -d <db_prefix> [OPTIONS]

Run translated nucleotide-vs-protein MMseqs2 search (--search-type 2, BLASTX
equivalent) accelerated on GPU (--gpu 1 by default) and convert alignments to
a 16-column headered TSV (--format-mode 4) accepted directly by the adhesome
analysis pipeline, plus a provenance manifest (<output>.manifest.json).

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
  --translation-mode <0|1>      Query translation mode: 0 = ORFs (validated default; exact +/-
                                coordinate parity with BLASTX), 1 = full 6-frame (caution:
                                +1 bp reverse-frame shift and intron bridging observed)
  --min-length <int>            Optional minimum translated ORF length in aa for translation-mode 0
                                (e.g., 50 to skip sub-50-aa ORFs incapable of passing align_len >= 50)
  --alt-ali <int>               Number of alternative alignments per query-target pair (default: 0)
  --tmp-dir <dir>               Parent temporary working directory (a private mmseqs_run.XXXXXX
                                subdirectory is always created inside it; preexisting files are
                                never modified or removed)
  --keep-tmp                    Retain private temporary working directory after completion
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
    --min-length)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a positive integer." >&2; exit 1; }
      MIN_LENGTH="$2"
      shift 2
      ;;
    --alt-ali)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a non-negative integer." >&2; exit 1; }
      ALT_ALI="$2"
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

if ! [[ "${ALT_ALI}" =~ ^[0-9]+$ ]]; then
  echo "Error: --alt-ali must be a non-negative integer, got '${ALT_ALI}'." >&2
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
  if [[ -n "${HOME:-}" && -f "${HOME}/bin/mmseqs" && -x "${HOME}/bin/mmseqs" ]]; then
    echo "${HOME}/bin/mmseqs"
    return 0
  fi
  echo "Error: 'mmseqs' not found in PATH (or \$HOME/bin/mmseqs). Install MMseqs2 or set MMSEQS_BIN." >&2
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

if [[ -z "${TMP_DIR}" ]]; then
  TMP_DIR="${OUTPUT_DIR}"
else
  mkdir -p "${TMP_DIR}"
fi

# Always isolate per-run scratch inside a private mktemp subdirectory so
# preexisting files inside a user-supplied --tmp-dir are never touched.
RUN_TMP_DIR="$(mktemp -d "${TMP_DIR}/mmseqs_run.XXXXXX")"

cleanup() {
  if [[ "${KEEP_TMP}" -eq 0 && -n "${RUN_TMP_DIR:-}" && -d "${RUN_TMP_DIR}" ]]; then
    rm -rf "${RUN_TMP_DIR}"
  fi
}
trap cleanup EXIT

SEARCH_CMD=(
  "${MMSEQS}" search
  "${RUN_TMP_DIR}/queryDB"
  "${DB_PREFIX}"
  "${RUN_TMP_DIR}/resDB"
  "${RUN_TMP_DIR}/work"
  --gpu "${GPU}"
  --search-type 2
  -a
  --threads "${THREADS}"
  -e "${EVALUE}"
  --max-seqs "${MAX_SEQS}"
  --translation-mode "${TRANSLATION_MODE}"
  --alt-ali "${ALT_ALI}"
)

if [[ -n "${SENSITIVITY}" ]]; then
  SEARCH_CMD+=(-s "${SENSITIVITY}")
fi

if [[ -n "${MIN_LENGTH}" ]]; then
  SEARCH_CMD+=(--min-length "${MIN_LENGTH}")
fi

echo "[run_mmseqs_gpu] Running translated MMseqs2 search (--search-type 2):"
echo "  MMseqs2 bin      : ${MMSEQS}"
echo "  Query FASTA      : ${QUERY_FASTA}"
echo "  Target DB        : ${DB_PREFIX}"
echo "  Output TSV       : ${OUTPUT_TSV}"
echo "  Temporary dir    : ${RUN_TMP_DIR}"
echo "  GPU enabled      : ${GPU}"
echo "  Threads          : ${THREADS}"
echo "  E-value          : ${EVALUE}"
echo "  Max seqs         : ${MAX_SEQS}"
echo "  Translation mode : ${TRANSLATION_MODE}"
echo "  Alt alignments   : ${ALT_ALI}"
if [[ -n "${SENSITIVITY}" ]]; then
  echo "  Sensitivity (-s) : ${SENSITIVITY}"
fi

echo "[run_mmseqs_gpu] Step 1/3: Creating nucleotide query database (--dbtype 2)..."
"${MMSEQS}" createdb \
  "${QUERY_FASTA}" \
  "${RUN_TMP_DIR}/queryDB" \
  --dbtype 2 \
  --threads "${THREADS}"

echo "[run_mmseqs_gpu] Step 2/3: Running MMseqs2 search..."
"${SEARCH_CMD[@]}"

echo "[run_mmseqs_gpu] Step 3/3: Converting alignments to 16-column headered TSV..."
"${MMSEQS}" convertalis \
  "${RUN_TMP_DIR}/queryDB" \
  "${DB_PREFIX}" \
  "${RUN_TMP_DIR}/resDB" \
  "${OUTPUT_TSV}" \
  --format-mode 4 \
  --format-output "${FORMAT_OUTPUT}" \
  --threads "${THREADS}"

TOOL_VERSION="$("${MMSEQS}" version 2>/dev/null | head -n 1 || echo "unknown")"
MANIFEST_PATH="${OUTPUT_TSV}.manifest.json"

if command -v python3 >/dev/null 2>&1; then
  MANIFEST_PATH="${MANIFEST_PATH}" \
  TOOL_VERSION="${TOOL_VERSION}" \
  MMSEQS_BIN_USED="${MMSEQS}" \
  QUERY_FASTA="${QUERY_FASTA}" \
  DB_PREFIX="${DB_PREFIX}" \
  OUTPUT_TSV="${OUTPUT_TSV}" \
  GPU="${GPU}" \
  THREADS="${THREADS}" \
  EVALUE="${EVALUE}" \
  MAX_SEQS="${MAX_SEQS}" \
  TRANSLATION_MODE="${TRANSLATION_MODE}" \
  MIN_LENGTH="${MIN_LENGTH}" \
  ALT_ALI="${ALT_ALI}" \
  SENSITIVITY="${SENSITIVITY}" \
  FORMAT_OUTPUT="${FORMAT_OUTPUT}" \
  python3 - "${SEARCH_CMD[@]}" <<'PY'
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

query_path = Path(os.environ["QUERY_FASTA"])
db_path = Path(os.environ["DB_PREFIX"])
out_path = Path(os.environ["OUTPUT_TSV"])
manifest = {
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "tool": "mmseqs",
    "tool_bin": os.environ["MMSEQS_BIN_USED"],
    "tool_version": os.environ["TOOL_VERSION"],
    "query_fasta": str(query_path),
    "query_size_bytes": query_path.stat().st_size if query_path.exists() else None,
    "db_prefix": str(db_path),
    "db_size_bytes": db_path.stat().st_size if db_path.exists() else None,
    "output_tsv": str(out_path),
    "output_size_bytes": out_path.stat().st_size if out_path.exists() else None,
    "parameters": {
        "search_type": 2,
        "gpu": int(os.environ["GPU"]),
        "threads": int(os.environ["THREADS"]),
        "evalue": os.environ["EVALUE"],
        "max_seqs": int(os.environ["MAX_SEQS"]),
        "translation_mode": int(os.environ["TRANSLATION_MODE"]),
        "min_length": int(os.environ["MIN_LENGTH"]) if os.environ["MIN_LENGTH"] else None,
        "alt_ali": int(os.environ["ALT_ALI"]),
        "sensitivity": os.environ["SENSITIVITY"] or None,
        "format_mode": 4,
        "format_output": os.environ["FORMAT_OUTPUT"],
    },
    "search_command": sys.argv[1:],
}
Path(os.environ["MANIFEST_PATH"]).write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
PY
fi

if [[ "${KEEP_TMP}" -eq 1 ]]; then
  echo "[run_mmseqs_gpu] Retained temporary files in: ${RUN_TMP_DIR}"
fi

echo "[run_mmseqs_gpu] Completed MMseqs2 search -> ${OUTPUT_TSV} (manifest: ${MANIFEST_PATH})"
