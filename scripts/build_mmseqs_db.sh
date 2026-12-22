#!/usr/bin/env bash
# Build a protein MMseqs2 database (GPU-padded by default) from a reference adhesin FASTA file.
set -euo pipefail

INPUT_FASTA=""
OUTPUT_PREFIX="data/raw/mmseqs_db/adhesin_db"
THREADS="8"
PAD_DB=1

usage() {
  cat <<'EOF'
Usage: scripts/build_mmseqs_db.sh -i <input_fasta> [OPTIONS]

Build a protein MMseqs2 database (--dbtype 1) from a reference FASTA file.
By default, creates a GPU-ready padded database directly at <output_prefix>
using 'mmseqs makepaddedseqdb' (compatible with both --gpu 1 and --gpu 0).

Options:
  -i, --input <fasta>           Input protein FASTA file (required)
  -o, --output <prefix>         Output MMseqs2 DB prefix (default: data/raw/mmseqs_db/adhesin_db)
  -t, --threads <int>           Number of CPU threads (default: 8)
  --no-pad                      Build standard unpadded protein DB only (for CPU-only runs)
  -h, --help                    Show this help message and exit

Environment:
  MMSEQS_BIN                    Optional explicit path to the mmseqs executable

Example:
  scripts/build_mmseqs_db.sh \
    -i data/demo/reference_adhesins_demo.fasta \
    -o data/raw/mmseqs_db/adhesin_demo_db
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
    -t|--threads)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a positive integer." >&2; exit 1; }
      THREADS="$2"
      shift 2
      ;;
    --no-pad)
      PAD_DB=0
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

if ! [[ "${THREADS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: Thread count (-t) must be a positive integer, got '${THREADS}'." >&2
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

OUTPUT_DIR="$(dirname "${OUTPUT_PREFIX}")"
OUTPUT_NAME="$(basename "${OUTPUT_PREFIX}")"
mkdir -p "${OUTPUT_DIR}"

echo "[build_mmseqs_db] Building protein MMseqs2 database:"
echo "  MMseqs2 bin   : ${MMSEQS}"
echo "  Input FASTA   : ${INPUT_FASTA}"
echo "  Output prefix : ${OUTPUT_PREFIX}"
echo "  Threads       : ${THREADS}"
echo "  GPU-padded    : $([[ "${PAD_DB}" -eq 1 ]] && echo "yes (makepaddedseqdb)" || echo "no (--no-pad)")"

if [[ "${PAD_DB}" -eq 1 ]]; then
  RAW_TMP_DIR="$(mktemp -d "${OUTPUT_DIR}/.${OUTPUT_NAME}.raw_tmp.XXXXXX")"
  cleanup() {
    rm -rf "${RAW_TMP_DIR}"
  }
  trap cleanup EXIT

  "${MMSEQS}" createdb \
    "${INPUT_FASTA}" \
    "${RAW_TMP_DIR}/raw_db" \
    --dbtype 1 \
    --threads "${THREADS}"

  "${MMSEQS}" makepaddedseqdb \
    "${RAW_TMP_DIR}/raw_db" \
    "${OUTPUT_PREFIX}" \
    --threads "${THREADS}"

  echo "[build_mmseqs_db] GPU-ready padded database successfully created at ${OUTPUT_PREFIX}"
else
  "${MMSEQS}" createdb \
    "${INPUT_FASTA}" \
    "${OUTPUT_PREFIX}" \
    --dbtype 1 \
    --threads "${THREADS}"

  echo "[build_mmseqs_db] Unpadded database successfully created at ${OUTPUT_PREFIX}"
fi
