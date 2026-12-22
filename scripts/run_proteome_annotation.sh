#!/usr/bin/env bash
# Phase B1 wrapper: run independent Pfam (hmmsearch), TMbed, and DeepSig annotations
# on the complete WBPS18 protein FASTA for analysis/deconvolve_adhesome.py.
set -euo pipefail

PROTEOME_FASTA=""
PFAM_HMM=""
OUTPUT_DIR="data/raw/proteome_annotations"
THREADS="8"
HMM_EVALUE="1e-5"
USE_GPU="0"
DEEPSIG_ORGANISM="euk"
SKIP_PFAM=0
SKIP_TMBED=0
SKIP_DEEPSIG=0
DRY_RUN=0

usage() {
  cat <<'EOF'
Usage: scripts/run_proteome_annotation.sh -p <wbps18_protein.fa[.gz]> [OPTIONS]

Run independent protein domain and localization/topology predictors on the
WBPS18 proteome:
  1. HMMER3 hmmsearch --domtblout against Pfam-A.hmm
  2. TMbed (signal peptide + TM alpha-helix + TM beta-strand topology)
  3. DeepSig (eukaryotic signal peptide prediction; GFF3 output)

Options:
  -p, --proteome <fasta>        Input WBPS18 protein FASTA (.fa or .fa.gz, required)
  --pfam-hmm <path>             Path to Pfam-A.hmm (required unless --skip-pfam)
  -o, --output-dir <dir>        Output directory (default: data/raw/proteome_annotations)
  -t, --threads <int>           CPU threads for hmmsearch/deepsig (default: 8)
  -e, --evalue <float>          Reporting E-value for hmmsearch (default: 1e-5)
  --use-gpu <0|1>               Pass --use-gpu to tmbed predict (default: 0)
  --organism <euk|gramp|gramn>  Organism model for DeepSig (default: euk)
  --skip-pfam                   Skip hmmsearch Pfam annotation
  --skip-tmbed                  Skip TMbed topology prediction
  --skip-deepsig                Skip DeepSig signal peptide prediction
  --dry-run                     Print resolved tools and commands without executing
  -h, --help                    Show this help message and exit

Environment overrides:
  HMMSEARCH_BIN                 Explicit path to hmmsearch executable
  TMBED_BIN                     Explicit path to tmbed executable
  DEEPSIG_BIN                   Explicit path to deepsig executable

Example:
  scripts/run_proteome_annotation.sh \
    -p data/raw/proteome/taenia_solium.PRJNA170813.WBPS18.protein.fa.gz \
    --pfam-hmm /databases/pfam/Pfam-A.hmm \
    -o data/raw/proteome_annotations \
    -t 8
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -p|--proteome)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a FASTA path." >&2; exit 1; }
      PROTEOME_FASTA="$2"
      shift 2
      ;;
    --pfam-hmm)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a Pfam-A.hmm path." >&2; exit 1; }
      PFAM_HMM="$2"
      shift 2
      ;;
    -o|--output-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      OUTPUT_DIR="$2"
      shift 2
      ;;
    -t|--threads)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a positive integer." >&2; exit 1; }
      THREADS="$2"
      shift 2
      ;;
    -e|--evalue)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an E-value." >&2; exit 1; }
      HMM_EVALUE="$2"
      shift 2
      ;;
    --use-gpu)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires 0 or 1." >&2; exit 1; }
      USE_GPU="$2"
      shift 2
      ;;
    --organism)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires euk, gramp, or gramn." >&2; exit 1; }
      DEEPSIG_ORGANISM="$2"
      shift 2
      ;;
    --skip-pfam)
      SKIP_PFAM=1
      shift
      ;;
    --skip-tmbed)
      SKIP_TMBED=1
      shift
      ;;
    --skip-deepsig)
      SKIP_DEEPSIG=1
      shift
      ;;
    --dry-run)
      DRY_RUN=1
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

if [[ -z "${PROTEOME_FASTA}" ]]; then
  echo "Error: -p/--proteome <fasta> is required." >&2
  usage >&2
  exit 1
fi

if [[ "${DRY_RUN}" -eq 0 && ! -f "${PROTEOME_FASTA}" ]]; then
  echo "Error: Proteome FASTA not found: ${PROTEOME_FASTA}" >&2
  exit 1
fi

if [[ "${SKIP_PFAM}" -eq 0 && -z "${PFAM_HMM}" ]]; then
  echo "Error: --pfam-hmm is required unless --skip-pfam is specified." >&2
  exit 1
fi

if [[ "${DRY_RUN}" -eq 0 && "${SKIP_PFAM}" -eq 0 && ! -f "${PFAM_HMM}" ]]; then
  echo "Error: Pfam HMM file not found: ${PFAM_HMM}" >&2
  exit 1
fi

if ! [[ "${THREADS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: Thread count (-t) must be a positive integer, got '${THREADS}'." >&2
  exit 1
fi

if [[ "${USE_GPU}" != "0" && "${USE_GPU}" != "1" ]]; then
  echo "Error: --use-gpu must be 0 or 1, got '${USE_GPU}'." >&2
  exit 1
fi

resolve_tool() {
  local tool_name="$1"
  local env_var="$2"
  local override="${!env_var:-}"

  if [[ -n "${override}" ]]; then
    if [[ -f "${override}" && -x "${override}" ]] || command -v "${override}" >/dev/null 2>&1; then
      echo "${override}"
      return 0
    fi
    if [[ "${DRY_RUN}" -eq 1 ]]; then
      echo "${override}"
      return 0
    fi
    echo "Error: ${env_var}='${override}' is not executable or not found." >&2
    return 1
  fi

  if command -v "${tool_name}" >/dev/null 2>&1; then
    command -v "${tool_name}"
    return 0
  fi

  local candidate
  for candidate in \
    "${HOME:-}/anaconda3/envs"/adhesome*/bin/"${tool_name}" \
    "${HOME:-}/miniconda3/envs"/adhesome*/bin/"${tool_name}" \
    "${HOME:-}/mambaforge/envs"/adhesome*/bin/"${tool_name}" \
    "${HOME:-}/.conda/envs"/adhesome*/bin/"${tool_name}" \
    "${HOME:-}/bin/${tool_name}"; do
    if [[ -f "${candidate}" && -x "${candidate}" ]]; then
      echo "${candidate}"
      return 0
    fi
  done

  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "${tool_name} (NOT_FOUND_IN_ENV)"
    return 0
  fi

  echo "Error: '${tool_name}' not found in PATH or conda adhesome* envs. Install it or set ${env_var}." >&2
  return 1
}

run_cmd() {
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '[DRY-RUN]'
    printf ' %q' "$@"
    printf '\n'
  else
    "$@"
  fi
}

HMMSEARCH_CMD=""
TMBED_CMD=""
DEEPSIG_CMD=""

if [[ "${SKIP_PFAM}" -eq 0 ]]; then
  HMMSEARCH_CMD="$(resolve_tool hmmsearch HMMSEARCH_BIN)"
fi
if [[ "${SKIP_TMBED}" -eq 0 ]]; then
  TMBED_CMD="$(resolve_tool tmbed TMBED_BIN)"
fi
if [[ "${SKIP_DEEPSIG}" -eq 0 ]]; then
  DEEPSIG_CMD="$(resolve_tool deepsig DEEPSIG_BIN)"
fi

if [[ "${DRY_RUN}" -eq 0 ]]; then
  mkdir -p "${OUTPUT_DIR}"
fi

WORK_FASTA="${PROTEOME_FASTA}"
TMP_DIR=""
cleanup() {
  if [[ -n "${TMP_DIR}" && -d "${TMP_DIR}" ]]; then
    rm -rf "${TMP_DIR}"
  fi
}
trap cleanup EXIT

if [[ "${PROTEOME_FASTA}" == *.gz ]]; then
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    WORK_FASTA="${OUTPUT_DIR}/$(basename "${PROTEOME_FASTA%.gz}")"
    echo "[DRY-RUN] gzip -dc $(printf '%q' "${PROTEOME_FASTA}") > $(printf '%q' "${WORK_FASTA}")"
  else
    TMP_DIR="$(mktemp -d "${OUTPUT_DIR}/.proteome_tmp.XXXXXX")"
    WORK_FASTA="${TMP_DIR}/$(basename "${PROTEOME_FASTA%.gz}")"
    echo "[run_proteome_annotation] Decompressing ${PROTEOME_FASTA} -> ${WORK_FASTA}"
    gzip -dc "${PROTEOME_FASTA}" > "${WORK_FASTA}"
  fi
fi

PFAM_DOMTBL="${OUTPUT_DIR}/pfam_hmmsearch.domtblout"
PFAM_LOG="${OUTPUT_DIR}/pfam_hmmsearch.log"
TMBED_OUT="${OUTPUT_DIR}/tmbed_predictions.pred"
DEEPSIG_OUT="${OUTPUT_DIR}/deepsig_predictions.tsv"

echo "[run_proteome_annotation] Configuration:"
echo "  Proteome FASTA : ${PROTEOME_FASTA}"
echo "  Output dir     : ${OUTPUT_DIR}"
echo "  Threads        : ${THREADS}"
echo "  Dry run        : ${DRY_RUN}"

if [[ "${SKIP_PFAM}" -eq 0 ]]; then
  echo "[run_proteome_annotation] Step 1/3: Running hmmsearch against ${PFAM_HMM}"
  run_cmd "${HMMSEARCH_CMD}" \
    --cpu "${THREADS}" \
    --domE "${HMM_EVALUE}" \
    --domtblout "${PFAM_DOMTBL}" \
    -o "${PFAM_LOG}" \
    "${PFAM_HMM}" \
    "${WORK_FASTA}"
else
  echo "[run_proteome_annotation] Step 1/3: Skipping Pfam hmmsearch (--skip-pfam)"
fi

if [[ "${SKIP_TMBED}" -eq 0 ]]; then
  echo "[run_proteome_annotation] Step 2/3: Running TMbed topology prediction"
  TMBED_ARGS=(predict -f "${WORK_FASTA}" -p "${TMBED_OUT}" --out-format 0)
  if [[ "${USE_GPU}" -eq 1 ]]; then
    TMBED_ARGS+=(--use-gpu)
  else
    TMBED_ARGS+=(--no-use-gpu -t "${THREADS}")
  fi
  run_cmd "${TMBED_CMD}" "${TMBED_ARGS[@]}"
else
  echo "[run_proteome_annotation] Step 2/3: Skipping TMbed (--skip-tmbed)"
fi

if [[ "${SKIP_DEEPSIG}" -eq 0 ]]; then
  echo "[run_proteome_annotation] Step 3/3: Running DeepSig (${DEEPSIG_ORGANISM})"
  RESOLVED_DEEPSIG_ROOT="${DEEPSIG_ROOT:-}"
  if [[ -z "${RESOLVED_DEEPSIG_ROOT}" && "${DEEPSIG_CMD}" == */bin/deepsig ]]; then
    CANDIDATE_ROOT="${DEEPSIG_CMD%/bin/deepsig}/share/deepsig"
    if [[ -d "${CANDIDATE_ROOT}" ]]; then
      RESOLVED_DEEPSIG_ROOT="${CANDIDATE_ROOT}"
    fi
  fi
  if [[ -n "${RESOLVED_DEEPSIG_ROOT}" ]]; then
    run_cmd env "DEEPSIG_ROOT=${RESOLVED_DEEPSIG_ROOT}" \
      "${DEEPSIG_CMD}" \
      -f "${WORK_FASTA}" \
      -o "${DEEPSIG_OUT}" \
      -k "${DEEPSIG_ORGANISM}" \
      -m gff3 \
      -t "${THREADS}"
  else
    run_cmd "${DEEPSIG_CMD}" \
      -f "${WORK_FASTA}" \
      -o "${DEEPSIG_OUT}" \
      -k "${DEEPSIG_ORGANISM}" \
      -m gff3 \
      -t "${THREADS}"
  fi
else
  echo "[run_proteome_annotation] Step 3/3: Skipping DeepSig (--skip-deepsig)"
fi

echo "[run_proteome_annotation] Done. Next step:"
echo "  python -m analysis.deconvolve_adhesome --proteome-fasta ${PROTEOME_FASTA} \\"
echo "    --hits <proteome_hits> \\"
echo "    --pfam-domtbl ${PFAM_DOMTBL} --tmbed ${TMBED_OUT} --deepsig ${DEEPSIG_OUT}"
