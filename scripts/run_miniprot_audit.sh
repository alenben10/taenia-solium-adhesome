#!/usr/bin/env bash
# Phase B3 wrapper: map WBPS18 adhesome proteins onto each genome assembly with
# miniprot --gff to audit gene-level completeness, multi-contig splits, and edge truncation.
set -euo pipefail

PROTEOME_FASTA=""
OUTPUT_DIR="data/raw/miniprot_audit"
THREADS="8"
OUTN="5"
OUTS="0.7"
DRY_RUN=0
RUN_AUDIT=0
AUDIT_OUTPUT_DIR="data/analysis/assembly_audit"
declare -a ASSEMBLIES=()

usage() {
  cat <<'EOF'
Usage: scripts/run_miniprot_audit.sh -p <adhesome_proteins.fa> -a LABEL=GENOME.fna [-a LABEL2=GENOME2.fna ...] [OPTIONS]

Run miniprot --gff to map curated WBPS18 adhesome proteins onto one or more
T. solium genome assemblies, producing per-assembly spliced GFF3 alignments
ready for analysis/audit_assemblies.py.

Options:
  -p, --proteome <fasta>        WBPS18 adhesome protein FASTA (required)
  -a, --assembly LABEL=PATH     Labeled genome assembly FASTA (.fna or .fna.gz);
                                repeat for each assembly (required, >= 1)
  -o, --output-dir <dir>        Directory for miniprot GFF files
                                (default: data/raw/miniprot_audit)
  -t, --threads <int>           CPU threads for miniprot (default: 8)
  --outn <int>                  Max secondary alignments per protein (default: 5)
  --outs <float>                Min secondary-to-primary score ratio (default: 0.7)
  --run-audit                   Also execute python -m analysis.audit_assemblies
                                after miniprot finishes
  --audit-output-dir <dir>      Output directory for audit_assemblies.py
                                (default: data/analysis/assembly_audit)
  --dry-run                     Print resolved tools and commands without executing
  -h, --help                    Show this help message and exit

Environment overrides:
  MINIPROT_BIN                  Explicit path to miniprot executable
  PYTHON_BIN                    Explicit path to Python interpreter (for --run-audit)

Example:
  scripts/run_miniprot_audit.sh \
    -p data/raw/proteome/wbps18_adhesome_proteins.fa \
    -a mexico=data/raw/genomes/mexico_GCA_001870725.1.fna \
    -a huancayo=data/raw/genomes/huancayo_GCA_002082475.1.fna \
    -a puno_huancayo=data/raw/genomes/puno_huancayo_GCA_002221735.1.fna \
    -t 8 --run-audit
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -p|--proteome)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a FASTA path." >&2; exit 1; }
      PROTEOME_FASTA="$2"
      shift 2
      ;;
    -a|--assembly)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires LABEL=PATH." >&2; exit 1; }
      ASSEMBLIES+=("$2")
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
    --outn)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a positive integer." >&2; exit 1; }
      OUTN="$2"
      shift 2
      ;;
    --outs)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a numeric ratio." >&2; exit 1; }
      OUTS="$2"
      shift 2
      ;;
    --run-audit)
      RUN_AUDIT=1
      shift
      ;;
    --audit-output-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      AUDIT_OUTPUT_DIR="$2"
      shift 2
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

if [[ "${#ASSEMBLIES[@]}" -eq 0 ]]; then
  echo "Error: At least one -a/--assembly LABEL=PATH must be provided." >&2
  usage >&2
  exit 1
fi

if [[ "${DRY_RUN}" -eq 0 && ! -f "${PROTEOME_FASTA}" ]]; then
  echo "Error: Proteome FASTA not found: ${PROTEOME_FASTA}" >&2
  exit 1
fi

if ! [[ "${THREADS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: Thread count (-t) must be a positive integer, got '${THREADS}'." >&2
  exit 1
fi

if ! [[ "${OUTN}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: --outn must be a positive integer, got '${OUTN}'." >&2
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

declare -A SEEN_LABELS=()
for spec in "${ASSEMBLIES[@]}"; do
  if [[ "${spec}" != *=* ]]; then
    echo "Error: Assembly specification must be LABEL=PATH, got '${spec}'." >&2
    exit 1
  fi
  label="${spec%%=*}"
  fasta="${spec#*=}"
  if [[ -z "${label}" || -z "${fasta}" ]]; then
    echo "Error: Empty label or path in '${spec}'." >&2
    exit 1
  fi
  if [[ -n "${SEEN_LABELS[${label}]+x}" ]]; then
    echo "Error: Duplicate assembly label '${label}' in -a/--assembly." >&2
    exit 1
  fi
  SEEN_LABELS["${label}"]=1
  if [[ "${DRY_RUN}" -eq 0 && ! -f "${fasta}" ]]; then
    echo "Error: Assembly FASTA not found for '${label}': ${fasta}" >&2
    exit 1
  fi
done

MINIPROT_CMD="$(resolve_tool miniprot MINIPROT_BIN)"

if [[ "${DRY_RUN}" -eq 0 ]]; then
  mkdir -p "${OUTPUT_DIR}"
fi

echo "[run_miniprot_audit] Configuration:"
echo "  miniprot bin   : ${MINIPROT_CMD}"
echo "  Proteome FASTA : ${PROTEOME_FASTA}"
echo "  Output dir     : ${OUTPUT_DIR}"
echo "  Threads        : ${THREADS}"
echo "  Assemblies     : ${#ASSEMBLIES[@]}"
echo "  Dry run        : ${DRY_RUN}"

declare -a MINIPROT_AUDIT_ARGS=()
declare -a ASSEMBLY_AUDIT_ARGS=()

for spec in "${ASSEMBLIES[@]}"; do
  label="${spec%%=*}"
  fasta="${spec#*=}"

  gff_out="${OUTPUT_DIR}/${label}_miniprot.gff"
  MINIPROT_AUDIT_ARGS+=("${label}=${gff_out}")
  ASSEMBLY_AUDIT_ARGS+=("${label}=${fasta}")

  echo "[run_miniprot_audit] Mapping proteome -> ${label} (${fasta})"
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '[DRY-RUN] %q -t %q --gff --outn=%q --outs=%q %q %q > %q\n' \
      "${MINIPROT_CMD}" "${THREADS}" "${OUTN}" "${OUTS}" "${fasta}" "${PROTEOME_FASTA}" "${gff_out}"
  else
    "${MINIPROT_CMD}" \
      -t "${THREADS}" \
      --gff \
      "--outn=${OUTN}" \
      "--outs=${OUTS}" \
      "${fasta}" \
      "${PROTEOME_FASTA}" \
      > "${gff_out}"
  fi
done

PYTHON_CMD="${PYTHON_BIN:-}"
if [[ -z "${PYTHON_CMD}" ]]; then
  if [[ -x ".venv/bin/python" ]]; then
    PYTHON_CMD=".venv/bin/python"
  else
    PYTHON_CMD="python3"
  fi
fi

if [[ "${RUN_AUDIT}" -eq 1 ]]; then
  echo "[run_miniprot_audit] Running Phase B3 Python audit..."
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '[DRY-RUN] %q -m analysis.audit_assemblies --assemblies' "${PYTHON_CMD}"
    printf ' %q' "${ASSEMBLY_AUDIT_ARGS[@]}"
    printf ' --miniprot'
    printf ' %q' "${MINIPROT_AUDIT_ARGS[@]}"
    printf ' --proteome-fasta %q -o %q\n' "${PROTEOME_FASTA}" "${AUDIT_OUTPUT_DIR}"
  else
    "${PYTHON_CMD}" -m analysis.audit_assemblies \
      --assemblies "${ASSEMBLY_AUDIT_ARGS[@]}" \
      --miniprot "${MINIPROT_AUDIT_ARGS[@]}" \
      --proteome-fasta "${PROTEOME_FASTA}" \
      -o "${AUDIT_OUTPUT_DIR}"
  fi
else
  echo "[run_miniprot_audit] Done. Next step:"
  echo "  ${PYTHON_CMD} -m analysis.audit_assemblies \\"
  echo "    --assemblies ${ASSEMBLY_AUDIT_ARGS[*]} \\"
  echo "    --miniprot ${MINIPROT_AUDIT_ARGS[*]} \\"
  echo "    --proteome-fasta ${PROTEOME_FASTA} -o ${AUDIT_OUTPUT_DIR}"
fi
