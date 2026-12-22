#!/usr/bin/env bash
# End-to-end orchestration script for the Taenia solium adhesome pipeline.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

DEMO_MODE=0
GENOME_XML=""
TRANSCRIPTOME_XML=""
DB_FASTA=""
GFF3_PATH=""
DATASET=""
PYTHON_BIN=""
CONFIG_PATH=""

usage() {
  cat <<'EOF'
Usage: scripts/run_pipeline.sh [OPTIONS]

Run the end-to-end Taenia solium adhesome extraction and analysis pipeline:
  1. Raw BLAST hit/HSP & DB metrics extraction (src/prepare_raw_metrics.py) -> data/raw/<dataset>/
  2. Adhesome analysis suite (analysis/*.py)                                -> data/analysis/<dataset>/
  3. Optional transcriptomic suite + genomic/transcriptomic cross-reference -> data/analysis/<dataset>/crossover/

Options:
  --demo                        Run end-to-end on the reduced demo dataset in data/demo/
                                (writes outputs to data/raw/demo and data/analysis/demo)
  --genome-hits <path>          Genomic homology search output: BLASTX XML (-outfmt 5) or
                                MMseqs2 TSV (--format-mode 4/0); required unless --demo
  --genome-xml <path>           Alias for --genome-hits (accepts BLASTX XML or MMseqs2 TSV)
  --transcriptome-hits <path>   Optional transcriptomic BLASTX XML (-outfmt 5) or MMseqs2 TSV
  --transcriptome-xml <path>    Alias for --transcriptome-hits (accepts BLASTX XML or MMseqs2 TSV)
  --db-fasta <path>             Optional reference protein FASTA for DB normalization counts
  --gff3 <path>                 Optional coordinate-matched WBPS18 GFF3 for Phase B2 gene-model
                                reconciliation of genomic homology intervals
  --dataset <name>              Dataset output subdirectory name (default: 'demo' for --demo,
                                otherwise 'custom')
  --python <executable>         Python interpreter to use (default: ./.venv/bin/python if present,
                                else python3)
  --config <path>               Optional JSON pipeline config path (default: config/parameters.json)
  -h, --help                    Show this help message and exit

Examples:
  scripts/run_pipeline.sh --demo
  scripts/run_pipeline.sh \
    --genome-xml data/raw/blast_xml/genome_mexico_blastx.xml \
    --transcriptome-xml data/raw/blast_xml/transcriptome_CDS_blastx.xml \
    --db-fasta data/raw/adhesin_reference_unique.fasta \
    --dataset mexico_larval
  scripts/run_pipeline.sh \
    --genome-hits data/raw/mmseqs_tsv/genome_mexico_mmseqs.tsv \
    --transcriptome-hits data/raw/mmseqs_tsv/transcriptome_CDS_mmseqs.tsv \
    --db-fasta data/raw/adhesin_reference_unique.fasta \
    --dataset mexico_mmseqs
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --demo)
      DEMO_MODE=1
      shift
      ;;
    --genome-xml|--genome-hits)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      GENOME_XML="$2"
      shift 2
      ;;
    --transcriptome-xml|--transcriptome-hits)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      TRANSCRIPTOME_XML="$2"
      shift 2
      ;;
    --db-fasta)
      [[ $# -ge 2 ]] || { echo "Error: --db-fasta requires a file path." >&2; exit 1; }
      DB_FASTA="$2"
      shift 2
      ;;
    --gff3)
      [[ $# -ge 2 ]] || { echo "Error: --gff3 requires a file path." >&2; exit 1; }
      GFF3_PATH="$2"
      shift 2
      ;;
    --dataset)
      [[ $# -ge 2 ]] || { echo "Error: --dataset requires a name." >&2; exit 1; }
      DATASET="$2"
      shift 2
      ;;
    --python)
      [[ $# -ge 2 ]] || { echo "Error: --python requires an executable path or name." >&2; exit 1; }
      PYTHON_BIN="$2"
      shift 2
      ;;
    --config)
      [[ $# -ge 2 ]] || { echo "Error: --config requires a file path." >&2; exit 1; }
      CONFIG_PATH="$2"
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

if [[ "${DEMO_MODE}" -eq 1 ]]; then
  GENOME_XML="${GENOME_XML:-${REPO_ROOT}/data/demo/blastx_genome_demo.xml}"
  TRANSCRIPTOME_XML="${TRANSCRIPTOME_XML:-${REPO_ROOT}/data/demo/blastx_transcriptome_demo.xml}"
  DB_FASTA="${DB_FASTA:-${REPO_ROOT}/data/demo/reference_adhesins_demo.fasta}"
  DATASET="${DATASET:-demo}"
else
  DATASET="${DATASET:-custom}"
fi

if [[ -z "${GENOME_XML}" ]]; then
  echo "Error: Provide --demo or --genome-hits / --genome-xml <path>." >&2
  usage >&2
  exit 1
fi

if [[ ! -f "${GENOME_XML}" ]]; then
  echo "Error: Genome BLASTX XML / MMseqs2 TSV file not found: ${GENOME_XML}" >&2
  exit 1
fi

if [[ -n "${TRANSCRIPTOME_XML}" && ! -f "${TRANSCRIPTOME_XML}" ]]; then
  echo "Error: Transcriptome BLASTX XML / MMseqs2 TSV file not found: ${TRANSCRIPTOME_XML}" >&2
  exit 1
fi

if [[ -n "${DB_FASTA}" && ! -f "${DB_FASTA}" ]]; then
  echo "Error: Reference DB FASTA file not found: ${DB_FASTA}" >&2
  exit 1
fi

if [[ -n "${GFF3_PATH}" && ! -f "${GFF3_PATH}" ]]; then
  echo "Error: GFF3 annotation file not found: ${GFF3_PATH}" >&2
  exit 1
fi

if [[ -z "${PYTHON_BIN}" ]]; then
  if [[ -x "${REPO_ROOT}/.venv/bin/python" ]]; then
    PYTHON_BIN="${REPO_ROOT}/.venv/bin/python"
  else
    PYTHON_BIN="python3"
  fi
fi

if ! command -v "${PYTHON_BIN}" >/dev/null 2>&1; then
  echo "Error: Python interpreter '${PYTHON_BIN}' not found." >&2
  exit 1
fi

if [[ -z "${CONFIG_PATH}" && -f "${REPO_ROOT}/config/parameters.json" ]]; then
  CONFIG_PATH="${REPO_ROOT}/config/parameters.json"
fi

RAW_DIR="${REPO_ROOT}/data/raw/${DATASET}"
ANALYSIS_DIR="${REPO_ROOT}/data/analysis/${DATASET}"

mkdir -p "${RAW_DIR}" "${ANALYSIS_DIR}"

run_xml_suite() {
  local label="$1"
  local profile="$2"
  local xml_file="$3"
  local raw_out="$4"
  local analysis_out="$5"

  mkdir -p "${raw_out}" "${analysis_out}"

  echo ""
  echo "========================================================================"
  echo "[run_pipeline] Processing ${label} homology hits (profile: ${profile})"
  echo "  Input hits   : ${xml_file}"
  echo "  Raw output   : ${raw_out}"
  echo "  Analysis out : ${analysis_out}"
  echo "========================================================================"

  # Prevent stale normalization tables from leaking across reruns without --db-fasta
  if [[ -z "${DB_FASTA}" ]]; then
    rm -f "${raw_out}/db_protein_counts.csv"
  fi

  local raw_cmd=(
    "${PYTHON_BIN}" "${REPO_ROOT}/src/prepare_raw_metrics.py"
    --input "${xml_file}"
    --output-dir "${raw_out}"
  )
  if [[ -n "${DB_FASTA}" ]]; then
    raw_cmd+=(--db-fasta "${DB_FASTA}")
  fi
  if [[ -n "${CONFIG_PATH}" ]]; then
    raw_cmd+=(--config "${CONFIG_PATH}")
  fi
  echo "[run_pipeline] Step 1/8 (${label}): prepare_raw_metrics.py"
  "${raw_cmd[@]}"

  local cfg_args=()
  if [[ -n "${CONFIG_PATH}" ]]; then
    cfg_args=(--config "${CONFIG_PATH}")
  fi

  echo "[run_pipeline] Step 2/8 (${label}): count_hits_and_hsps.py"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/count_hits_and_hsps.py" \
    --input "${xml_file}" \
    --output-dir "${analysis_out}" \
    ${cfg_args[@]+"${cfg_args[@]}"}

  echo "[run_pipeline] Step 3/8 (${label}): filter_hsps.py (--profile ${profile})"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/filter_hsps.py" \
    --input "${xml_file}" \
    --output "${analysis_out}/filtered_hsps.csv" \
    --unique-totals-output "${analysis_out}/filtered_unique_totals.json" \
    --profile "${profile}" \
    ${cfg_args[@]+"${cfg_args[@]}"}

  echo "[run_pipeline] Step 4/8 (${label}): count_best_hsp.py (--profile ${profile})"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/count_best_hsp.py" \
    --input "${xml_file}" \
    --output "${analysis_out}/best_hsps.csv" \
    --records-output "${analysis_out}/best_hsp_records.csv" \
    --profile "${profile}" \
    ${cfg_args[@]+"${cfg_args[@]}"}

  local summary_cmd=(
    "${PYTHON_BIN}" "${REPO_ROOT}/analysis/summarize_adhesome.py"
    --hit-ids "${analysis_out}/hit_ids.csv"
    --total-hsps "${analysis_out}/total_hsps.csv"
    --filtered-hsps "${analysis_out}/filtered_hsps.csv"
    --unique-totals "${raw_out}/raw_unique_totals.json" "${analysis_out}/filtered_unique_totals.json"
    --require-complete-totals
    --output "${analysis_out}/adhesome_summary.csv"
  )
  if [[ -n "${DB_FASTA}" && -f "${raw_out}/db_protein_counts.csv" ]]; then
    summary_cmd+=(--db-counts "${raw_out}/db_protein_counts.csv")
  fi
  if [[ -n "${CONFIG_PATH}" ]]; then
    summary_cmd+=(--config "${CONFIG_PATH}")
  fi
  echo "[run_pipeline] Step 5/8 (${label}): summarize_adhesome.py"
  "${summary_cmd[@]}"

  echo "[run_pipeline] Step 6/8 (${label}): cluster_loci.py (--profile ${profile})"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/cluster_loci.py" \
    --input "${xml_file}" \
    --output-dir "${analysis_out}/loci" \
    --profile "${profile}" \
    ${cfg_args[@]+"${cfg_args[@]}"}

  echo "[run_pipeline] Step 7/8 (${label}): extract_multifasta_windows.py (--profile ${profile})"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/extract_multifasta_windows.py" \
    --input "${xml_file}" \
    --output-dir "${analysis_out}/multifasta_windows" \
    --profile "${profile}" \
    ${cfg_args[@]+"${cfg_args[@]}"}

  echo "[run_pipeline] Step 8/8 (${label}): extract_coordinates.py (--profile ${profile})"
  rm -rf "${analysis_out}/coordinates"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/extract_coordinates.py" \
    --input "${xml_file}" \
    --output-dir "${analysis_out}/coordinates" \
    --profile "${profile}" \
    ${cfg_args[@]+"${cfg_args[@]}"}
}

echo "[run_pipeline] Dataset      : ${DATASET}"
echo "[run_pipeline] Python       : ${PYTHON_BIN}"
echo "[run_pipeline] Config       : ${CONFIG_PATH:-<defaults>}"
if [[ -n "${DB_FASTA}" ]]; then
  echo "[run_pipeline] Reference DB : ${DB_FASTA}"
fi

run_xml_suite \
  "genome" \
  "genome" \
  "${GENOME_XML}" \
  "${RAW_DIR}/genome" \
  "${ANALYSIS_DIR}/genome"

rm -rf "${ANALYSIS_DIR}/genome/gff3_reconciliation"
if [[ -n "${GFF3_PATH}" ]]; then
  echo ""
  echo "========================================================================"
  echo "[run_pipeline] Phase B2: Reconciling genomic intervals against GFF3"
  echo "========================================================================"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/reconcile_gff3_loci.py" \
    --loci "${ANALYSIS_DIR}/genome/loci/loci.csv" \
    --gff3 "${GFF3_PATH}" \
    --output-dir "${ANALYSIS_DIR}/genome/gff3_reconciliation"
fi

rm -rf "${ANALYSIS_DIR}/crossover"
if [[ -n "${TRANSCRIPTOME_XML}" ]]; then
  run_xml_suite \
    "transcriptome" \
    "transcriptome" \
    "${TRANSCRIPTOME_XML}" \
    "${RAW_DIR}/transcriptome" \
    "${ANALYSIS_DIR}/transcriptome"

  echo ""
  echo "========================================================================"
  echo "[run_pipeline] Cross-referencing genomic and transcriptomic hits"
  echo "========================================================================"
  "${PYTHON_BIN}" "${REPO_ROOT}/analysis/cross_genomic_transcriptomic.py" \
    --genomic-dir "${ANALYSIS_DIR}/genome/coordinates" \
    --transcriptomic-dir "${ANALYSIS_DIR}/transcriptome/coordinates" \
    --output-dir "${ANALYSIS_DIR}/crossover"
fi

echo ""
echo "[run_pipeline] Pipeline completed successfully!"
echo "  Raw outputs      : ${RAW_DIR}"
echo "  Analysis outputs : ${ANALYSIS_DIR}"
