#!/usr/bin/env bash
# Reproducible ENA FASTQ download and decoy-aware Salmon quantification
# for independent within-study Taenia solium RNA-seq projects (Phase B4).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

MANIFEST="${REPO_ROOT}/data/rnaseq_manifest.json"
PROJECT="all"
RUN_FILTER=""
CDS_FASTA="${REPO_ROOT}/data/raw/transcriptome/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa"
GENOME_FASTA="${REPO_ROOT}/data/raw/wbps18/taenia_solium.PRJNA170813.WBPS18.genomic.fa"
OUTPUT_DIR="${REPO_ROOT}/data/analysis/rnaseq_salmon"
INDEX_DIR=""
FASTQ_DIR=""
THREADS=8
KMER=31
DRY_RUN=0
SKIP_DOWNLOAD=0
REMOVE_FASTQ=0
VERIFY_MD5=0
USE_SRA_TOOLKIT=0
NO_DECOY=0

usage() {
  cat <<'EOF'
Usage: scripts/run_rnaseq_salmon.sh [OPTIONS]

Download verified ENA paired-end Taenia solium RNA-seq runs listed in
data/rnaseq_manifest.json, build a decoy-aware Salmon gentrome index
(WBPS18 CDS transcripts + T. solium genomic decoys), quantify each run
independently with Salmon (--validateMappings --gcBias --seqBias), and
compile per-run mapping QC metadata from aux_info/meta_info.json.

Options:
  --manifest PATH         Path to rnaseq_manifest.json
                          (default: data/rnaseq_manifest.json)
  --project ID            BioProject to process:
                          PRJNA1108604 | PRJNA1218421 | PRJNA733169 | all
                          (default: all)
  --runs SRR1,SRR2        Optional comma-separated list of specific SRR runs
  --cds-fasta PATH        Reference CDS transcripts FASTA (.fa or .fa.gz)
                          (default: data/raw/transcriptome/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa)
  --genome-fasta PATH     Reference genome FASTA (.fa/.fna or .gz) for decoy-aware
                          Salmon gentrome index (coordinate-matched WBPS18 genome)
                          (default: data/raw/wbps18/taenia_solium.PRJNA170813.WBPS18.genomic.fa)
  --no-decoy              Build CDS-only Salmon index without genomic decoys
  --index-dir PATH        Salmon index directory
                          (default: <output-dir>/salmon_index_decoy)
  --fastq-dir PATH        Directory for downloaded paired FASTQ files
                          (default: <output-dir>/fastq)
  -o, --output-dir PATH   Base output directory
                          (default: data/analysis/rnaseq_salmon)
  -t, --threads INT       CPU threads for Salmon index & quant (default: 8)
  -k, --kmer INT          Salmon k-mer length (default: 31)
  --dry-run               Print planned index, download, and quant commands only
  --skip-download         Assume paired FASTQs already exist in --fastq-dir
  --remove-fastq          Delete paired FASTQ files for a run after quant.sf succeeds
  --verify-md5            Verify downloaded FASTQ MD5 checksums against manifest
  --use-sra-toolkit       Fallback downloader using prefetch + fasterq-dump
                          instead of direct resumable curl from ENA
  -h, --help              Show this help message and exit

Environment variables:
  SALMON_BIN              Explicit path to salmon binary (highest priority)
  PYTHON_BIN              Explicit path to python binary for manifest parsing
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --manifest)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      MANIFEST="$2"
      shift 2
      ;;
    --project)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a project ID." >&2; exit 1; }
      PROJECT="$2"
      shift 2
      ;;
    --runs)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a comma-separated run list." >&2; exit 1; }
      RUN_FILTER="$2"
      shift 2
      ;;
    --cds-fasta)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      CDS_FASTA="$2"
      shift 2
      ;;
    --genome-fasta)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a file path." >&2; exit 1; }
      GENOME_FASTA="$2"
      shift 2
      ;;
    --no-decoy)
      NO_DECOY=1
      shift
      ;;
    --index-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      INDEX_DIR="$2"
      shift 2
      ;;
    --fastq-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      FASTQ_DIR="$2"
      shift 2
      ;;
    -o|--output-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      OUTPUT_DIR="$2"
      shift 2
      ;;
    -t|--threads)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an integer." >&2; exit 1; }
      THREADS="$2"
      shift 2
      ;;
    -k|--kmer)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires an integer." >&2; exit 1; }
      KMER="$2"
      shift 2
      ;;
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    --skip-download)
      SKIP_DOWNLOAD=1
      shift
      ;;
    --remove-fastq)
      REMOVE_FASTQ=1
      shift
      ;;
    --verify-md5)
      VERIFY_MD5=1
      shift
      ;;
    --use-sra-toolkit)
      USE_SRA_TOOLKIT=1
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

case "${PROJECT}" in
  all|PRJNA1108604|PRJNA1218421|PRJNA733169) ;;
  *)
    echo "Error: --project must be one of PRJNA1108604, PRJNA1218421, PRJNA733169, or all (got '${PROJECT}')." >&2
    exit 1
    ;;
esac

if [[ ! -f "${MANIFEST}" ]]; then
  echo "Error: Manifest not found: ${MANIFEST}" >&2
  exit 1
fi

if [[ -z "${INDEX_DIR}" ]]; then
  if [[ "${NO_DECOY}" -eq 1 ]]; then
    INDEX_DIR="${OUTPUT_DIR}/salmon_index_cds"
  else
    INDEX_DIR="${OUTPUT_DIR}/salmon_index_decoy"
  fi
fi

if [[ -z "${FASTQ_DIR}" ]]; then
  FASTQ_DIR="${OUTPUT_DIR}/fastq"
fi
QUANT_DIR="${OUTPUT_DIR}/quant"

resolve_python() {
  if [[ -n "${PYTHON_BIN:-}" && -x "${PYTHON_BIN}" ]]; then
    echo "${PYTHON_BIN}"
  elif [[ -x "${REPO_ROOT}/.venv/bin/python" ]]; then
    echo "${REPO_ROOT}/.venv/bin/python"
  elif command -v python3 >/dev/null 2>&1; then
    command -v python3
  elif command -v python >/dev/null 2>&1; then
    command -v python
  else
    echo "Error: Python interpreter not found (set PYTHON_BIN or install python3)." >&2
    exit 1
  fi
}

resolve_salmon() {
  if [[ -n "${SALMON_BIN:-}" && -x "${SALMON_BIN}" ]]; then
    echo "${SALMON_BIN}"
    return 0
  fi
  if command -v salmon >/dev/null 2>&1; then
    command -v salmon
    return 0
  fi
  local candidate
  for candidate in \
    "${HOME}/anaconda3/envs/adhesome-quant/bin/salmon" \
    "${HOME}/miniconda3/envs/adhesome-quant/bin/salmon" \
    "${HOME}/mambaforge/envs/adhesome-quant/bin/salmon"
  do
    if [[ -x "${candidate}" ]]; then
      echo "${candidate}"
      return 0
    fi
  done
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "salmon"
    return 0
  fi
  echo "Error: salmon binary not found. Set SALMON_BIN, add salmon to PATH, or install into \$HOME/anaconda3/envs/adhesome-quant." >&2
  exit 1
}

PYTHON_EXE="$(resolve_python)"
SALMON_EXE="$(resolve_salmon)"

echo "[run_rnaseq_salmon] Manifest:    ${MANIFEST}"
echo "[run_rnaseq_salmon] Project:     ${PROJECT}"
echo "[run_rnaseq_salmon] Salmon:      ${SALMON_EXE}"
echo "[run_rnaseq_salmon] Output dir:  ${OUTPUT_DIR}"
echo "[run_rnaseq_salmon] Index dir:   ${INDEX_DIR}"
echo "[run_rnaseq_salmon] FASTQ dir:   ${FASTQ_DIR}"
echo "[run_rnaseq_salmon] Threads:     ${THREADS}"

cat_fasta_stream() {
  local fpath="$1"
  if [[ "${fpath}" == *.gz ]]; then
    gzip -dc "${fpath}"
  else
    cat "${fpath}"
  fi
}

INDEX_REBUILT=0

compute_sha256() {
  local fpath="$1"
  "${PYTHON_EXE}" - "${fpath}" <<'PY'
import hashlib
import sys
from pathlib import Path

p = Path(sys.argv[1])
h = hashlib.sha256()
with p.open("rb") as fh:
    for chunk in iter(lambda: fh.read(1024 * 1024), b""):
        h.update(chunk)
print(h.hexdigest())
PY
}

get_salmon_version() {
  if [[ "${DRY_RUN}" -eq 1 && ! -x "${SALMON_EXE}" ]]; then
    echo "dry-run"
    return 0
  fi
  "${SALMON_EXE}" --version 2>&1 | head -n 1 | tr -d '\r'
}

check_index_manifest_matches() {
  local manifest_json="$1"
  local cds_sha="$2"
  local genome_sha="$3"
  local decoy_mode="$4"
  local kmer="$5"
  local salmon_ver="$6"
  [[ -f "${manifest_json}" ]] || return 1
  "${PYTHON_EXE}" - "${manifest_json}" "${cds_sha}" "${genome_sha}" "${decoy_mode}" "${kmer}" "${salmon_ver}" <<'PY'
import json
import sys
from pathlib import Path

mpath, cds_sha, genome_sha, decoy_mode, kmer, salmon_ver = sys.argv[1:7]
try:
    data = json.loads(Path(mpath).read_text(encoding="utf-8"))
except Exception:
    sys.exit(1)

expected_genome = genome_sha if genome_sha else None
ok = (
    data.get("cds_fasta_sha256") == cds_sha
    and data.get("genome_decoy_fasta_sha256") == expected_genome
    and data.get("decoy_mode") == decoy_mode
    and int(data.get("kmer", -1)) == int(kmer)
    and data.get("salmon_version") == salmon_ver
)
sys.exit(0 if ok else 1)
PY
}

write_index_manifest() {
  local manifest_json="$1"
  local cds_path="$2"
  local cds_sha="$3"
  local genome_path="$4"
  local genome_sha="$5"
  local decoy_mode="$6"
  local kmer="$7"
  local salmon_ver="$8"
  "${PYTHON_EXE}" - "${manifest_json}" "${cds_path}" "${cds_sha}" "${genome_path}" "${genome_sha}" "${decoy_mode}" "${kmer}" "${salmon_ver}" <<'PY'
import datetime
import json
import sys
from pathlib import Path

mpath, cds_path, cds_sha, genome_path, genome_sha, decoy_mode, kmer, salmon_ver = sys.argv[1:9]
payload = {
    "schema_version": "1.0.0",
    "cds_fasta": str(Path(cds_path).resolve()),
    "cds_fasta_sha256": cds_sha,
    "decoy_mode": decoy_mode,
    "genome_decoy_fasta": str(Path(genome_path).resolve()) if genome_path else None,
    "genome_decoy_fasta_sha256": genome_sha if genome_sha else None,
    "kmer": int(kmer),
    "salmon_version": salmon_ver,
    "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
}
Path(mpath).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
PY
}

verify_existing_quant_complete() {
  local run_quant_dir="$1"
  local index_manifest_json="$2"
  local quant_sf="${run_quant_dir}/quant.sf"
  local meta_json="${run_quant_dir}/aux_info/meta_info.json"
  local run_idx_manifest="${run_quant_dir}/index_manifest.json"
  [[ -s "${quant_sf}" && -s "${meta_json}" ]] || return 1
  "${PYTHON_EXE}" - "${meta_json}" "${index_manifest_json}" "${run_idx_manifest}" <<'PY'
import json
import sys
from pathlib import Path

meta_path = Path(sys.argv[1])
idx_manifest_path = Path(sys.argv[2])
run_idx_manifest_path = Path(sys.argv[3])

try:
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
except Exception:
    sys.exit(1)

has_mapping = (
    meta.get("percent_mapped") is not None
    or (meta.get("num_processed") is not None and meta.get("num_mapped") is not None)
)
if not has_mapping:
    sys.exit(1)

if idx_manifest_path.is_file():
    if not run_idx_manifest_path.is_file():
        sys.exit(1)
    try:
        idx_m = json.loads(idx_manifest_path.read_text(encoding="utf-8"))
        run_m = json.loads(run_idx_manifest_path.read_text(encoding="utf-8"))
    except Exception:
        sys.exit(1)
    for k in ("cds_fasta_sha256", "genome_decoy_fasta_sha256", "decoy_mode", "kmer", "salmon_version"):
        if idx_m.get(k) != run_m.get(k):
            sys.exit(1)

sys.exit(0)
PY
}

build_salmon_index() {
  local index_manifest="${INDEX_DIR}/index_manifest.json"
  local decoy_mode="decoy_aware"
  if [[ "${NO_DECOY}" -eq 1 ]]; then
    decoy_mode="cds_only"
  fi

  if [[ "${DRY_RUN}" -eq 1 ]]; then
    if [[ "${NO_DECOY}" -eq 1 ]]; then
      echo "[dry-run] \"${SALMON_EXE}\" index -t \"${CDS_FASTA}\" -i \"${INDEX_DIR}\" -k ${KMER} -p ${THREADS}"
    else
      echo "[dry-run] Extract decoy names from \"${GENOME_FASTA}\" -> \"${INDEX_DIR}/decoys.txt\""
      echo "[dry-run] Build gentrome (CDS + genome) -> \"${INDEX_DIR}/gentrome.fa\""
      echo "[dry-run] \"${SALMON_EXE}\" index -t \"${INDEX_DIR}/gentrome.fa\" -d \"${INDEX_DIR}/decoys.txt\" -i \"${INDEX_DIR}\" -k ${KMER} -p ${THREADS}"
    fi
    echo "[dry-run] Write SHA-256 index provenance manifest -> \"${index_manifest}\""
    return 0
  fi

  if [[ ! -f "${CDS_FASTA}" ]]; then
    echo "Error: CDS FASTA not found: ${CDS_FASTA}" >&2
    exit 1
  fi
  if [[ "${NO_DECOY}" -eq 0 && ! -f "${GENOME_FASTA}" ]]; then
    echo "Error: Coordinate-matched genome FASTA for decoy-aware Salmon index not found: ${GENOME_FASTA}" >&2
    echo "       Pass --genome-fasta PATH or --no-decoy to build a CDS-only index." >&2
    exit 1
  fi

  local cds_sha
  cds_sha="$(compute_sha256 "${CDS_FASTA}")"
  local genome_sha=""
  local genome_path_for_manifest=""
  if [[ "${NO_DECOY}" -eq 0 ]]; then
    genome_sha="$(compute_sha256 "${GENOME_FASTA}")"
    genome_path_for_manifest="${GENOME_FASTA}"
  fi
  local salmon_ver
  salmon_ver="$(get_salmon_version)"

  if [[ -f "${INDEX_DIR}/info.json" || -f "${INDEX_DIR}/complete_ref_lens.bin" ]]; then
    if check_index_manifest_matches "${index_manifest}" "${cds_sha}" "${genome_sha}" "${decoy_mode}" "${KMER}" "${salmon_ver}"; then
      echo "[run_rnaseq_salmon] Verified Salmon index & index_manifest.json match (SHA-256 + Salmon version), reusing: ${INDEX_DIR}"
      return 0
    fi
    echo "[run_rnaseq_salmon] Warning: Existing index at ${INDEX_DIR} lacks a matching index_manifest.json (stale CDS/decoy/kmer/Salmon version); rebuilding index." >&2
  fi

  mkdir -p "${INDEX_DIR}"
  INDEX_REBUILT=1

  if [[ "${NO_DECOY}" -eq 1 ]]; then
    echo "[run_rnaseq_salmon] Building CDS-only Salmon index at ${INDEX_DIR}..."
    "${SALMON_EXE}" index \
      -t "${CDS_FASTA}" \
      -i "${INDEX_DIR}" \
      -k "${KMER}" \
      -p "${THREADS}"
  else
    local decoys_txt="${INDEX_DIR}/decoys.txt"
    local gentrome_fa="${INDEX_DIR}/gentrome.fa"

    echo "[run_rnaseq_salmon] Extracting genomic decoy headers -> ${decoys_txt}"
    cat_fasta_stream "${GENOME_FASTA}" | grep '^>' | cut -d ' ' -f 1 | sed 's/^>//' > "${decoys_txt}"

    echo "[run_rnaseq_salmon] Concatenating CDS + genome into gentrome -> ${gentrome_fa}"
    cat_fasta_stream "${CDS_FASTA}" > "${gentrome_fa}"
    cat_fasta_stream "${GENOME_FASTA}" >> "${gentrome_fa}"

    echo "[run_rnaseq_salmon] Building decoy-aware Salmon index at ${INDEX_DIR}..."
    "${SALMON_EXE}" index \
      -t "${gentrome_fa}" \
      -d "${decoys_txt}" \
      -i "${INDEX_DIR}" \
      -k "${KMER}" \
      -p "${THREADS}"

    rm -f "${gentrome_fa}"
  fi

  write_index_manifest "${index_manifest}" "${CDS_FASTA}" "${cds_sha}" "${genome_path_for_manifest}" "${genome_sha}" "${decoy_mode}" "${KMER}" "${salmon_ver}"
  echo "[run_rnaseq_salmon] Wrote index provenance manifest -> ${index_manifest}"
}

download_file_ena() {
  local https_url="$1"
  local ftp_path="$2"
  local dest="$3"
  local expected_md5="$4"

  if [[ -s "${dest}" && "${VERIFY_MD5}" -eq 0 ]]; then
    echo "[run_rnaseq_salmon] FASTQ already exists, skipping download: ${dest}"
    return 0
  fi

  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "[dry-run] curl -fL -C - --retry 5 --retry-delay 5 \"${https_url}\" -o \"${dest}\""
    return 0
  fi

  mkdir -p "$(dirname "${dest}")"

  if [[ ! -s "${dest}" ]]; then
    echo "[run_rnaseq_salmon] Downloading ${https_url} -> ${dest}"
    if ! curl -fL -C - --retry 5 --retry-delay 5 --progress-bar "${https_url}" -o "${dest}"; then
      echo "[run_rnaseq_salmon] HTTPS failed, retrying via FTP: ftp://${ftp_path}" >&2
      curl -fL -C - --retry 5 --retry-delay 5 --progress-bar "ftp://${ftp_path}" -o "${dest}"
    fi
  fi

  if [[ "${VERIFY_MD5}" -eq 1 && -n "${expected_md5}" ]]; then
    if command -v md5sum >/dev/null 2>&1; then
      local actual_md5
      actual_md5="$(md5sum "${dest}" | awk '{print $1}')"
      if [[ "${actual_md5}" != "${expected_md5}" ]]; then
        echo "Error: MD5 mismatch for ${dest}: expected ${expected_md5}, got ${actual_md5}" >&2
        exit 1
      fi
      echo "[run_rnaseq_salmon] MD5 verified: ${dest}"
    else
      echo "[run_rnaseq_salmon] Warning: md5sum unavailable; skipping MD5 check for ${dest}" >&2
    fi
  fi
}

download_run_sra_toolkit() {
  local srr="$1"
  local r1="$2"
  local r2="$3"

  if [[ -s "${r1}" && -s "${r2}" ]]; then
    echo "[run_rnaseq_salmon] FASTQs already exist, skipping SRA toolkit download: ${srr}"
    return 0
  fi

  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "[dry-run] prefetch \"${srr}\" -O \"${FASTQ_DIR}/sra_cache\" && fasterq-dump \"${FASTQ_DIR}/sra_cache/${srr}\" --split-files -e ${THREADS} -O \"${FASTQ_DIR}/${srr}\" && gzip -f \"${FASTQ_DIR}/${srr}/${srr}_1.fastq\" \"${FASTQ_DIR}/${srr}/${srr}_2.fastq\""
    return 0
  fi

  command -v prefetch >/dev/null 2>&1 || { echo "Error: prefetch not found in PATH." >&2; exit 1; }
  command -v fasterq-dump >/dev/null 2>&1 || { echo "Error: fasterq-dump not found in PATH." >&2; exit 1; }

  local sra_cache="${FASTQ_DIR}/sra_cache"
  local run_fq_dir="${FASTQ_DIR}/${srr}"
  mkdir -p "${sra_cache}" "${run_fq_dir}"
  prefetch "${srr}" -O "${sra_cache}"
  fasterq-dump "${sra_cache}/${srr}" --split-files -e "${THREADS}" -O "${run_fq_dir}"
  gzip -f "${run_fq_dir}/${srr}_1.fastq" "${run_fq_dir}/${srr}_2.fastq"
}

write_qc_summary() {
  local qc_tsv="${OUTPUT_DIR}/salmon_qc_summary.tsv"
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "[dry-run] Compile aux_info/meta_info.json QC summary -> ${qc_tsv}"
    return 0
  fi

  "${PYTHON_EXE}" - "${MANIFEST}" "${QUANT_DIR}" "${qc_tsv}" <<'PY'
import csv
import json
import sys
from pathlib import Path

manifest_path = Path(sys.argv[1])
quant_dir = Path(sys.argv[2])
out_tsv = Path(sys.argv[3])

manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
runs_by_id = {r["run_accession"]: r for r in manifest.get("runs", [])}

rows = []
for srr, meta in runs_by_id.items():
    meta_json = quant_dir / srr / "aux_info" / "meta_info.json"
    quant_sf = quant_dir / srr / "quant.sf"
    if not meta_json.exists() and not quant_sf.exists():
        continue
    num_processed = ""
    num_mapped = ""
    percent_mapped = ""
    lib_type = ""
    salmon_ver = ""
    if meta_json.exists():
        info = json.loads(meta_json.read_text(encoding="utf-8"))
        num_processed = info.get("num_processed", "")
        num_mapped = info.get("num_mapped", "")
        percent_mapped = info.get("percent_mapped", "")
        if percent_mapped == "" and num_processed and num_mapped != "":
            percent_mapped = round(100.0 * float(num_mapped) / float(num_processed), 4)
        lib_types = info.get("library_types", [])
        lib_type = ";".join(lib_types) if isinstance(lib_types, list) else str(lib_types)
        salmon_ver = info.get("salmon_version", "")
    rows.append({
        "run_accession": srr,
        "bioproject": meta.get("bioproject", ""),
        "condition": meta.get("condition", ""),
        "sample_pair_id": meta.get("sample_pair_id") or "",
        "host_confounding_flag": meta.get("host_confounding_flag", False),
        "analysis_role": meta.get("analysis_role", ""),
        "num_processed": num_processed,
        "num_mapped": num_mapped,
        "percent_mapped": percent_mapped,
        "library_type": lib_type,
        "salmon_version": salmon_ver,
        "quant_sf_exists": quant_sf.exists(),
    })

out_tsv.parent.mkdir(parents=True, exist_ok=True)
fieldnames = [
    "run_accession",
    "bioproject",
    "condition",
    "sample_pair_id",
    "host_confounding_flag",
    "analysis_role",
    "num_processed",
    "num_mapped",
    "percent_mapped",
    "library_type",
    "salmon_version",
    "quant_sf_exists",
]
with out_tsv.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

print(f"[run_rnaseq_salmon] Wrote QC summary ({len(rows)} runs) -> {out_tsv}")
PY
}

# Build Salmon index first
build_salmon_index

# Extract selected runs from manifest
RUN_TABLE="$("${PYTHON_EXE}" - "${MANIFEST}" "${PROJECT}" "${RUN_FILTER}" <<'PY'
import json
import sys
from pathlib import Path

manifest = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
project = sys.argv[2]
run_filter_raw = sys.argv[3].strip()
run_filter = {x.strip() for x in run_filter_raw.split(",") if x.strip()} if run_filter_raw else None

selected = []
for r in manifest.get("runs", []):
    if project != "all" and r.get("bioproject") != project:
        continue
    if run_filter is not None and r.get("run_accession") not in run_filter:
        continue
    selected.append(r)

if not selected:
    print("Error: No runs matched the specified --project / --runs filter.", file=sys.stderr)
    sys.exit(1)

for r in selected:
    cols = [
        r["run_accession"],
        r["bioproject"],
        r["condition"],
        r["fastq_https_r1"],
        r["fastq_ftp_r1"],
        r["fastq_md5_r1"],
        r["fastq_https_r2"],
        r["fastq_ftp_r2"],
        r["fastq_md5_r2"],
    ]
    print("\t".join(cols))
PY
)"

RUN_COUNT=0
while IFS=$'\t' read -r SRR BIOPROJ COND HTTPS_R1 FTP_R1 MD5_R1 HTTPS_R2 FTP_R2 MD5_R2; do
  [[ -n "${SRR}" ]] || continue
  RUN_COUNT=$((RUN_COUNT + 1))
  RUN_FQ_DIR="${FASTQ_DIR}/${SRR}"
  R1_PATH="${RUN_FQ_DIR}/${SRR}_1.fastq.gz"
  R2_PATH="${RUN_FQ_DIR}/${SRR}_2.fastq.gz"
  RUN_QUANT_DIR="${QUANT_DIR}/${SRR}"
  QUANT_SF="${RUN_QUANT_DIR}/quant.sf"

  echo "=== [${RUN_COUNT}] ${SRR} (${BIOPROJ} | ${COND}) ==="

  if [[ "${DRY_RUN}" -eq 0 && "${INDEX_REBUILT}" -eq 0 ]] && verify_existing_quant_complete "${RUN_QUANT_DIR}" "${INDEX_DIR}/index_manifest.json"; then
    echo "[run_rnaseq_salmon] Verified quant.sf, aux_info/meta_info.json, and matching index_manifest.json; skipping run: ${RUN_QUANT_DIR}"
    continue
  fi

  if [[ "${SKIP_DOWNLOAD}" -eq 0 ]]; then
    if [[ "${USE_SRA_TOOLKIT}" -eq 1 ]]; then
      download_run_sra_toolkit "${SRR}" "${R1_PATH}" "${R2_PATH}"
    else
      download_file_ena "${HTTPS_R1}" "${FTP_R1}" "${R1_PATH}" "${MD5_R1}"
      download_file_ena "${HTTPS_R2}" "${FTP_R2}" "${R2_PATH}" "${MD5_R2}"
    fi
  else
    if [[ "${DRY_RUN}" -eq 0 && ( ! -s "${R1_PATH}" || ! -s "${R2_PATH}" ) ]]; then
      echo "Error: --skip-download specified but FASTQs missing for ${SRR}: ${R1_PATH}, ${R2_PATH}" >&2
      exit 1
    fi
  fi

  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "[dry-run] \"${SALMON_EXE}\" quant -i \"${INDEX_DIR}\" -l A -1 \"${R1_PATH}\" -2 \"${R2_PATH}\" --validateMappings --gcBias --seqBias -p ${THREADS} -o \"${RUN_QUANT_DIR}\""
    if [[ "${REMOVE_FASTQ}" -eq 1 ]]; then
      echo "[dry-run] rm -f \"${R1_PATH}\" \"${R2_PATH}\""
    fi
  else
    mkdir -p "${RUN_QUANT_DIR}"
    "${SALMON_EXE}" quant \
      -i "${INDEX_DIR}" \
      -l A \
      -1 "${R1_PATH}" \
      -2 "${R2_PATH}" \
      --validateMappings \
      --gcBias \
      --seqBias \
      -p "${THREADS}" \
      -o "${RUN_QUANT_DIR}"

    if [[ ! -s "${QUANT_SF}" || ! -s "${RUN_QUANT_DIR}/aux_info/meta_info.json" ]]; then
      echo "Error: Salmon did not produce both quant.sf and aux_info/meta_info.json for ${SRR}" >&2
      exit 1
    fi
    if [[ -f "${INDEX_DIR}/index_manifest.json" ]]; then
      cp "${INDEX_DIR}/index_manifest.json" "${RUN_QUANT_DIR}/index_manifest.json"
    fi

    if [[ "${REMOVE_FASTQ}" -eq 1 ]]; then
      echo "[run_rnaseq_salmon] Removing temporary FASTQs for ${SRR}"
      rm -f "${R1_PATH}" "${R2_PATH}"
    fi
  fi
done <<< "${RUN_TABLE}"

write_qc_summary
echo "[run_rnaseq_salmon] Completed processing ${RUN_COUNT} run(s)."
