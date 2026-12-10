#!/usr/bin/env bash
# Download public Taenia solium genome assemblies and larval transcriptome FASTAs
# used in Landa et al. (2025) into data/raw/.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

OUT_DIR="${REPO_ROOT}/data/raw"
FETCH_GENOMES=0
FETCH_TRANSCRIPTOME=0
FETCH_UNIPROT_INFO=0
DRY_RUN=0

usage() {
  cat <<'EOF'
Usage: scripts/download_data.sh [OPTIONS]

Download and decompress the public Taenia solium genomic and transcriptomic
input FASTA files logged in data/datasets.json into data/raw/.

Options:
  --all                 Download all 3 public NCBI genomes and both WormBase
                        ParaSite WBPS18 transcriptome FASTAs (CDS & mRNA)
  --genomes             Download the 3 public NCBI T. solium genome assemblies:
                          - Mexico        (GCA_001870725.1)
                          - Huancayo      (GCA_002082475.1)
                          - Puno/Huancayo (GCA_002221735.1)
  --transcriptome       Download WormBase ParaSite WBPS18 PRJNA170813 larval
                        transcriptome FASTAs (CDS_transcripts.fa & mRNA_transcripts.fa)
  --uniprot-urls        Print verified UniProtKB archive URLs (Swiss-Prot 2024_05
                        & TrEMBL 2024_03) and CD-HIT/deduplication commands
  -o, --output-dir DIR  Base output directory (default: data/raw)
  --dry-run             Print URLs and target paths without downloading
  -h, --help            Show this help message and exit

Note on the Chinese genome assembly (Hou et al., 2009):
  This assembly is not deposited under a public NCBI GenBank or ENA accession.
  Place it manually at data/raw/genomes/china_genome.fna if available.
EOF
}

if [[ $# -eq 0 ]]; then
  usage
  exit 1
fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --all)
      FETCH_GENOMES=1
      FETCH_TRANSCRIPTOME=1
      shift
      ;;
    --genomes)
      FETCH_GENOMES=1
      shift
      ;;
    --transcriptome)
      FETCH_TRANSCRIPTOME=1
      shift
      ;;
    --uniprot-urls)
      FETCH_UNIPROT_INFO=1
      shift
      ;;
    -o|--output-dir)
      [[ $# -ge 2 ]] || { echo "Error: $1 requires a directory path." >&2; exit 1; }
      OUT_DIR="$2"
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

download_and_gunzip() {
  local url="$1"
  local dest_fa="$2"
  local dest_gz="${dest_fa}.gz"

  if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "[dry-run] GET ${url}"
    echo "          ->  ${dest_fa}"
    return 0
  fi

  mkdir -p "$(dirname "${dest_fa}")"
  if [[ -f "${dest_fa}" ]]; then
    echo "[download_data] Already exists, skipping: ${dest_fa}"
    return 0
  fi

  echo "[download_data] Downloading: ${url}"
  if command -v curl >/dev/null 2>&1; then
    curl -fL --retry 3 --progress-bar "${url}" -o "${dest_gz}"
  elif command -v wget >/dev/null 2>&1; then
    wget -q --show-progress -O "${dest_gz}" "${url}"
  else
    echo "Error: Neither 'curl' nor 'wget' is installed." >&2
    exit 1
  fi

  echo "[download_data] Decompressing -> ${dest_fa}"
  gunzip -f "${dest_gz}"
}

if [[ "${FETCH_GENOMES}" -eq 1 ]]; then
  echo "=== Public NCBI Taenia solium Genome Assemblies ==="
  download_and_gunzip \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/870/725/GCA_001870725.1_MEX_genome_complete.1-6-13/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.fna.gz" \
    "${OUT_DIR}/genomes/mexico_GCA_001870725.1.fna"

  download_and_gunzip \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/082/475/GCA_002082475.1_Taenia_v01/GCA_002082475.1_Taenia_v01_genomic.fna.gz" \
    "${OUT_DIR}/genomes/huancayo_GCA_002082475.1.fna"

  download_and_gunzip \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/221/735/GCA_002221735.1_solium_assembly_v2.54/GCA_002221735.1_solium_assembly_v2.54_genomic.fna.gz" \
    "${OUT_DIR}/genomes/puno_huancayo_GCA_002221735.1.fna"

  echo ""
  echo "Note: The Chinese assembly (Hou et al., 2009) has no public NCBI/ENA accession;"
  echo "      place it manually at ${OUT_DIR}/genomes/china_genome.fna if available."
fi

if [[ "${FETCH_TRANSCRIPTOME}" -eq 1 ]]; then
  echo ""
  echo "=== WormBase ParaSite WBPS18 Larval Transcriptome (PRJNA170813) ==="
  download_and_gunzip \
    "https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa.gz" \
    "${OUT_DIR}/transcriptome/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa"

  download_and_gunzip \
    "https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa.gz" \
    "${OUT_DIR}/transcriptome/taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa"
fi

if [[ "${FETCH_UNIPROT_INFO}" -eq 1 ]]; then
  cat <<'EOF'

=== UniProtKB Adhesin Reference Library Sources ===
Archived releases cited in Landa et al. (2025):
  - UniProtKB/Swiss-Prot 2024_05:
    https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_05/knowledgebase/uniprot_sprot-only2024_05.tar.gz
  - UniProtKB/TrEMBL 2024_03 (large archive, >100 GB):
    https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_03/knowledgebase/knowledgebase2024_03.tar.gz

Alternatively, query UniProtKB interactively or via the REST API:
  https://www.uniprot.org/uniprotkb
  https://rest.uniprot.org/uniprotkb/stream

See data/datasets.json and data/README.md for the exact protein_name keywords,
Pfam accessions (PF00041, PF05720, PF07675), CD-HIT v4.8.1 (-c 0.90) step,
and src/prepare_reference_db.py deduplication command.
EOF
fi

echo ""
echo "[download_data] Done."
