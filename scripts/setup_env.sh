#!/usr/bin/env bash
# Set up the Python and NCBI BLAST+ environment for taenia-solium-adhesome.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

MODE="conda"
ENV_NAME="taenia-solium-adhesome"
VENV_DIR="${REPO_ROOT}/.venv"

usage() {
  cat <<'EOF'
Usage: scripts/setup_env.sh [OPTIONS]

Configure a reproducible environment for the Taenia solium adhesome pipeline.

Options:
  --mode <conda|venv>   Environment manager to use (default: conda)
  --env-name <name>     Conda environment name (default: taenia-solium-adhesome)
  --venv-dir <path>     Virtualenv path when using --mode venv (default: ./.venv)
  -h, --help            Show this help message and exit

Examples:
  scripts/setup_env.sh
  scripts/setup_env.sh --mode conda --env-name taenia-solium-adhesome
  scripts/setup_env.sh --mode venv --venv-dir .venv
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode)
      [[ $# -ge 2 ]] || { echo "Error: --mode requires an argument." >&2; exit 1; }
      MODE="$2"
      shift 2
      ;;
    --env-name)
      [[ $# -ge 2 ]] || { echo "Error: --env-name requires an argument." >&2; exit 1; }
      ENV_NAME="$2"
      shift 2
      ;;
    --venv-dir)
      [[ $# -ge 2 ]] || { echo "Error: --venv-dir requires an argument." >&2; exit 1; }
      VENV_DIR="$2"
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

case "${MODE}" in
  conda)
    if ! command -v conda >/dev/null 2>&1; then
      echo "Error: 'conda' was not found in PATH. Install Miniconda/Mambaforge or use --mode venv." >&2
      exit 1
    fi

    echo "[setup_env] Configuring Conda channels (defaults, bioconda, conda-forge)..."
    conda config --add channels defaults
    conda config --add channels bioconda
    conda config --add channels conda-forge

    ENV_FILE="${REPO_ROOT}/environment.yml"
    if [[ ! -f "${ENV_FILE}" ]]; then
      echo "Error: Environment specification not found at ${ENV_FILE}" >&2
      exit 1
    fi

    if conda env list | awk '{print $1}' | grep -Fxq "${ENV_NAME}"; then
      echo "[setup_env] Updating existing Conda environment '${ENV_NAME}' from ${ENV_FILE}..."
      conda env update --name "${ENV_NAME}" --file "${ENV_FILE}" --prune
    else
      echo "[setup_env] Creating Conda environment '${ENV_NAME}' from ${ENV_FILE}..."
      conda env create --name "${ENV_NAME}" --file "${ENV_FILE}"
    fi

    echo ""
    echo "[setup_env] Conda environment '${ENV_NAME}' is ready."
    echo "Activate it with:"
    echo "  conda activate ${ENV_NAME}"
    echo "Verify NCBI BLAST+ installation with:"
    echo "  blastx -version && makeblastdb -version"
    ;;

  venv)
    if ! command -v python3 >/dev/null 2>&1; then
      echo "Error: 'python3' was not found in PATH." >&2
      exit 1
    fi

    REQ_FILE="${REPO_ROOT}/requirements.txt"
    if [[ ! -f "${REQ_FILE}" ]]; then
      echo "Error: Requirements file not found at ${REQ_FILE}" >&2
      exit 1
    fi

    echo "[setup_env] Creating Python virtual environment at ${VENV_DIR}..."
    python3 -m venv "${VENV_DIR}"

    echo "[setup_env] Installing Python dependencies from ${REQ_FILE}..."
    "${VENV_DIR}/bin/python" -m pip install --upgrade pip
    "${VENV_DIR}/bin/python" -m pip install -r "${REQ_FILE}"
    "${VENV_DIR}/bin/python" -m pip install --no-deps -e "${REPO_ROOT}"

    echo ""
    echo "[setup_env] Virtual environment is ready."
    echo "Activate it with:"
    echo "  source ${VENV_DIR}/bin/activate"
    if ! command -v blastx >/dev/null 2>&1 || ! command -v makeblastdb >/dev/null 2>&1; then
      echo ""
      echo "Note: NCBI BLAST+ (blastx / makeblastdb) was not detected in PATH."
      echo "If you plan to build BLAST databases or run BLASTX searches locally, install ncbi-blast+ via:"
      echo "  - Debian/Ubuntu: sudo apt-get update && sudo apt-get install -y ncbi-blast+"
      echo "  - macOS (Homebrew): brew install blast"
      echo "  - Conda/Bioconda: conda install -c bioconda blast"
    fi
    ;;

  *)
    echo "Error: Invalid --mode '${MODE}'. Expected 'conda' or 'venv'." >&2
    exit 1
    ;;
esac
