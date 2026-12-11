# Genome- and Transcriptome-Scale Mapping of the *Taenia solium* Adhesome

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](pyproject.toml)
[![BLAST+ 2.14+](https://img.shields.io/badge/NCBI%20BLAST%2B-2.14%2B-orange.svg)](environment.yml)
[![Code Tests](https://img.shields.io/badge/Tests-pytest%20verified-brightgreen.svg)](tests/)

Official code repository accompanying the manuscript:

> **Genome/transcriptome-scale mapping of the *Taenia solium* adhesome reveals a redundant fibronectin-like arsenal potentially driving early host attachment**
>
> Mishell Landa<sup>1</sup>, María B. Balta<sup>1</sup>, Alen Zimic<sup>1</sup>, Patricia Sheen<sup>1</sup>, Robert H. Gilman<sup>2</sup>, Hector H. García<sup>3,4</sup>, and Mirko Zimic<sup>1,\*</sup>, for the Cysticercosis Working Group in Peru (CWGP)
>
> <sup>1</sup> Bioinformatics, Molecular Biology, and Technological Development Laboratory, Faculty of Science and Engineering, Universidad Peruana Cayetano Heredia (UPCH), Lima, Peru
> <sup>2</sup> Department of International Health, Bloomberg School of Public Health, Johns Hopkins University, Baltimore, MD, USA
> <sup>3</sup> Global Health Center, Universidad Peruana Cayetano Heredia, Lima, Peru
> <sup>4</sup> Cysticercosis Unit, National Institute of Neurological Sciences, Lima, Peru
> <sup>\*</sup> Corresponding author: `mirko.zimic@upch.pe`

---

## Table of Contents

1. [Overview](#1-overview)
2. [Manuscript-to-Code Reproducibility Map](#2-manuscript-to-code-reproducibility-map)
3. [Repository Architecture & Data Flow](#3-repository-architecture--data-flow)
4. [System Requirements & Installation](#4-system-requirements--installation)
5. [Quick Start: Fast Verification on Reduced Demo Data](#5-quick-start-fast-verification-on-reduced-demo-data)
6. [Data Acquisition & Reference Library Construction](#6-data-acquisition--reference-library-construction)
7. [Full Pipeline Reproduction Guide](#7-full-pipeline-reproduction-guide)
8. [Parameters, Configuration & Output Schemas](#8-parameters-configuration--output-schemas)
9. [Automated Verification & Original-Script Parity Tests](#9-automated-verification--original-script-parity-tests)
10. [Citation, Funding & License](#10-citation-funding--license)

---

## 1. Overview

Neurocysticercosis (NCC), caused by larval *Taenia solium*, is a leading cause of acquired epilepsy in endemic regions. Early parasite attachment to host intestinal epithelium is a critical bottleneck for infection, yet the full repertoire of *T. solium* adhesion-like proteins (the **adhesome**) has not been systematically catalogued.

This repository provides a clean, parameterized, and memory-efficient bioinformatics pipeline to:

1. **Curate and index** a non-redundant UniProtKB/Swiss-Prot + TrEMBL reference database of adhesin-related proteins grouped into **25 canonical protein families** (1,066,030 sequences in the study).
2. **Screen** four *T. solium* genome assemblies (Mexico, Huancayo, Puno/Huancayo hybrid, China) and a larval transcriptome (CDS and mRNA) via `BLASTX` (`-outfmt 5`).
3. **Stream-parse and filter** multi-gigabyte BLAST XML outputs to count raw BLAST hits and HSPs, remove low-quality and nested/overlapping HSPs, compute database-normalized hit densities, and select representative best HSPs.
4. **Extract genomic loci and cross-reference expression** by generating 2,000-nt windowed multifasta alignments, per-family first/last HSP genomic coordinate tables, and genomic–transcriptomic `Hit_Name` intersections.
5. **Replicate every stage rapidly** via an executable Jupyter notebook and reduced demo dataset in [`data/demo/`](data/demo/) that runs end-to-end in under 5 seconds.

All scripts are free of hard-coded paths and use constant-memory XML streaming (`xml.etree.ElementTree.iterparse`), while preserving the exact thresholds, regex family classifiers, and filtering rules used to produce the study's results.

---

## 2. Manuscript-to-Code Reproducibility Map

| Manuscript Component | Description | Script / Module | Output Location |
|---|---|---|---|
| **Table 1** | Public *T. solium* genome & transcriptome sources + automated downloader | [`data/datasets.json`](data/datasets.json), [`scripts/download_data.sh`](scripts/download_data.sh), [`data/README.md`](data/README.md) | `data/raw/genomes/`, `data/raw/transcriptome/` |
| **Table 2** | Curated UniProtKB adhesin reference library (25 groups, title deduplication & per-family counts) | [`src/prepare_reference_db.py`](src/prepare_reference_db.py), [`scripts/build_blast_db.sh`](scripts/build_blast_db.sh) | `data/raw/reference_library_table2.csv`, `data/raw/blast_db/` |
| **Methods — BLASTX** | Genome & transcriptome alignment against adhesin BLAST DB (`-outfmt 5`, `-num_threads 7`) | [`scripts/run_blastx.sh`](scripts/run_blastx.sh) | `data/raw/blast_xml/` |
| **Methods — Raw Counts** | Total raw BLAST Hit IDs & unfiltered HSPs per family | [`src/prepare_raw_metrics.py`](src/prepare_raw_metrics.py), [`analysis/count_hits_and_hsps.py`](analysis/count_hits_and_hsps.py) | `data/raw/<dataset>/`, `data/analysis/<dataset>/` |
| **Methods — HSP QC & Filtering** | E-value, identity, alignment-length filtering, nested HSP removal, weighted mean identity & length | [`analysis/filter_hsps.py`](analysis/filter_hsps.py) | `data/analysis/<dataset>/filtered_hsps.csv` |
| **Methods — Best HSP Selection** | One representative valid HSP per query–family with `qcovhsp`, `scovhsp`, identity, bitscore & E-value | [`analysis/count_best_hsp.py`](analysis/count_best_hsp.py) | `data/analysis/<dataset>/best_hsps.csv` |
| **Tables 3–8** | Unified 8-column adhesome prediction tables per genome/transcriptome (with DB normalization & Total row) | [`analysis/summarize_adhesome.py`](analysis/summarize_adhesome.py) | `data/analysis/<dataset>/adhesome_summary.csv` |
| **Results — Multi-Genome Comparison** | Cross-assembly comparison of filtered HSPs and normalized hit densities | [`analysis/compare_datasets.py`](analysis/compare_datasets.py) | `data/analysis/comparison/` |
| **Downstream — Windowed FASTA** | Per-family 2,000-nt genomic window multifasta extraction | [`analysis/extract_multifasta_windows.py`](analysis/extract_multifasta_windows.py) | `data/analysis/<dataset>/multifasta_windows/` |
| **Downstream — Locus Coordinates** | Per-family first & last non-nested HSP coordinates and 2,000-nt window assignments | [`analysis/extract_coordinates.py`](analysis/extract_coordinates.py) | `data/analysis/<dataset>/coordinates/` |
| **Downstream — Expression Crossover** | Intersection of genomic and transcriptomic `Hit_Name` sets per protein family | [`analysis/cross_genomic_transcriptomic.py`](analysis/cross_genomic_transcriptomic.py) | `data/analysis/<dataset>/crossover/` |
| **Fast Reproducible Walkthrough** | Executable end-to-end demo notebook with tables and summary figures | [`notebooks/01_taenia_solium_adhesome_pipeline_demo.ipynb`](notebooks/01_taenia_solium_adhesome_pipeline_demo.ipynb) | `data/raw/demo/`, `data/analysis/demo/` |

---

## 3. Repository Architecture & Data Flow

Raw inputs and extraction artifacts generated by `scripts/` and `src/` are strictly written to `data/raw/`, whereas all downstream analytical tables, windowed FASTAs, coordinate tables, and crossover summaries produced by `analysis/` are written to `data/analysis/`.

```mermaid
flowchart TD
    A["Public T. solium Genomes & Transcriptomes (.fa)"] --> D["scripts/run_blastx.sh (blastx -outfmt 5)"]
    B["UniProtKB Adhesin FASTA (.fasta)"] --> C1["src/prepare_reference_db.py (deduplicate + Table 2)"]
    C1 --> C2["scripts/build_blast_db.sh (makeblastdb -dbtype prot)"]
    C2 --> DB[("data/raw/blast_db/")]
    DB --> D
    D --> XML[("data/raw/blast_xml/")]
    XML --> RAW["src/prepare_raw_metrics.py"]
    C1 --> RAW
    RAW --> RAWOUT[("data/raw/{dataset}/")]
    XML --> A1["analysis/count_hits_and_hsps.py"]
    XML --> A2["analysis/filter_hsps.py"]
    XML --> A3["analysis/count_best_hsp.py"]
    XML --> A4["analysis/extract_multifasta_windows.py"]
    XML --> A5["analysis/extract_coordinates.py"]
    A1 --> SUM["analysis/summarize_adhesome.py (Tables 3–8)"]
    A2 --> SUM
    RAWOUT --> SUM
    SUM --> CMP["analysis/compare_datasets.py"]
    A5 --> XOVER["analysis/cross_genomic_transcriptomic.py"]
    SUM --> ANOUT[("data/analysis/{dataset}/")]
    A3 --> ANOUT
    A4 --> ANOUT
    CMP --> ANOUT
    XOVER --> ANOUT
```

```text
taenia-solium-adhesome/
├── config/
│   └── parameters.json                             # Canonical 25 families & exact default thresholds
├── scripts/
│   ├── setup_env.sh                                # Conda (Bioconda + BLAST+) or venv environment setup
│   ├── download_data.sh                            # Downloads verified public NCBI genomes & WBPS18 transcripts
│   ├── build_blast_db.sh                           # makeblastdb wrapper (-dbtype prot)
│   ├── run_blastx.sh                               # blastx wrapper (-outfmt 5, -num_threads)
│   ├── build_mmseqs_db.sh                          # MMseqs2 protein DB builder (GPU-padded via makepaddedseqdb)
│   ├── run_mmseqs_gpu.sh                           # Translated MMseqs2-GPU search (--search-type 2, --gpu 1)
│   └── run_pipeline.sh                             # End-to-end orchestrator (--demo, XML, or MMseqs2 TSV)
├── src/                                            # Core Python library & raw extraction (/src -> data/raw)
│   ├── config.py                                   # Parameter dataclasses, defaults & JSON config loader
│   ├── families.py                                 # 25-family regex/substring matchers & DB counter
│   ├── blast_parser.py                             # Constant-memory streaming BLAST XML & MMseqs2 TSV parser
│   ├── hsp_filters.py                              # Validity, non-nested filters, coverage & best-HSP rules
│   ├── prepare_reference_db.py                     # FASTA title deduplication & Table 2 counts
│   └── prepare_raw_metrics.py                      # Raw Hit/HSP/DB count extraction -> data/raw/
├── analysis/                                       # Downstream analysis CLI modules (/analysis -> data/analysis)
│   ├── count_hits_and_hsps.py                      # Total Hit IDs & unfiltered HSPs per family
│   ├── filter_hsps.py                              # Filtered non-nested HSP counts, weighted identity & length
│   ├── count_best_hsp.py                           # Best valid HSP per query–family (qcovhsp, scovhsp, bitscore)
│   ├── summarize_adhesome.py                       # Unified Tables 3–8 generator with DB normalization
│   ├── compare_datasets.py                         # Multi-genome / transcriptome comparative matrices
│   ├── extract_multifasta_windows.py               # 2,000-nt genomic window multifasta extraction
│   ├── extract_coordinates.py                      # First/last non-nested HSP coordinates per family
│   └── cross_genomic_transcriptomic.py             # Genomic vs. transcriptomic Hit_Name intersection
├── data/
│   ├── datasets.json                               # Machine-readable input manifest (accessions, metadata, URLs)
│   ├── README.md                                   # NCBI accessions, UniProtKB curation & data policy
│   ├── demo/                                       # Reduced realistic dataset for fast verification
│   ├── raw/                                        # Raw inputs, BLAST DBs, XMLs & raw metrics (gitignored)
│   └── analysis/                                   # Filtered tables, FASTAs, coordinates & crossovers (gitignored)
├── notebooks/
│   └── 01_taenia_solium_adhesome_pipeline_demo.ipynb
├── tests/                                          # Unit, integration & exact original-script parity suite
├── environment.yml
├── requirements.txt
├── pyproject.toml
├── CITATION.cff
└── LICENSE
```

---

## 4. System Requirements & Installation

### Software & Hardware Requirements

- **Operating System:** Linux (Ubuntu/Debian/CentOS) or macOS (tested on macOS ARM64 & Linux x86_64).
- **Python:** `>= 3.10` (tested on Python 3.11 and 3.13).
- **Core Python Dependencies:** `biopython >= 1.81`, `numpy >= 1.24`, `pandas >= 2.0`, `matplotlib >= 3.7` (notebooks), `pytest >= 8.0` (tests).
- **External Bioinformatics Tools (for full BLASTX execution from raw FASTA):**
  - **NCBI BLAST+** (`>= 2.14`, providing `makeblastdb` and `blastx`) — installed automatically via Conda/Bioconda.
  - **CD-HIT** (`v4.8.1`, optional — used upstream for 90% identity clustering of UniProtKB reference proteins).
- **Compute Expectations:**
  - **Reduced demo dataset (`data/demo/`):** `< 5 seconds`, `< 200 MB RAM` on any standard laptop.
  - **Full study datasets (1.06M proteins × 114–130 Mbp assemblies):** BLASTX alignment requires multi-core compute (e.g., 8+ CPU threads, several hours to days per genome depending on CPU and disk I/O). Downstream Python XML parsing runs in constant RAM via streaming `iterparse`.

### Installation

```bash
git clone https://github.com/alenben10/taenia-solium-adhesome.git
cd taenia-solium-adhesome
```

**Option A — Conda + Bioconda (recommended; installs Python stack + NCBI BLAST+):**
```bash
bash scripts/setup_env.sh --mode conda
conda activate taenia-solium-adhesome
```

**Option B — Python Virtual Environment (analysis, tests & notebooks; install `ncbi-blast+` separately if running BLASTX):**
```bash
bash scripts/setup_env.sh --mode venv
source .venv/bin/activate
```

---

## 5. Quick Start: Fast Verification on Reduced Demo Data

To verify your installation and replicate every downstream step of the pipeline in **~3 seconds** without downloading gigabyte-scale genomes or running full BLASTX alignments:

### Via Command Line
```bash
bash scripts/run_pipeline.sh --demo
```
This runs the complete pipeline on [`data/demo/`](data/demo/) (32 reference adhesins, 21 genomic hits across 7 queries, 14 transcriptomic hits across 4 transcripts exercising every filtering boundary, nested-HSP removal rule, 2,000-nt window binning, coordinate extraction, and genomic–transcriptomic crossover), writing raw metrics to `data/raw/demo/` and analytical outputs to `data/analysis/demo/`.

### Via Interactive Jupyter Notebook
```bash
jupyter notebook notebooks/01_taenia_solium_adhesome_pipeline_demo.ipynb
```
The committed notebook includes pre-executed outputs, summary tables, and publication-style figures illustrating the full workflow.

---

## 6. Data Acquisition & Reference Library Construction

Every input dataset, accession, assembly metric, and verified download URL is logged in [`data/datasets.json`](data/datasets.json) and [`data/README.md`](data/README.md).

### Automated Download of Public Genomes & Transcriptome

Download and decompress all 3 public NCBI *T. solium* genome assemblies and both WormBase ParaSite `WBPS18` larval transcriptome FASTAs (`CDS` & `mRNA`) in one command:

```bash
bash scripts/download_data.sh --all
```

### Public *Taenia solium* Sequences (Table 1 Metadata & Verified URLs)

| Dataset | Accession / BioProject | Assembly Name | Size | Contigs / N50 | Level | Verified Direct Download |
|---|---|---|---|---|---|---|
| **Mexican Genome** | [`GCA_001870725.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001870725.1/) / [`PRJNA170813`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA170813) | `MEX_genome_complete.1-6-13` | 129.8 Mb | 13,166 / 165.3 kb | Scaffold | [NCBI FTP `.fna.gz`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/870/725/GCA_001870725.1_MEX_genome_complete.1-6-13/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.fna.gz) |
| **Peruvian–Huancayo Genome** | [`GCA_002082475.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002082475.1/) / [`PRJNA183343`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA183343) | `Taenia_v01` | 114.4 Mb | 17,123 / 39.8 kb | Contig | [NCBI FTP `.fna.gz`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/082/475/GCA_002082475.1_Taenia_v01/GCA_002082475.1_Taenia_v01_genomic.fna.gz) |
| **Peruvian–Puno/Huancayo Hybrid** | [`GCA_002221735.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002221735.1/) / [`PRJNA183343`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA183343) | `solium_assembly_v2.54` | 116.4 Mb | 17,271 / 44.0 kb | Contig | [NCBI FTP `.fna.gz`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/221/735/GCA_002221735.1_solium_assembly_v2.54/GCA_002221735.1_solium_assembly_v2.54_genomic.fna.gz) |
| **Chinese Genome** | Hou et al. (2009) *(not in NCBI/ENA)* | Chinese assembly | 128.4 Mb | 5,651 / 293.0 kb | Scaffold | Place manually at `data/raw/genomes/china_genome.fna` |
| **Larval Transcriptome (CDS)** | [`PRJNA170813`](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) (`WBPS18`) | Tsai et al. (2013) | — | — | Transcripts | [EBI FTP `CDS_transcripts.fa.gz`](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa.gz) |
| **Larval Transcriptome (mRNA)** | [`PRJNA170813`](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) (`WBPS18`) | Tsai et al. (2013) | — | — | Transcripts | [EBI FTP `mRNA_transcripts.fa.gz`](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa.gz) |

### Reference Adhesin-Like Protein Library (Table 2)

1. Retrieve adhesion-related protein sequences from archived [**UniProtKB/Swiss-Prot `2024_05`**](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_05/knowledgebase/uniprot_sprot-only2024_05.tar.gz) and [**UniProtKB/TrEMBL `2024_03`**](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_03/knowledgebase/knowledgebase2024_03.tar.gz) (or query [UniProtKB](https://www.uniprot.org/uniprotkb)) using the `protein_name` keywords and Pfam entries ([`PF00041`](https://www.ebi.ac.uk/interpro/entry/pfam/PF00041/), [`PF05720`](https://www.ebi.ac.uk/interpro/entry/pfam/PF05720/), [`PF07675`](https://www.ebi.ac.uk/interpro/entry/pfam/PF07675/)) logged in [`data/datasets.json`](data/datasets.json).
2. Cluster near-duplicate sequences at 90% identity using CD-HIT v4.8.1:
   ```bash
   cd-hit -i data/raw/uniprot_adhesins_raw.fasta -o data/raw/uniprot_adhesins_cdhit90.fasta -c 0.90 -n 5 -T 8 -M 0
   ```
3. Deduplicate identical FASTA headers (reproducing the manuscript's `unique_term` filtering step) and generate Table 2 per-family counts:
   ```bash
   python -m src.prepare_reference_db \
     -i data/raw/uniprot_adhesins_cdhit90.fasta \
     -o data/raw/adhesin_reference_unique.fasta \
     --counts-csv data/raw/reference_library_table2.csv
   ```

---

## 7. Full Pipeline Reproduction Guide

### Step 1 — Format the BLAST Protein Database (`scripts/` → `data/raw/blast_db/`)
```bash
bash scripts/build_blast_db.sh \
  -i data/raw/adhesin_reference_unique.fasta \
  -o data/raw/blast_db/adhesin_db
```

### Step 2 — Run BLASTX for Each Genome & Transcriptome (`scripts/` → `data/raw/blast_xml/`)
```bash
# Example: Mexican genome assembly
bash scripts/run_blastx.sh \
  -q data/raw/genomes/mexico_GCA_001870725.1.fna \
  -d data/raw/blast_db/adhesin_db \
  -o data/raw/blast_xml/mexico_blastx.xml \
  -t 7

# Example: Larval transcriptome (CDS)
bash scripts/run_blastx.sh \
  -q data/raw/transcriptome/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa \
  -d data/raw/blast_db/adhesin_db \
  -o data/raw/blast_xml/transcriptome_cds_blastx.xml \
  -t 7
```
*(Repeat for Huancayo, Puno/Huancayo hybrid, China, and transcriptome mRNA.)*

### Step 3 — Run All Downstream Analyses (`src/` → `data/raw/` and `analysis/` → `data/analysis/`)
```bash
bash scripts/run_pipeline.sh \
  --dataset mexico \
  --genome-xml data/raw/blast_xml/mexico_blastx.xml \
  --transcriptome-xml data/raw/blast_xml/transcriptome_cds_blastx.xml \
  --db-fasta data/raw/adhesin_reference_unique.fasta
```

### Step 4 — Compare Multiple Genomes & Transcriptomes (Cross-Assembly Summary)
```bash
python -m analysis.compare_datasets \
  -d mexico=data/analysis/mexico/genome/adhesome_summary.csv \
     huancayo=data/analysis/huancayo/genome/adhesome_summary.csv \
     puno_huancayo=data/analysis/puno_huancayo/genome/adhesome_summary.csv \
     china=data/analysis/china/genome/adhesome_summary.csv \
     cds=data/analysis/mexico/transcriptome/adhesome_summary.csv \
  -o data/analysis/comparison
```

### GPU-Accelerated Search with MMseqs2

For rapid translated homology screening (`--search-type 2`, BLASTX equivalent) on NVIDIA GPUs, the pipeline supports **MMseqs2-GPU** natively—`src/blast_parser.py` auto-detects both BLASTX XML and MMseqs2 tabular TSV (`--format-mode 4` / `0`) with identical downstream results.

**Key requirements:**
- **CUDA-enabled MMseqs2 GPU build** (e.g., MMseqs2 Release `20+` compiled with CUDA; override executable path via `MMSEQS_BIN` if not in `PATH`).
- **GPU-padded target database (`makepaddedseqdb`)**: required for `--gpu 1` exhaustive gapless prefiltering and created automatically by `scripts/build_mmseqs_db.sh` (pass `--no-pad` only for CPU-only runs).
- **Fast scratch storage (`--tmp-dir`)**: place temporary MMseqs2 work files on a local NVMe/SSD drive with ample space (defaults to a sibling directory next to `--output` rather than `/tmp`).

```bash
# 1. Build a GPU-padded protein MMseqs2 database (runs createdb + makepaddedseqdb)
bash scripts/build_mmseqs_db.sh \
  -i data/raw/adhesin_reference_unique.fasta \
  -o data/raw/mmseqs_db/adhesin_db \
  -t 8

# 2. Run translated GPU searches for genome and transcriptome queries
bash scripts/run_mmseqs_gpu.sh \
  -q data/raw/genomes/mexico_GCA_001870725.1.fna \
  -d data/raw/mmseqs_db/adhesin_db \
  -o data/raw/mmseqs_tsv/mexico_mmseqs.tsv \
  --gpu 1 -t 8 --tmp-dir /path/to/nvme_tmp/mexico

bash scripts/run_mmseqs_gpu.sh \
  -q data/raw/transcriptome/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa \
  -d data/raw/mmseqs_db/adhesin_db \
  -o data/raw/mmseqs_tsv/transcriptome_cds_mmseqs.tsv \
  --gpu 1 -t 8 --tmp-dir /path/to/nvme_tmp/transcriptome

# 3. Run the full downstream adhesome & crossover pipeline directly on MMseqs2 TSVs
bash scripts/run_pipeline.sh \
  --dataset mexico_mmseqs \
  --genome-hits data/raw/mmseqs_tsv/mexico_mmseqs.tsv \
  --transcriptome-hits data/raw/mmseqs_tsv/transcriptome_cds_mmseqs.tsv \
  --db-fasta data/raw/adhesin_reference_unique.fasta
```

### Running Individual Analysis Modules & Overriding Parameters
Every module supports `--help`, `--config <json>`, and explicit CLI overrides:

```bash
# Example: override coverage cutoffs (pass 0 to disable qcovhsp/scovhsp filtering)
python -m analysis.filter_hsps \
  -i data/raw/blast_xml/mexico_blastx.xml \
  -o data/analysis/mexico/filtered_hsps_nocov.csv \
  --min-align-len 50 --max-evalue 1e-10 --min-identity 30 \
  --min-qcov 0 --min-scov 0

# Example: export individual retained query-family best HSP records with qcovhsp & scovhsp
python -m analysis.count_best_hsp \
  -i data/raw/blast_xml/mexico_blastx.xml \
  -o data/analysis/mexico/best_hsps.csv \
  --records-output data/analysis/mexico/best_hsp_records.csv

# Example: extract 2,000-nt windowed multifasta for multiple families without a position cap
python -m analysis.extract_multifasta_windows \
  -i data/raw/blast_xml/mexico_blastx.xml \
  -o data/analysis/mexico/multifasta_windows \
  --families Fibronectin Lectin Cadherin \
  --window-size 2000 --genome-limit 0
```

---

## 8. Parameters, Configuration & Output Schemas

### Standardized Default Parameters ([`config/parameters.json`](config/parameters.json))

| Parameter | Default | CLI Flag(s) | Notes |
|---|---|---|---|
| BLAST format | `-outfmt 5` | — | Standard NCBI BLAST XML |
| BLAST database type | `-dbtype prot` | — | Protein subject library |
| BLAST threads | `7` | `-t` (`run_blastx.sh`) | Adjustable to machine core count |
| Minimum alignment length | `>= 50` aa | `--min-align-len` | Inclusive `>=` threshold |
| Maximum E-value | `<= 1e-10` | `--max-evalue` | Inclusive `<=` threshold |
| Minimum sequence identity | `>= 30%` | `--min-identity` | Inclusive `>=` threshold (`identities / align_len * 100`) |
| Query HSP coverage (`qcovhsp`) | `>= 70%` | `--min-qcov` | Enforced in `filter_hsps`, `count_best_hsp`, `summarize_adhesome` (pass `0` to disable; disabled by default on multi-kb scaffold window/coordinate extractors) |
| Subject HSP coverage (`scovhsp`) | `>= 70%` | `--min-scov` | Inclusive `>=` threshold (pass `0` to disable) |
| Best-HSP ranking mode | `bitscore` | `--selection-mode` | Highest `bit_score`, ties broken by longest `align_len` (`original` available for legacy parity) |
| Best-HSP grouping scope | `query_family` | `--group-by` | One best HSP per `(query, family)` pair (`hit_family` available for legacy per-hit mode) |
| Genomic window size | `2000` nt | `--window-size` | Used by multifasta & coordinate extractors |
| Genome position limit | `180000` nt | `--genome-limit` | Default cap for windowed multifasta (`0` = no limit) |
| Protein families | 25 families | `--families` / config JSON | Exact canonical list from Table 2 |

### Key Output Schemas

- **`adhesome_summary.csv`** *(reproduces Tables 3–8)*:
  `Protein_Family, Total_BLAST_Hits, DB_Unique_Proteins, Normalized_BLAST_Hits, Total_HSPs, Total_Filtered_HSPs, Avg_Identity_Filtered_HSPs (%), Avg_Filtered_HSP_Align_Length`
- **`filtered_hsps.csv`**:
  `Protein_Family, Total_Filtered_HSPs, Avg_Identity_Filtered_HSPs (%), Avg_Filtered_HSP_Align_Length`
- **`best_hsps.csv`**:
  `Protein_Family, Best_HSPs_Count, Avg_QCovHSP, Avg_SCovHSP, Avg_Identity, Avg_Align_Length, Avg_BitScore, Avg_EValue`
- **`best_hsp_records.csv`** *(optional via `--records-output`)*:
  `Query_Def, Protein_Family, Hit_ID, Hit_Def, BitScore, Align_Length, Identity (%), EValue, QCovHSP (%), SCovHSP (%)`
- **`coordinates/resultados_<family>_first_last.csv`**:
  `Hit_Name, Window_Coords, Query_Start, Query_End, Sbjct_Start, Sbjct_End`
- **`crossover/crossover_summary_all_families.csv`**:
  `Protein_Family, Total Transcriptomic Hits, Total Genomic Hits, Total Common Hits`
- **`crossover/<family>/common_hits.txt`**:
  Deterministic newline-delimited list of shared `Hit_Name` identifiers (header `Hit_Name`).

---

## 9. Automated Verification & Original-Script Parity Tests

The repository includes an automated `pytest` suite verifying:

- All 25 canonical family matchers across `word`, `word_plural`, and `substring` modes ([`tests/test_families.py`](tests/test_families.py)).
- Exact HSP boundary predicates, both nested-HSP removal rules, coverage filters, best-HSP selection modes, and window coordinate calculations ([`tests/test_hsp_filters.py`](tests/test_hsp_filters.py), [`tests/test_extended_features.py`](tests/test_extended_features.py)).
- **Direct side-by-side numerical parity** between every refactored module and the original study scripts ([`tests/test_original_parity.py`](tests/test_original_parity.py)), plus end-to-end execution on [`data/demo/`](data/demo/).

```bash
pytest -v
```

---

## 10. Citation, Funding & License

### Citation

If you use this pipeline or derived datasets in your work, please cite [`CITATION.cff`](CITATION.cff) or use the following BibTeX entry:

```bibtex
@article{landa2025taenia_adhesome,
  title   = {Genome/transcriptome-scale mapping of the \textit{Taenia solium} adhesome reveals a redundant fibronectin-like arsenal potentially driving early host attachment},
  author  = {Landa, Mishell and Balta, Mar{\'i}a B. and Zimic, Alen and Sheen, Patricia and Gilman, Robert H. and Garc{\'i}a, Hector H. and Zimic, Mirko},
  year    = {2025},
  note    = {Cysticercosis Working Group in Peru (CWGP). Code available at https://github.com/alenben10/taenia-solium-adhesome}
}
```

### Funding

This work was supported by the John E. Fogarty International Center of the U.S. National Institutes of Health (NIH) through the Global Infectious Disease Research Training Program, grant **D43TW001140** to Universidad Peruana Cayetano Heredia.

### License

This project is released under the **MIT License** — see [`LICENSE`](LICENSE) for details.
