# Multi-Layer Mapping and Deconvolution of the *Taenia solium* Adhesome

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](pyproject.toml)
[![BLAST+ 2.14+](https://img.shields.io/badge/NCBI%20BLAST%2B-2.14%2B-orange.svg)](environment.yml)
[![Code Tests](https://img.shields.io/badge/Tests-160%20pytest%20verified-brightgreen.svg)](tests/)

> **Current Audited Study & Deliverables (`manuscript/`, `figures/`, `manuscript/supplementary_tables/`):**
> This repository implements the full audited **Phase A + Phase B1–B5** *Taenia solium* adhesome pipeline using a frozen non-self UniProtKB `2026_04` reference library (`535,431` CD-HIT 90% representatives after pre-clustering `OX=6204` exclusion), matched-build WormBase ParaSite WBPS18 GFF3 gene reconciliation (`2,056` unique genes), whole-proteome Pfam-A 39.0 + TMbed + DeepSig deconvolution (`87` Tier 1 predicted surface/secreted candidates; `171` Tier 2 linkers; `19` Tier 2 sarcomeric/signaling FNIII/Ig; `2,395` Tier 3 homology-only), FNIII/length/repeat HC3 OLS & bootstrap inflation controls, `miniprot` cross-assembly completeness across all four public assemblies (`wbps18`, `mexico`, `huancayo`, `puno_huancayo`), 32-run within-study RNA-seq DESeq2 (`PRJNA1108604`, `PRJNA1218421`, `PRJNA733169`), WBPS18 Compara orthology context, and Navarrete-Perea et al. (2017) larval cyst proteomics support.
>
> - **Final Manuscript:** `manuscript/manuscript.md`, `manuscript/Taenia_solium_Adhesome_Manuscript.docx`, `manuscript/Taenia_solium_Adhesome_Manuscript.pdf`
> - **Publication Figures (300 DPI PNG + vector PDF):** `figures/Fig1..Fig6`, `figures/FigS1` (`scripts/generate_publication_figures.py`)
> - **Supplementary Information & Tables S1–S10:** `manuscript/supplementary_materials.md`, `manuscript/supplementary_tables/Supplementary_Tables_S1_to_S10.xlsx` (`scripts/build_supplementary_tables.py`)

This repository evolved from the earlier consortium survey (*"Genome/transcriptome-scale mapping of the Taenia solium adhesome..."*, Mishell Landa, María B. Balta, Alen Zimic, Patricia Sheen, Robert H. Gilman, Hector H. García, and Mirko Zimic, Cysticercosis Working Group in Peru, UPCH / JHSPH / INCN; historical register preserved in `data/datasets.json`).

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
| **Table 2** | Curated UniProtKB adhesin reference library (25 groups, local/REST curation, title deduplication & per-family counts) | [`src/fetch_uniprot_adhesins.py`](src/fetch_uniprot_adhesins.py), [`src/prepare_reference_db.py`](src/prepare_reference_db.py), [`scripts/build_blast_db.sh`](scripts/build_blast_db.sh) | `data/raw/reference_library_table2.csv`, `data/raw/blast_db/` |
| **Methods — BLASTX / MMseqs2** | Genome & transcriptome alignment against adhesin DB (`-outfmt 5` or MMseqs2-GPU 16-col TSV) + concordance benchmark | [`scripts/run_blastx.sh`](scripts/run_blastx.sh), [`scripts/run_mmseqs_gpu.sh`](scripts/run_mmseqs_gpu.sh), [`analysis/benchmark_search_engines.py`](analysis/benchmark_search_engines.py) | `data/raw/blast_xml/`, `data/raw/mmseqs_tsv/`, `data/analysis/benchmark/` |
| **Methods — Raw Counts** | Total raw BLAST Hit IDs & unfiltered HSPs per family (unified `word_plural` matching + aliases) | [`src/prepare_raw_metrics.py`](src/prepare_raw_metrics.py), [`analysis/count_hits_and_hsps.py`](analysis/count_hits_and_hsps.py) | `data/raw/<dataset>/`, `data/analysis/<dataset>/` |
| **Methods — HSP QC & Filtering** | Profile-aware QC (`--profile genome` vs `transcriptome`), nested HSP removal, residue-weighted identity & length | [`analysis/filter_hsps.py`](analysis/filter_hsps.py) | `data/analysis/<dataset>/filtered_hsps.csv` |
| **Methods — Best HSP Selection** | One representative valid HSP per query–family with `qcovhsp`, `scovhsp`, strand, identity, bitscore & E-value | [`analysis/count_best_hsp.py`](analysis/count_best_hsp.py) | `data/analysis/<dataset>/best_hsps.csv` |
| **Tables 3–8** | Unified 8-column adhesome prediction tables per genome/transcriptome (DB normalization & exact residue-weighted Total row) | [`analysis/summarize_adhesome.py`](analysis/summarize_adhesome.py) | `data/analysis/<dataset>/adhesome_summary.csv` |
| **Methods — Non-Redundant Loci** | Cross-target sweep-line clustering into non-redundant strand-aware putative adhesin loci (CSV, BED6, non-double-counted Total) | [`analysis/cluster_loci.py`](analysis/cluster_loci.py) | `data/analysis/<dataset>/loci/` |
| **Results — Multi-Genome Comparison** | Cross-assembly comparison of filtered HSPs and normalized hit densities | [`analysis/compare_datasets.py`](analysis/compare_datasets.py) | `data/analysis/comparison/` |
| **Downstream — Windowed FASTA** | Per-scaffold 2,000-nt windowed degapped parasite peptide (`qseq`) multifasta extraction (unbounded scaffold coordinates) | [`analysis/extract_multifasta_windows.py`](analysis/extract_multifasta_windows.py) | `data/analysis/<dataset>/multifasta_windows/` |
| **Downstream — Locus Coordinates** | Per-family strand-normalized first & last non-nested HSP coordinates (`Query_Def`, `Hit_ID`, `Strand`) | [`analysis/extract_coordinates.py`](analysis/extract_coordinates.py) | `data/analysis/<dataset>/coordinates/` |
| **Downstream — Expression Crossover** | Accession-level (`Hit_ID`) intersection of genomic and transcriptomic homolog sets per protein family | [`analysis/cross_genomic_transcriptomic.py`](analysis/cross_genomic_transcriptomic.py) | `data/analysis/<dataset>/crossover/` |
| **Phase B1 — Domain & Topology Deconvolution** | Non-circular Pfam-A + `tmbed` + `deepsig` deconvolution of complete WBPS18 proteins (surface adhesins vs. intracellular linkers & sarcomeric FNIII/Ig confounders) | [`analysis/deconvolve_adhesome.py`](analysis/deconvolve_adhesome.py), [`scripts/run_proteome_annotation.sh`](scripts/run_proteome_annotation.sh) | `data/analysis/deconvolution/` |
| **Phase B2 — GFF3 Gene Reconciliation** | Intersects genomic homology intervals against coordinate-matched `WBPS18.annotations.gff3` (annotated genes as primary unit + exon-splitting ratio) | [`analysis/reconcile_gff3_loci.py`](analysis/reconcile_gff3_loci.py) | `data/analysis/<dataset>/genome/gff3_reconciliation/` |
| **Phase B3 — Assembly QC & `miniprot` Audit** | Nuclear/mtDNA assembly QC + spliced `miniprot` cross-assembly gene completeness & contig-edge truncation audit | [`analysis/audit_assemblies.py`](analysis/audit_assemblies.py), [`scripts/run_miniprot_audit.sh`](scripts/run_miniprot_audit.sh) | `data/analysis/assembly_audit/` |
| **Phase B4 — Within-Study RNA-Seq Atlas** | ENA-verified 32-run manifest (`PRJNA1108604`, `PRJNA1218421`, `PRJNA733169`), decoy-aware `salmon`, strictly within-study DE & Fisher tier enrichment | [`data/rnaseq_manifest.json`](data/rnaseq_manifest.json), [`scripts/run_rnaseq_salmon.sh`](scripts/run_rnaseq_salmon.sh), [`analysis/analyze_rnaseq_expression.py`](analysis/analyze_rnaseq_expression.py) | `data/analysis/rnaseq/` |
| **Phase B5 — Comparative Orthology Context** | Descriptive comparative ortholog mapping from real 6-column `WBPS18.orthologs.tsv.gz` across cestodes, trematodes, fungi & metazoa | [`analysis/annotate_orthology.py`](analysis/annotate_orthology.py) | `data/analysis/orthology/` |
| **Supporting — FNIII Inflation Control** | Gene-level HC3-robust OLS & leave-giant-out sensitivity testing whether Fibronectin HSP abundance survives length, exon & repeat confounding | [`analysis/analyze_fniii_inflation.py`](analysis/analyze_fniii_inflation.py) | `data/analysis/fniii_inflation/` |
| **Supporting — Cyst Proteome Lookup** | Exact `TsM_` ID lookup against Navarrete-Perea et al. (2017, S2 Data) cyst proteomics for orthogonal protein-existence evidence | [`analysis/annotate_cyst_proteomics.py`](analysis/annotate_cyst_proteomics.py) | `data/analysis/proteomics_support/` |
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
│   ├── config.py                                   # Parameter dataclasses, genome/transcriptome profiles & JSON loader
│   ├── families.py                                 # 25-family regex matchers (word_plural + UniProt aliases) & DB counter
│   ├── blast_parser.py                             # Constant-memory streaming BLAST XML & MMseqs2 16-col TSV parser
│   ├── hsp_filters.py                              # Validity, non-nested filters, coverage & best-HSP rules
│   ├── fetch_uniprot_adhesins.py                   # Reproducible UniProtKB REST / local archive curation + CD-HIT
│   ├── prepare_reference_db.py                     # FASTA title deduplication & Table 2 counts
│   └── prepare_raw_metrics.py                      # Raw Hit/HSP/DB count extraction -> data/raw/
├── analysis/                                       # Downstream analysis CLI modules (/analysis -> data/analysis)
│   ├── count_hits_and_hsps.py                      # Total Hit IDs & unfiltered HSPs per family
│   ├── filter_hsps.py                              # Profile-aware filtered non-nested HSP counts & weighted metrics
│   ├── count_best_hsp.py                           # Best valid HSP per query–family (qcovhsp, scovhsp, strand, bitscore)
│   ├── summarize_adhesome.py                       # Unified Tables 3–8 generator with DB normalization & exact Total row
│   ├── cluster_loci.py                             # Cross-target sweep-line clustering -> non-redundant loci CSV + BED6
│   ├── benchmark_search_engines.py                 # Quantitative BLASTX vs. MMseqs2-GPU concordance benchmark
│   ├── compare_datasets.py                         # Multi-genome / transcriptome comparative matrices
│   ├── extract_multifasta_windows.py               # Per-scaffold 2,000-nt windowed degapped query peptide FASTAs
│   ├── extract_coordinates.py                      # Strand-normalized first/last HSP coordinates (Query_Def, Hit_ID, Strand)
│   └── cross_genomic_transcriptomic.py             # Accession-level (Hit_ID) genomic vs. transcriptomic intersection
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
| **WBPS18 Predicted CDS Models** | [`PRJNA170813`](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) (`WBPS18`) | Tsai et al. (2013) | — | — | Gene Models | [EBI FTP `CDS_transcripts.fa.gz`](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa.gz) |
| **WBPS18 Predicted mRNA Models** | [`PRJNA170813`](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) (`WBPS18`) | Tsai et al. (2013) | — | — | Gene Models | [EBI FTP `mRNA_transcripts.fa.gz`](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa.gz) |

> **Provenance note:** WBPS18 `CDS_transcripts.fa` and `mRNA_transcripts.fa` are genome-derived predicted gene models (99.91% exact sequence identity across shared IDs) — they provide **annotation support**, not independent larval expression evidence. Independent transcriptomic expression is analyzed via real public ENA RNA-seq runs (`PRJNA1108604`, `PRJNA1218421`, `PRJNA733169`) in [`data/rnaseq_manifest.json`](data/rnaseq_manifest.json). Download the complete coordinate-matched WBPS18 bundle (`genomic.fa`, `annotations.gff3`, `protein.fa`, `CDS`, `mRNA`, `orthologs.tsv`) with `bash scripts/download_data.sh --wbps18-bundle`.

### Reference Adhesin-Like Protein Library (Table 2)

Build the reference database reproducibly using [`src/fetch_uniprot_adhesins.py`](src/fetch_uniprot_adhesins.py) either from archived [**UniProtKB/Swiss-Prot `2024_05`**](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_05/knowledgebase/uniprot_sprot-only2024_05.tar.gz) + [**UniProtKB/TrEMBL `2024_03`**](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_03/knowledgebase/knowledgebase2024_03.tar.gz) FASTAs or directly via the UniProtKB REST API (using `--exclude-taxid 6204` before CD-HIT clustering to exclude *T. solium* self-matches and eliminate circularity):

```bash
# Option A: Filter local UniProtKB FASTA/FASTA.GZ archives, exclude T. solium self-matches, cluster (CD-HIT 90%), and deduplicate
python -m src.fetch_uniprot_adhesins \
  --mode filter-local \
  -i data/raw/uniprot_sprot.fasta.gz data/raw/uniprot_trembl.fasta.gz \
  --exclude-taxid 6204 \
  --run-cdhit --cdhit-as 0.80 --threads 8 \
  -o data/raw/adhesin_reference_unique.fasta \
  --counts-csv data/raw/reference_library_table2.csv

# Option B: Inspect or stream directly from UniProtKB REST API
python -m src.fetch_uniprot_adhesins --mode print-query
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

# 3. Run the full downstream adhesome, locus-clustering & crossover pipeline directly on MMseqs2 TSVs
bash scripts/run_pipeline.sh \
  --dataset mexico_mmseqs \
  --genome-hits data/raw/mmseqs_tsv/mexico_mmseqs.tsv \
  --transcriptome-hits data/raw/mmseqs_tsv/transcriptome_cds_mmseqs.tsv \
  --db-fasta data/raw/adhesin_reference_unique.fasta

# 4. Quantitatively benchmark MMseqs2-GPU concordance against BLASTX on the same queries (e.g. CDS transcriptome)
python -m analysis.benchmark_search_engines \
  --reference data/raw/blast_xml/transcriptome_cds_blastx.xml \
  --candidate data/raw/mmseqs_tsv/transcriptome_cds_mmseqs.tsv \
  --profile transcriptome \
  -o data/analysis/benchmark/transcriptome_cds
```

> **Note on BLASTX vs. MMseqs2-GPU equivalence:** Empirically, MMseqs2-GPU (`ae60ef69`) in **`--translation-mode 0` (ORF mode, default)** achieves exact base-pair and strand parity with BLASTX on multi-exon `+`/`-` genomic loci, whereas `--translation-mode 1` exhibits a +1 bp reverse-frame coordinate offset and bridges across short introns. Always keep `--translation-mode 0` as the validated GPU mode, verify MMseqs2 vs. BLASTX concordance on a held-out real genomic/CDS subset using `analysis/benchmark_search_engines.py` (which reports 1-to-1 interval IoU, base-pair IoU, and split/merge counts), and run exact `blastp`/`hmmsearch` directly on complete `WBPS18.protein.fa` gene models for the primary catalog.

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
| Query/subject HSP coverage (`qcovhsp`/`scovhsp`) | `genome` & `transcriptome`: diagnostic (`null`); `transcriptome_strict_70`: `>= 70%` | `--profile genome\|transcriptome\|transcriptome_strict_70`, `--min-qcov`, `--min-scov` | Reported diagnostically in primary profiles so multi-domain adhesins (Fibronectin/Laminin/Cadherin) are preserved; `transcriptome_strict_70` retained for sensitivity analysis |
| Family matching mode | `word_plural` (+ UniProt aliases) | `--match-mode` | Unified across all pipeline stages; prevents `Protocadherin` → `Cadherin` bleed and captures `Pleckstrin`/`Catulin`/`Adhesion GPCR` variants |
| Best-HSP ranking mode | `bitscore` | `--selection-mode` | Highest `bit_score`, ties broken by longest `align_len` (`original` available for legacy parity) |
| Best-HSP grouping scope | `query_family` | `--group-by` | One best HSP per `(query, family)` pair (use `analysis/cluster_loci.py` for multi-gene genomic scaffolds) |
| Locus clustering | `merge_distance = 0`, strand-specific | `--merge-distance`, `--merge-strands` | Sweep-line interval clustering across all target proteins (`loci.csv`, `loci.bed`, `loci_summary.csv`) |
| Genomic window size | `2000` nt | `--window-size` | Per-scaffold strand-normalized binning (`--pool-scaffolds` for legacy pooled mode) |
| Genome position limit | `0` (unbounded) | `--genome-limit` | No silent 180 kb truncation on long scaffolds |
| Multifasta sequence source | `query` (degapped `qseq`) | `--sequence-source`, `--keep-gaps` | Extracts translated *T. solium* query peptide by default (`subject` available for UniProt `hseq`) |
| Protein families | 25 families | `--families` / config JSON | Canonical list from Table 2 (with `Pleckstrin Homology Domain` spelling corrected) |

### Key Output Schemas

- **`adhesome_summary.csv`** *(reproduces Tables 3–8 with exact residue-weighted Total identity)*:
  `Protein_Family, Total_BLAST_Hits, DB_Unique_Proteins, Normalized_BLAST_Hits, Total_HSPs, Total_Filtered_HSPs, Avg_Identity_Filtered_HSPs (%), Avg_Filtered_HSP_Align_Length`
- **`loci/loci.csv`** & **`loci/loci.bed`** *(non-redundant putative adhesin loci)*:
  `Locus_ID, Query_Def, Strand, Locus_Start, Locus_End, Locus_Span_nt, Primary_Family, All_Matched_Families, Best_Hit_ID, Best_Hit_Def, Best_BitScore, Best_EValue, Best_Identity (%), Best_Align_Length, Best_QCovHSP (%), Best_SCovHSP (%), Supporting_Hits_Count, Supporting_HSPs_Count`
- **`loci/loci_summary.csv`** *(zero double-counting across families)*:
  `Protein_Family, Non_Redundant_Loci, Avg_Best_Identity (%), Avg_Best_Align_Length, Avg_Best_BitScore, Median_Supporting_Hits`
- **`filtered_hsps.csv`**:
  `Protein_Family, Total_Filtered_HSPs, Avg_Identity_Filtered_HSPs (%), Avg_Filtered_HSP_Align_Length`
- **`best_hsps.csv`**:
  `Protein_Family, Best_HSPs_Count, Avg_QCovHSP, Avg_SCovHSP, Avg_Identity, Avg_Align_Length, Avg_BitScore, Avg_EValue`
- **`best_hsp_records.csv`** *(optional via `--records-output`)*:
  `Query_Def, Protein_Family, Hit_ID, Hit_Def, Strand, Query_Start, Query_End, BitScore, Align_Length, Identity (%), EValue, QCovHSP (%), SCovHSP (%)`
- **`coordinates/resultados_<family>_first_last.csv`**:
  `Query_Def, Hit_ID, Hit_Name, Strand, Window_Coords, Query_Start, Query_End, Sbjct_Start, Sbjct_End`
- **`crossover/crossover_summary_all_families.csv`**:
  `Protein_Family, Total Transcriptomic Hits, Total Genomic Hits, Total Common Hits`
- **`crossover/<family>/common_hits.txt`**:
  Deterministic newline-delimited list of shared `Hit_ID` accessions (auto-falls back to `Hit_Name` for legacy CSVs).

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
