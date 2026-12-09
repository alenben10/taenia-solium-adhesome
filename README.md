# *Taenia solium* Adhesome Mapping Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)

Reproducible bioinformatics pipeline accompanying:

> **Genome/transcriptome-scale mapping of the *Taenia solium* adhesome reveals a redundant fibronectin-like arsenal potentially driving early host attachment**
> Mishell Landa, María B. Balta, Alen Zimic, Patricia Sheen, Robert H. Gilman, Hector H. García, and Mirko Zimic (for the Cysticercosis Working Group in Peru, CWGP).

This repository organizes, standardizes, and removes all hard-coded paths from the computational scripts used in the study while preserving the **exact algorithms, protein-family definitions, and filtering thresholds** reported in the manuscript.

---

## Repository Structure & Data Flow

```text
taenia-solium-adhesome/
├── config/
│   └── parameters.json                     # Canonical 25 protein families & exact thresholds
├── scripts/                                # Environment setup, BLAST+ execution, full pipeline
│   ├── setup_env.sh                        # Conda (Bioconda + BLAST+) or venv setup
│   ├── build_blast_db.sh                   # makeblastdb (-dbtype prot) -> data/raw/blast_db/
│   ├── run_blastx.sh                       # blastx (-outfmt 5)       -> data/raw/blast_xml/
│   └── run_pipeline.sh                     # End-to-end pipeline (--demo or custom datasets)
├── src/                                    # Core reusable library & raw-metric extraction (/src -> data/raw)
│   ├── config.py                           # Parameters, defaults, JSON config loader
│   ├── families.py                         # 25-family regex/substring classifiers & FASTA counter
│   ├── blast_parser.py                     # Streaming BLAST XML (-outfmt 5) parser (constant RAM)
│   ├── hsp_filters.py                      # HSP validity, non-nested filters, best-HSP selector
│   └── prepare_raw_metrics.py              # CLI: BLAST XML + DB FASTA -> data/raw/<dataset>/
├── analysis/                               # Downstream analysis scripts (/analysis -> data/analysis)
│   ├── count_hits_and_hsps.py              # Total BLAST Hit IDs & unfiltered HSPs per family
│   ├── filter_hsps.py                      # Filtered non-nested HSP counts, weighted identity & length
│   ├── count_best_hsp.py                   # Best valid HSP per hit (coverage, identity, E-value)
│   ├── summarize_adhesome.py               # Publication summary tables (Tables 3–8)
│   ├── extract_multifasta_windows.py       # 2,000-nt windowed multifasta extraction per family
│   ├── extract_coordinates.py              # First/last non-nested HSP genomic coordinates per family
│   └── cross_genomic_transcriptomic.py     # Genomic vs. transcriptomic Hit_Name intersection
├── data/
│   ├── README.md                           # Public NCBI accessions, UniProtKB library & data layout
│   ├── demo/                               # Reduced synthetic dataset (~20 hits) for fast replication
│   ├── raw/                                # Raw BLAST DBs, BLASTX XMLs & raw metrics (gitignored)
│   └── analysis/                           # Filtered tables, FASTAs, coordinates & crossovers (gitignored)
├── notebooks/
│   └── 01_taenia_solium_adhesome_pipeline_demo.ipynb  # Fast end-to-end reproducible walkthrough
└── tests/                                  # Unit, integration & exact original-script parity tests
```

### Clear Data Flow

```text
  Public Genomes / Transcriptome (.fa)      UniProtKB Adhesin Library (.fasta)
                 │                                         │
                 │                        scripts/build_blast_db.sh (makeblastdb)
                 │                                         ▼
                 │                               data/raw/blast_db/
                 └───────────────► scripts/run_blastx.sh (blastx -outfmt 5)
                                                           ▼
                                                 data/raw/blast_xml/
                                                           │
                                    src/prepare_raw_metrics.py (+ optional DB FASTA)
                                                           ▼
                                               data/raw/<dataset>/
                                      (db_protein_counts.csv, raw_hit_ids.csv, raw_hsps.csv)
                                                           │
                                                     analysis/*.py
                                                           ▼
                                              data/analysis/<dataset>/
                        ┌──────────────────────┬───────────────────────┬──────────────────────┐
                        ▼                      ▼                       ▼                      ▼
              adhesome_summary.csv        best_hsps.csv     multifasta_windows/       coordinates/
              (Tables 3–8 format)                            (*.fasta per 2kb)     (*_first_last.csv)
                                                                                              │
                                                                  analysis/cross_genomic_transcriptomic.py
                                                                                              ▼
                                                                                  data/analysis/crossover/
                                                                              (common_hits.txt, summary tables)
```

---

## Quick Start

### 1. Environment Setup

**Option A — Conda (recommended, includes NCBI BLAST+ via Bioconda):**
```bash
bash scripts/setup_env.sh --mode conda
conda activate taenia-solium-adhesome
```

**Option B — Python `venv` (analysis & notebook only, or with system `ncbi-blast+`):**
```bash
bash scripts/setup_env.sh --mode venv
source .venv/bin/activate
```

### 2. Fast Replication on the Reduced Demo Dataset (~3 seconds)

Because screening 1,066,030 reference proteins against four full *T. solium* genome assemblies is computationally intensive, the repository ships with a reduced dataset in [`data/demo/`](data/demo/) that exercises every filtering rule, windowing step, and genomic–transcriptomic crossover in seconds:

```bash
bash scripts/run_pipeline.sh --demo
```

Or open and run the self-contained walkthrough notebook:
```bash
jupyter notebook notebooks/01_taenia_solium_adhesome_pipeline_demo.ipynb
```

### 3. Running the Full Pipeline on Real Data

See [`data/README.md`](data/README.md) for public genome accessions (`GCA_001870725.1`, `GCA_002082475.1`, `GCA_002221735.1`, Chinese assembly, larval transcriptome `PRJNA170813`) and reference adhesin database details.

```bash
# 1. Build the BLAST protein database (-> data/raw/blast_db/)
bash scripts/build_blast_db.sh \
  -i data/raw/adhesins_uniprot_cdhit90.fasta \
  -o data/raw/blast_db/adhesins_db

# 2. Run BLASTX against a T. solium genome or transcriptome (-> data/raw/blast_xml/)
bash scripts/run_blastx.sh \
  -q data/raw/mexico_genome.fna \
  -d data/raw/blast_db/adhesins_db \
  -o data/raw/blast_xml/mexico_blastx.xml \
  -t 7

# 3. Run all downstream Python analyses (-> data/raw/<dataset>/ & data/analysis/<dataset>/)
bash scripts/run_pipeline.sh \
  --dataset mexico \
  --genome-xml data/raw/blast_xml/mexico_blastx.xml \
  --transcriptome-xml data/raw/blast_xml/transcriptome_cds_blastx.xml \
  --db-fasta data/raw/adhesins_uniprot_cdhit90.fasta
```

Every analysis script can also be invoked standalone with `--help` to inspect or override any parameter:

```bash
python -m analysis.filter_hsps -i data/demo/blastx_genome_demo.xml -o data/analysis/demo/filtered_hsps.csv
python -m analysis.summarize_adhesome --xml data/demo/blastx_genome_demo.xml --db-fasta data/demo/reference_adhesins_demo.fasta -o data/analysis/demo/adhesome_summary.csv
python -m analysis.extract_multifasta_windows -i data/demo/blastx_genome_demo.xml -o data/analysis/demo/multifasta_windows --families Fibronectin --window-size 2000 --genome-limit 180000
python -m analysis.extract_coordinates -i data/demo/blastx_genome_demo.xml -o data/analysis/demo/coordinates
python -m analysis.cross_genomic_transcriptomic --genomic-dir data/analysis/demo/genome/coordinates --transcriptomic-dir data/analysis/demo/transcriptome/coordinates -o data/analysis/demo/crossover
```

---

## Preserved Methods & Parameters

All scientific defaults live in [`config/parameters.json`](config/parameters.json) and [`src/config.py`](src/config.py) and match the original manuscript scripts verbatim:

| Parameter | Default Value | Description |
|---|---|---|
| BLAST output format | `-outfmt 5` | NCBI BLAST XML |
| BLAST database type | `-dbtype prot` | Protein reference library |
| BLAST threads | `-num_threads 7` | Configurable via `-t` |
| Minimum alignment length | `> 50` aa | Strict `>` threshold |
| Maximum E-value | `<= 1e-10` | Significance cutoff |
| Minimum sequence identity | `> 30%` | Strict `>` threshold (`identities / align_len * 100`) |
| Genomic window size | `2000` nt | Window binning for multifasta & coordinate tables |
| Genome position limit | `180000` nt | Default upper bound for windowed multifasta extraction |
| Protein families | 25 families | Canonical UniProtKB adhesin-related groups (Table 2) |

### Mapping from Original Study Scripts

| Original Script / Note | Refactored Location | Notes |
|---|---|---|
| `Crear un environment` / `Descargar BLAST en Environment` | `scripts/setup_env.sh`, `environment.yml`, `requirements.txt` | Reproducible Conda + Bioconda & venv setup |
| `Código para Blasteo` | `scripts/build_blast_db.sh`, `scripts/run_blastx.sh` | Parameterized `makeblastdb` & `blastx`, no hardcoded hosts/paths |
| `total_Hit_IDs.py` & `total_Hsps.py` | `src/prepare_raw_metrics.py`, `analysis/count_hits_and_hsps.py` | Streaming single-pass XML parser; fixed hardcoded XML/CSV names |
| `filtrado_hsp_mish.py` | `analysis/filter_hsps.py` | Preserves non-nested length filter, plural word regex & weighted identity |
| `Count_Best_Hsp.py` | `analysis/count_best_hsp.py` | Preserves exact best-HSP selection, coverage, identity & E-value means |
| `multifasta_window_2000.py` | `analysis/extract_multifasta_windows.py` | Parameterized families, window size, genome limit & output directory |
| `Genomica_coordenadas.py` *(incl. first/last HSP)* | `analysis/extract_coordinates.py` | Per-family `resultados_<family>_first_last.csv` tables |
| `trancript_genom_cruce.py` | `analysis/cross_genomic_transcriptomic.py` | Single-pair & batch directory genomic–transcriptomic intersection |
| *(Paper Tables 3–8 assembly)* | `analysis/summarize_adhesome.py` | Combines raw counts, filtered HSPs & DB normalization into publication tables |

---

## Testing & Verification

Run the automated test suite (including direct parity checks against the original Notion script algorithms):

```bash
pytest -v
```

---

## Citation

If you use this code or pipeline in your research, please cite our study using [`CITATION.cff`](CITATION.cff) or the manuscript reference above.

## License

Released under the [MIT License](LICENSE).
