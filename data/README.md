# Data Directory & Exact Input Provenance Guide

This directory stores:
- [`datasets.json`](datasets.json): Machine-readable manifest of every public input dataset, accession, assembly metadata, and verified download URL used in **Landa et al. (2025)**.
- [`demo/`](demo/): Reduced, self-contained synthetic dataset tracked in Git for fast (<3 seconds) end-to-end verification and notebook execution.
- `raw/`: Raw downloaded genomes/transcriptomes, compiled BLAST protein databases, BLASTX XML outputs, and extracted raw metrics (git-ignored except `.gitkeep`).
- `analysis/`: Downstream filtered HSP tables, best-HSP tables, publication summaries, 2,000-nt windowed multifastas, genomic coordinate tables, and genomic–transcriptomic crossovers (git-ignored except `.gitkeep`).

---

## 1. Automated Download of Public Inputs

All publicly archived *Taenia solium* genomic and transcriptomic FASTA inputs can be downloaded and decompressed directly into `data/raw/` using:

```bash
bash scripts/download_data.sh --all
```

Preview URLs and local destination paths without downloading:
```bash
bash scripts/download_data.sh --all --uniprot-urls --dry-run
```

---

## 2. Exact Genomic & Transcriptomic Inputs (Table 1 Metadata & Verified URLs)

### *Taenia solium* Genome Assemblies (NCBI TaxID: `6204`)

| Dataset | Accession | Assembly Name | BioProject / BioSample | Isolate / Origin | Size (bp) | Scaffolds / Contigs | Contig N50 / L50 | GC% | Level | Release Date | Direct FASTA Download |
|---|---|---|---|---|---:|---:|---:|---:|---|---|---|
| **Mexican Genome** | [`GCA_001870725.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001870725.1/) | `MEX_genome_complete.1-6-13` | [`PRJNA170813`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA170813) / `SAMN01090682` | `TsM` (Mexico) | 129,810,970 | 13,131 / 13,166 | 165,332 bp / 194 | 42.5 | Scaffold | 2016-11-07 | [`_genomic.fna.gz`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/870/725/GCA_001870725.1_MEX_genome_complete.1-6-13/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.fna.gz) |
| **Peruvian–Huancayo Genome** | [`GCA_002082475.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002082475.1/) | `Taenia_v01` | [`PRJNA183343`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA183343) / `SAMN01840458` | `Huancayo` (Peru) | 114,429,812 | 17,123 / 17,123 | 39,820 bp / 781 | 42.5 | Contig | 2017-04-10 | [`_genomic.fna.gz`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/082/475/GCA_002082475.1_Taenia_v01/GCA_002082475.1_Taenia_v01_genomic.fna.gz) |
| **Peruvian–Puno/Huancayo Hybrid** | [`GCA_002221735.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002221735.1/) | `solium_assembly_v2.54` | [`PRJNA183343`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA183343) / `SAMN03144737` | `Puno/Huancayo` (Peru) | 116,371,091 | 17,271 / 17,271 | 44,046 bp / 722 | 42.5 | Contig | 2017-07-19 | [`_genomic.fna.gz`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/002/221/735/GCA_002221735.1_solium_assembly_v2.54/GCA_002221735.1_solium_assembly_v2.54_genomic.fna.gz) |
| **Chinese Genome** | *Not in NCBI/ENA* | Hou et al. (2009) | — | China | 128,400,000 | 0 / 5,651 | 293,000 bp / 106 | 43.02 | Scaffold | 2009 | *Obtain from original authors; place at `data/raw/genomes/china_genome.fna`* |

*Sequencing technologies (NCBI metadata):* `GCA_001870725.1` (`454; Illumina GAIIx`, submitter: *Taenia solium Genome Consortium*), `GCA_002082475.1` (`Illumina HiSeq`, submitter: *NIAID*), `GCA_002221735.1` (`454; Illumina HiSeq`, submitter: *NIAID*).

### *Taenia solium* Larval Transcriptome (`PRJNA170813`, WormBase ParaSite `WBPS18`)

| Dataset | Release | BioProject | Portal | Exact File & Direct Download URL |
|---|---|---|---|---|
| **Larval CDS Transcripts** | WormBase ParaSite `WBPS18` | [`PRJNA170813`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA170813) | [WormBase ParaSite](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) | [`taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa.gz`](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa.gz) |
| **Larval mRNA Transcripts** | WormBase ParaSite `WBPS18` | [`PRJNA170813`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA170813) | [WormBase ParaSite](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) | [`taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa.gz`](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa.gz) |

---

## 3. Adhesin-Like Reference Protein Library (Table 2 Provenance)

- **Source Databases & Archived Releases:**
  - **UniProtKB/Swiss-Prot `2024_05`** — [Portal](https://www.uniprot.org/uniprotkb) · [Archived Release Tarball (`uniprot_sprot-only2024_05.tar.gz`)](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_05/knowledgebase/uniprot_sprot-only2024_05.tar.gz)
  - **UniProtKB/TrEMBL `2024_03`** — [Portal](https://www.uniprot.org/uniprotkb) · [Archived Release Tarball (`knowledgebase2024_03.tar.gz`)](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2024_03/knowledgebase/knowledgebase2024_03.tar.gz)
  - **Programmatic REST API:** [`https://rest.uniprot.org/uniprotkb/stream`](https://rest.uniprot.org/uniprotkb/stream)
- **Pfam / InterPro Domain Accessions Cited:**
  - [`PF00041`](https://www.ebi.ac.uk/interpro/entry/pfam/PF00041/) (Fibronectin type III domain)
  - [`PF05720`](https://www.ebi.ac.uk/interpro/entry/pfam/PF05720/)
  - [`PF07675`](https://www.ebi.ac.uk/interpro/entry/pfam/PF07675/)
- **`protein_name` Filter Keywords:** `Adhesins`, `Cadherins`, `Collagens`, `Catenins`, `Fibronectins`, `Adhesion Protein FadA`, `Cantulin Alpha`, `Cell-cell Adhesion`, `Claudin`, `GAIN domain`, `Immunoglobulin`, `Integrin`, `Invasin`, `Laminin`, `Lectin`, `Intercellular adhesion molecules`, `Plekstrin Homology Domain`, `Selectin Superfamily`, `Triple Helix Repeat`.
- **Redundancy Reduction & Title Deduplication:**
  1. Cluster near-duplicates at 90% sequence identity with **CD-HIT v4.8.1** (`-c 0.90`).
  2. Deduplicate identical FASTA headers with `src/prepare_reference_db.py` (reproducing Linux `unique_term`) to yield **1,066,030 sequences across 25 protein groups** (exact Table 2 counts are logged in [`datasets.json`](datasets.json)).
  3. Format as a protein BLAST database using `scripts/build_blast_db.sh` (`makeblastdb -dbtype prot`).

---

## 4. Data Flow and Directory Layout

```text
data/
├── datasets.json                  # Machine-readable input manifest (accessions, metadata, URLs)
├── demo/                          # Tracked reduced synthetic dataset (<3 s runtime)
│   ├── reference_adhesins_demo.fasta
│   ├── blastx_genome_demo.xml
│   └── blastx_transcriptome_demo.xml
├── raw/                           # Generated by scripts/ and src/ (git-ignored)
│   ├── genomes/                   # Downloaded NCBI genome FASTAs (scripts/download_data.sh)
│   ├── transcriptome/             # Downloaded WBPS18 CDS & mRNA FASTAs (scripts/download_data.sh)
│   ├── blast_db/                  # Compiled protein BLAST DB (scripts/build_blast_db.sh)
│   ├── blast_xml/                 # Raw BLASTX XML -outfmt 5 (scripts/run_blastx.sh)
│   └── <dataset>/                 # Extracted raw metrics tables (src/prepare_raw_metrics.py)
└── analysis/                      # Generated by analysis/ scripts (git-ignored)
    ├── <dataset>/                 # Filtered HSPs, best-HSP summaries/records, Tables 3–8,
    │                              # 2,000-nt window multi-FASTAs, coordinates & crossovers
    └── comparison/                # Cross-assembly comparative tables (analysis/compare_datasets.py)
```

---

## 5. Reduced Demo Dataset (`data/demo/`)

The `data/demo/` directory provides a realistic, self-contained synthetic dataset designed for fast (<3 seconds) end-to-end execution, automated testing, and notebook verification:

- `reference_adhesins_demo.fasta`: 32 UniProt-style reference protein sequences covering 16 adhesion-related protein families (140–240 aa each).
- `blastx_genome_demo.xml`: Well-formed NCBI BLASTX XML (`-outfmt 5`) across 7 synthetic *T. solium* queries (`Tsol_locus_001_FN`–`Tsol_locus_006_Adhesin_Catenin_GAIN` plus the multi-window `Tsol_scaffold_FN_cluster`, 21 hits total), covering valid HSPs (`align_len >= 50`, `E <= 1e-10`, `identity >= 30%`, `qcovhsp >= 70%`, `scovhsp >= 70%`), exact inclusive boundary passes (`evalue == 1e-10`, `identity == 30.0%`), negative-control exclusions (`align_len == 49`, `evalue == 1e-09`, `identity == 29.3%`, `qcovhsp`/`scovhsp < 70%`), nested/overlapping HSPs, multi-hit query–family deduplication, multi-family descriptions, plural matching, and `Fibronectin` hits spanning four 2,000-nt genomic windows (`0-2000` through `6000-8000`).
- `blastx_transcriptome_demo.xml`: Well-formed NCBI BLASTX XML (`-outfmt 5`) across 4 synthetic larval transcripts (`TsM_000120100.1_FN`, `TsM_000240200.1_Lectin_Cadherin`, `TsM_000380300.1_Integrin_ECM`, `TsM_000490400.1_Claudin_ICAM`, 14 hits total), combining 8 shared genomic `Hit_def` matches and 6 transcriptome-unique hits for cross-referencing.

Run the entire pipeline on the demo dataset with:

```bash
bash scripts/run_pipeline.sh --demo
```
