# Protein architecture, reference annotations and counting units shape the predicted adhesome of *Taenia solium*

Manuscript [PDF](manuscript/Taenia_solium_Adhesome_Manuscript.pdf) · [Word](manuscript/Taenia_solium_Adhesome_Manuscript.docx) | Supplement [PDF](manuscript/Taenia_solium_Adhesome_Supplementary_Materials.pdf) · [Word](manuscript/Taenia_solium_Adhesome_Supplementary_Materials.docx) · [Excel workbook](manuscript/supplementary_tables/Supplementary_Tables_S1_to_S10.xlsx) · [CSV tables](manuscript/supplementary_tables/) · [Figures](figures/) · [Data sources](data/README.md)

This repository accompanies a manuscript in preparation. It asks how counting local alignments, genomic intervals and annotated genes changes the apparent composition of an adhesion-associated repertoire. A second analysis examines where transcripts from that repertoire are expressed.

## Reading the results

**Counting and label assignment change the ranking.** Collagen leads among overlap-pruned genomic alignments (17,553), where labels can overlap. With one primary label per genomic interval, Fibronectin-labeled matches outnumber Lectin-labeled matches at the interval level (735 versus 692). Excluding intergenic intervals reverses the order (598 versus 642). Consolidating assigned intervals into genes widens the gap (261 versus 394). Among 589 models with Fibronectin-labeled matches, 60 have a detectable fibronectin type III domain. Of 64 models with this domain, 60 receive the label. Neither observation establishes fibronectin binding.

**The predicted adhesome is a candidate catalog.** Tier 1 includes 87 protein models with adhesion-related domains and predicted signal peptides or transmembrane segments. All 87 have some alignment support in each of four related assemblies. [Figure 4C](figures/Fig4_cross_assembly_miniprot_completeness.pdf) groups all 87 by the number of assemblies meeting the alignment criteria and lists the 12 exceptions. Complete coverage of a model can still leave its gene boundaries uncertain. Of the 75 that meet the criteria in all four assemblies, one has multiple qualifying placements in Mexico. Whole-cyst proteomics supports 21 entries. These data leave surface exposure, tissue-specific protein abundance and host binding unresolved.

**The anatomical association depends on the analysis.** With nominal pairing, 17 of 76 tested Tier 1 genes met the criteria for higher scolex expression compared with 649 of 9,057 other genes. The odds ratio for meeting those criteria was 3.73 (exact 95% interval 2.03–6.54). Unpaired DESeq2 retained 15 of the 17 calls among 77 evaluable candidates. Among proteins with signal peptides or transmembrane segments, adjustment for topology, coding-sequence length and abundance gave odds ratios of 1.91 (95% CI 1.02–3.59) with nominal pairing and 1.59 (0.83–3.06) without pairing. Salmon and the deposited RSEM quantification use the same six libraries. Pair identities, host independence and the low, tissue-dependent assignment rates limit interpretation.

| Where to look | Evidence |
| --- | --- |
| [S1](manuscript/supplementary_tables/Table_S1.csv) and [S2](manuscript/supplementary_tables/Table_S2.csv) | Source fingerprints and the search benchmark |
| [S3](manuscript/supplementary_tables/Table_S3.csv) and [S4](manuscript/supplementary_tables/Table_S4.csv) | Parallel genome and predicted coding-sequence summaries, interval assignment and gene counts |
| [S5](manuscript/supplementary_tables/Table_S5.csv) and [S6](manuscript/supplementary_tables/Table_S6.csv) | Individual Tier 1 models, additional domain classes and incomplete models |
| [S7](manuscript/supplementary_tables/Table_S7.csv) and [S8](manuscript/supplementary_tables/Table_S8.csv) | Architecture, label transfer and cross-assembly recovery |
| [S9](manuscript/supplementary_tables/Table_S9.csv) | Within-study expression tests, library-level quality checks and sensitivity to design, quantification and gene properties |
| [S10](manuscript/supplementary_tables/Table_S10.csv) | Orthology, whole-cyst protein detections and the tissue-comparison audit |

[Table S9a](manuscript/supplementary_tables/Table_S9a_Salmon_QC.csv) gives separate CDS and decoy fractions for all 32 libraries. [Table S9l](manuscript/supplementary_tables/Table_S9l_Pairing_Range.csv) summarizes the five alternative pair assignments under DESeq2. The 15–18 scolex calls per assignment do not identify the true pairs. Figure S1B uses a separate moderated test. The workbook Glossary explains the archived field names and denominators.

## Local reporting release

Reporting package `1.0.0-rc.3` includes the article, supplement, figures, CSVs, workbook, reporting code, tests, archived inputs and a file manifest. The byline and declarations await author approval. A permanent deposit and DOI are pending. Its version identifies the reporting bundle separately from the software version in the citation file.

After rebuilding all outputs, run these commands from the project root to create and verify the package.

```bash
python scripts/package_reporting_release.py build
python scripts/package_reporting_release.py verify
```

Keep the ZIP and its SHA-256 file together in `releases/`. To check the pair independently, run `sha256sum -c taenia-solium-adhesome-1.0.0-rc.3.zip.sha256` in their directory. Extract the ZIP and follow the instructions below from its top-level folder. The embedded `release_manifest.json` lists file sizes and SHA-256 checksums. The smaller input archive inside the package has its own manifest.

## Reproduce the reports

Use the code, [archive](data/derived_tables.zip) and [manifest](data/derived_tables_manifest.json) from the same revision. Run commands from the repository root in a fresh copy. Restoration uses only Python's standard library, verifies SHA-256 checksums and refuses to overwrite differing files. Reporting commands replace the corresponding generated outputs.

```bash
python scripts/derived_tables.py verify
python scripts/derived_tables.py restore
python -m pip install -e '.[publication,dev]'
python -m scripts.summarize_ankyrin_overlap
python scripts/build_supplementary_tables.py
```

The workbook and CSVs can be rebuilt offline from the restored tables and checked-in figures once dependencies are installed. Run `python -m pytest -q tests/test_derived_tables.py` to check archive integrity, coverage of figure inputs and restoration safeguards. The overlap summary uses archived counts of query spans and overlapping lengths. [Data availability](data/README.md) explains what the archive covers and which upstream steps cannot be reconstructed from it.

### Optional statistical refit

The archive contains the fitted results and their input checksums. The four anatomical DESeq2 checks reproduced the ten previous statistical tables exactly. All four fits and the five alternative Salmon pairings used default size factors and standard dispersion estimation. The [fit records](data/README.md#refit-inputs-and-release-preparation) cover these checks only. Historical choices for the culture and human–porcine wall models remain unknown. The statistical refit used NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3 and statsmodels 0.14.5. To recalculate the revision analyses from gene-level estimates, use R with DESeq2 1.50.2. Put `Rscript` on the search path or set `RSCRIPT_BIN` to its full path. The following command fetches two missing source tables, verifies their checksums and updates the cached analyses. Omit the flag if both downloads are already present.

```bash
python scripts/revision_statistics.py --fetch-inputs
```

### Figures and manuscript editions

The archived plots were rendered with Python 3.13, Matplotlib 3.11.2 and Liberation Sans. Install the Liberation font family for the manuscripts. The figure command writes vector PDFs, 300 dpi PNGs and the [figure manifest](figures/figures_manifest.json). Rebuild the tables after changing figures so the provenance sheet records the new file hashes. Font and renderer versions can affect these hashes.

```bash
python scripts/generate_publication_figures.py
python scripts/build_supplementary_tables.py --refresh-provenance
```

The [main text](manuscript/manuscript.md) and [supplement](manuscript/supplementary_materials.md) are the editable sources for the DOCX and PDF editions. The export uses Typst 0.15 and Pandoc 3.14. Set `ADHESOME_PDF_BIN` to the directory containing both executables, then run `python scripts/export_manuscript_docx_pdf.py`.

### Historical examples and citation

The full [source repository](https://github.com/alenben10/taenia-solium-adhesome) also includes an earlier demonstration notebook, synthetic fixtures and pipeline scripts. These historical materials are outside the reporting package. The publication dependencies are in [pyproject.toml](pyproject.toml).

Cite the software using [CITATION.cff](CITATION.cff) and record the exact commit used. The [MIT license](LICENSE) applies to the code. Please credit the original data providers under their respective terms.
