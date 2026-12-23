# Data sources and reproducibility

The [ZIP archive](derived_tables.zip) and [SHA-256 manifest](derived_tables_manifest.json) accompany the [workbook and CSV tables](../manuscript/supplementary_tables/). They provide the numerical inputs for reporting and sensitivity analyses. These are local project files. A permanent external archive and release DOI are pending.

## What is available

| Record | Contents and scope |
| --- | --- |
| [Reporting archive](derived_tables.zip) | Reference counts, benchmark summaries, interval-to-gene assignments, overlap lengths, protein and assembly summaries, RNA quantification and contrast tables, statistical checks and protein detections |
| [Archive manifest](derived_tables_manifest.json) | SHA-256 for the ZIP and each restored file, byte sizes, member names, attribution and external source URLs |
| [Dataset inventory](datasets.json) | Reference builds, genome-derived models, library counts and a separate `historical_survey` section for superseded data |
| [Production record](analysis/production_provenance_manifest.json) | Recorded analyses, decisions and hashes of upstream manifests, including some files outside the reporting archive |
| [Input checksums](raw/inputs_sha256.txt) and [RNA metadata](rnaseq_manifest.json) | Input file identities, run accessions, study groupings and the original analysis design |
| [Figure manifest](../figures/figures_manifest.json) | Table dependencies and fingerprints for the PDF and PNG files |

From the repository root, `python scripts/derived_tables.py restore` verifies the archive and restores the listed file paths. Identical files used under multiple paths share one ZIP member. Direct unzipping would omit the additional paths. `python scripts/derived_tables.py verify` checks the ZIP without extracting it. The [reporting guide](../README.md#reproduce-the-reports) gives the build order.

The package excludes genome and protein sequence files, sequencing reads, indexes, original search outputs and the full reference library. The upstream [UniProt query builder](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/src/fetch_uniprot_adhesins.py) and [MMseqs2 wrapper](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/scripts/run_mmseqs_gpu.sh) are available separately at the linked revision. The original UniProt retrieval and clustering logs were not retained. The checksums identify existing files but cannot recreate missing sequence inputs. The package therefore supports reproduction starting from the archived tables. Synthetic demonstration files are available separately in the source repository.

## Reference builds and counting units

The matched [WBPS18 PRJNA170813](https://parasite.wormbase.org/Taenia_solium_prjna170813/Info/Index/) genome and GFF3 define the gene coordinates. Its 11,237 scaffolds differ from the 13,131 in [GCA_001870725.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001870725.1/), which shares the BioProject. The WBPS18 CDS and mRNA files are gene predictions. Expression measurements come from the RNA studies below.

The Peruvian comparison uses [GCA_002082475.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002082475.1/) and [GCA_002221735.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002221735.1/). The internal key `huancayo` follows [WGS AOMU00000000.1](https://www.ncbi.nlm.nih.gov/nuccore/AOMU00000000.1) and the description of [SAMN01840458](https://www.ncbi.nlm.nih.gov/biosample/SAMN01840458). Its isolate field and [PRJNA183343](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA183343) give Puno. The locality remains unresolved. The combined Peruvian assembly shares source material with the single assembly. The four builds support descriptive consistency checks. See [Pajuelo et al. (2015)](https://doi.org/10.1371/journal.pntd.0004316) for the Peruvian genome comparison.

The frozen UniProtKB 2026_04 collection had 1,015,762 records. [Excluding 195 self records](raw/uniprot/excluded_taxid_6204_records.tsv) before clustering yielded [535,431 representatives](raw/reference_library_manifest_nonself.json). The [inclusive sensitivity library](raw/reference_library_manifest_inclusive.json) had 535,561. The historical 2024 archive URLs and 1,066,030-sequence inventory concern an earlier draft.

MMseqs2 was used for genomes, BLASTX for predicted CDS and BLASTP for proteins. The held-out genome comparison recovered 23 of 24 BLASTX genes, or 23 shared genes in a union of 33. Interval F1 (0.681), covered-base F1 (0.815) and rank correlation for family alignment counts (0.930) missed their prespecified targets. The [benchmark decision](analysis/g4_engine_benchmark/g4_gate_decision.json) was conditional. Agreement between CPU and GPU implementations of MMseqs2 is a separate comparison.

The [configuration](../config/parameters.json) contains general defaults. In S3, the main genome and predicted-CDS profiles have no reciprocal coverage minimum. The 70% reciprocal coverage rule belongs to the strict CDS sensitivity analysis.

**Reading the historical benchmark.** The original decision JSON and production log retain the wording recorded at the time of analysis. Use [Table S2](../manuscript/supplementary_tables/Table_S2.csv) for the corrected interpretation. The two methods each returned five intergenic intervals, with two exact coordinate matches. The 96.2% exonic fraction measures annotation overlap. No mergers were detected under the benchmark criteria. The benchmark cannot exclude every form of intron bridging.

**Reading the alignment counts.** In [Table S3](../manuscript/supplementary_tables/Table_S3.csv), the `Unique_Total` row avoids double counting across reference labels. The genome had 67,805 HSPs after within-hit overlap pruning. Independently, 67,912 HSPs supported the 4,705 intervals. These summaries also differ for the diagnostic and strict CDS searches. [Table S4](../manuscript/supplementary_tables/Table_S4.csv) distinguishes the 35 uniquely assigned intervals with zero exon overlap from the three below the exonic threshold.

**Audit records.** [S1c](../manuscript/supplementary_tables/Table_S1c_Provenance.csv) records 12,345 identical sequences among 12,356 identifiers shared by the WBPS18 CDS and mRNA files. [S7e](../manuscript/supplementary_tables/Table_S7e_Query_Audit.csv) provides counts for 35 ankyrin-repeat queries and 19 sarcomeric or signaling queries. The first group contributed 4,243 labeled alignments to titles mentioning ankyrin. Eighteen of the 35 and all 19 in the second group reached the 500-target reporting limit. Only 10 in the second group had Fibronectin-labeled hits and entered the corresponding regression. How many matches, if any, were omitted is unknown. Archived inputs include the aggregate checks and source fingerprints. The original search XML is excluded.

## Expression and protein evidence

| Source | Interpretation |
| --- | --- |
| [Orrego et al., GSE266860](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266860) | The primary comparison uses three scolex and three vesicular-wall libraries. Matching by sample suffix is provisional, and pig-level independence remains unconfirmed. GEO RSEM and local Salmon results reuse the same libraries. |
| [Culture study, GSE288552](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288552) | The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12085659/) describe pooled RNA from parenchymatous tissue after vesicle removal, including baseline. The source paper and the [GSM8769788 sample title](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8769788) use 120 h for POST. Its protocol field gives a broader 48–120 h collection interval. |
| [Eggs, PRJNA733169](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA733169) | Two low-assignment libraries contribute only descriptive RNA evidence. At mean TPM ≥1, adding eggs raises detection from 68 to 71 of 87 models in the integrated subset of conditions. Using every condition gives 70 and 73, respectively (S5). |
| [Navarrete-Perea et al. (2017), S2 Data](https://doi.org/10.1371/journal.pntd.0005962.s009) | The archive includes the unmodified workbook of proteins from whole-cyst homogenate supernatants. © 2017 Navarrete-Perea et al., [Creative Commons Attribution](https://journals.plos.org/plosntds/article?id=10.1371/journal.pntd.0005962). Support is at the reported protein-entry level. |

The restored `data/analysis/rnaseq_salmon/salmon_index_decoy/duplicate_clusters.tsv` lists the retained and duplicate identifiers for eight CDS pairs and five genomic decoy pairs. Collapsing the eight CDS pairs reduced the number of transcript targets from 12,356 to 12,348. [S1c](../manuscript/supplementary_tables/Table_S1c_Provenance.csv) records the file checksum and counts.

The strict 30% assignment rule retained the culture libraries and excluded the anatomical study. The relaxed 10% rule retained all nine anatomical libraries. Archived names such as `cal10` denote that relaxation. The two egg libraries were descriptive only, so their `cal10_Included` entries in S9a are intentionally blank. Read the Salmon rates as assigned fragments divided by processed fragments. Published mapping percentages use other references and denominators. The original 6 h treatment comparison and secondary culture-versus-baseline contrasts address separate questions.

The original machine-readable labels are retained for joins in the archived inputs. `Tier1_Surface_Secreted_Adhesin` denotes candidate architecture with predicted secretory or transmembrane features. `Secreted_TM` denotes a signal peptide plus a transmembrane segment. Models outside the catalog have no assigned adhesion status. The data do not establish localization or function. Reporting tables label the historical `Broad_Metazoan_Or_Platyhelminth` class as `Non_Flatworm_Metazoa`. The combined percentage in Figure 6A excludes flatworm-only records.

## Refit inputs and release preparation

The restored `data/analysis/revision_statistics/analysis_manifest.json` records software versions, source URLs and checksums. The optional refit uses the [deposited RSEM estimates](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266860/suppl/GSE266860_RAW.tar) and [culture read-count summary](https://raw.githubusercontent.com/dcastanedac/ts-seq/taenia/Data/table_reads_summary.xlsx). The ZIP omits these two external files. The [statistics script](../scripts/revision_statistics.py) verifies both against fixed SHA-256 values when refitting. A mismatch stops the refit so a revised upstream file cannot silently replace the original.

The archived RNA logs do not identify the size-factor method or dispersion fit used. In reporting package `1.0.0-rc.2`, the analysis scripts record both choices in `deseq2_fit` for each new contrast and shared model, or `deseq2_fits` for a new revision analysis. Size factors can use the default method or `poscounts`. Dispersion estimation can use the standard fit or gene-wise estimates after an error. The [source checksum record](../scripts/rc1_source_provenance.json) links the original analysis manifest and the two scripts used then to the versions with logging. The reporting build checks this specific manifest and both pairs of checksums. The historical fit choices remain unknown.

For a new local snapshot, check the list of `path` entries in the manifest against the inputs used by the current tables and figures. Run `python scripts/derived_tables.py build` only from a complete copy. This replaces the ZIP and regenerates the manifest checksums. Verify restoration in a clean copy and compare the reports before distributing the snapshot.

For submission, supply the [Excel workbook](../manuscript/supplementary_tables/Supplementary_Tables_S1_to_S10.xlsx) separately from the supplementary PDF. Keep the CSVs, source revision, archive and manifest together. A future permanent deposit should identify the exact revision, document the sequence exclusions and retain source attribution.
