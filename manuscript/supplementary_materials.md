# Supporting methods, figures and tables

[Table index and legends](#supplementary-table-index-and-legends) · Supplementary Figures S1 and S2

The analyses distinguish sequence matches, genomic intervals, annotated genes and proteins with predicted adhesion-related architecture. A protein can contribute many matches and a gene can span several intervals. The term *Tier 1* denotes a candidate with compatible domain and topology predictions. Neither expression nor detection in a cyst extract establishes surface exposure or host binding.

## Supplementary Methods

### Reference sequences and library construction

WormBase ParaSite release 18 (WBPS18, PRJNA170813) supplied the reference genome, GFF3 annotation, coding sequences (CDS), mRNA, proteins and Compara orthologs. The additional GenBank assemblies were Mexico (GCA_001870725.1), GCA_002082475.1 and Puno/Huancayo (GCA_002221735.1). All reference-coordinate analyses used the matched WBPS18 bundle. The two paths for each of the CDS and mRNA FASTAs in Table S1 have identical checksums. Only the CDS sequences entered the translated transcript search and Salmon target index.

The historical label `huancayo` identifies GCA_002082475.1 in the archived files. The [WGS record](https://www.ncbi.nlm.nih.gov/nuccore/AOMU00000000.1) names Huancayo. [PRJNA183343](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA183343) and the isolate field in [SAMN01840458](https://www.ncbi.nlm.nih.gov/biosample/SAMN01840458) name Puno, but the same BioSample description mentions Huancayo. Nuclear span and N50 (114.43 Mb and 39,820 bp) resemble the Huancayo values in [Pajuelo et al.](https://doi.org/10.1371/journal.pntd.0004316) (114.61 Mb and 39,744 bp). These metrics cannot settle provenance. The [combined assembly](https://www.ncbi.nlm.nih.gov/biosample/SAMN03144737) shares Peruvian material. The Mexican builds share PRJNA170813. We therefore summarize consistency across four builds without an inferential slope test.

The frozen UniProtKB release was 2026_04. The following inclusive query is the output (wrapped at Boolean operators) of the repository's [query builder](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/src/fetch_uniprot_adhesins.py) for the FASTA stream at `https://rest.uniprot.org/uniprotkb/stream` (`format=fasta`). It covers reviewed and unreviewed entries. The local source collection retains the FASTA and checksum but lacks the original HTTP request and clustering log. The query and CD-HIT invocation below reconstruct the repository settings. The frozen sequences define the analyzed population.

```text
(protein_name:"Adhesin" OR
 protein_name:"Cadherin" OR
 protein_name:"Catenin" OR
 protein_name:"Collagen" OR
 protein_name:"Fibronectin" OR
 protein_name:"Alpha catulin" OR
 protein_name:"alpha-catulin" OR
 protein_name:"catulin alpha" OR
 protein_name:"catulin-alpha" OR
 protein_name:"cantulin alpha" OR
 protein_name:"Adhesion" OR
 protein_name:"Claudin" OR
 protein_name:"GAIN domain" OR
 protein_name:"Immunoglobulin" OR
 protein_name:"Integrin" OR
 protein_name:"Intercellular adhesion molecule" OR
 protein_name:"Invasin" OR
 protein_name:"Laminin" OR
 protein_name:"Lectin" OR
 protein_name:"Pleckstrin Homology Domain" OR
 protein_name:"plekstrin homology domain" OR
 protein_name:"pleckstrin homology" OR
 protein_name:"Selectin" OR
 protein_name:"Triple Helix Repeat" OR
 protein_name:"Vimentin" OR
 protein_name:"Protocadherin" OR
 protein_name:"Dystrophin" OR
 protein_name:"Cell-cell adhesion" OR
 protein_name:"Bacteria adhesin" OR
 protein_name:"bacterial adhesin" OR
 protein_name:"Aggrecan" OR
 protein_name:"Adhesion GPCr" OR
 protein_name:"adhesion g-protein coupled receptor" OR
 protein_name:"adhesion g protein-coupled receptor" OR
 protein_name:"adhesion g-protein-coupled receptor" OR
 xref:pfam-PF00041 OR
 xref:pfam-PF05720 OR
 xref:pfam-PF07675)
```

The non-self selection applied the equivalent of `(<inclusive query>) AND NOT (organism_id:6204)` locally to FASTA headers before clustering. The inclusive control retained every taxon. For each input, the CD-HIT settings were `cd-hit -i INPUT -o REPRESENTATIVES -c 0.90 -n 5 -aS 0.80 -T 8 -M 0` (90% identity, word length 5, coverage of at least 80% of the shorter sequence). Full-title deduplication followed clustering. The same word-boundary, plural and alias rules (`word_plural`, [family definitions](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/src/families.py)) assigned titles to 25 families. A representative could match more than one family. Family-specific normalized hits divide the raw hit count by the corresponding number of library representatives.

### Benchmark comparisons and full searches

The benchmark design specified seed 2026. The scaffold panel contained 1,883,952 bp in three equal strata of ten WBPS18 sequences each, comprising high-exon, medium-genic and unannotated (zero-gene) scaffolds. The CDS panel included the 50 longest transcripts and 350 randomly sampled transcripts. The design record lists scaffold identifiers, and the two benchmark FASTAs preserve panel membership. The same panels informed method selection and the performance estimates reported here.

The benchmark used NCBI BLASTX XML as the comparator for both panels. MMseqs2 tested ORF translation with zero alternative alignments on each panel and ten alternatives on CDS. The ten-alternative CDS benchmark used `--max-seqs 500 --alt-ali 10`, increasing both the reporting limit and the number of alternatives relative to the zero-alternative run. DIAMOND used very-sensitive mode on both panels, with a second scaffold search using range culling and a frameshift penalty of 15. A separate comparison used GPU MMseqs2 as the reference for CPU MMseqs2. Production used MMseqs2 build `ae60ef69` on genomic assemblies and NCBI BLAST+ 2.17.0+ on CDS and proteins. The [MMseqs2 wrapper](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/scripts/run_mmseqs_gpu.sh) supports `--min-length`. Production whole-genome searches used `--gpu 0 -s 5.7 --min-length 50`, overriding the pre-G4 GPU defaults in [parameters.json](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/config/parameters.json). The following command templates use symbolic file names and database prefixes. `QUERY_DB` is the nucleotide database created from the assembly, and `REF_MM` and `REF_BLAST` are the corresponding protein databases. The inclusive control substituted its own reference database for the two WBPS18 nucleotide searches.

```bash
# Benchmark panels
blastx -query PANEL.fa -db REF_BLAST -out PANEL.xml -outfmt 5 -num_threads 8 -evalue 0.001
mmseqs search PANEL_DB REF_MM RESULT TMP --gpu 1 --search-type 2 -a --threads 4 \
  -e 0.001 --max-seqs 300 --translation-mode 0 --alt-ali 0

# Benchmark CDS only, ten alternatives
mmseqs search CDS_PANEL_DB REF_MM RESULT_ALT10 TMP_ALT10 --gpu 1 --search-type 2 -a --threads 4 \
  -e 0.001 --translation-mode 0 --max-seqs 500 --alt-ali 10

# Full genomes
mmseqs createdb ASSEMBLY.fa QUERY_DB
mmseqs search QUERY_DB REF_MM RESULT TMP --gpu 0 -s 5.7 --search-type 2 -a \
  --threads 8 -e 0.001 --max-seqs 300 --translation-mode 0 --min-length 50 --alt-ali 0
mmseqs convertalis QUERY_DB REF_MM RESULT GENOME.tsv --format-mode 4 \
  --format-output query,target,nident,alnlen,evalue,qstart,qend,tstart,tend,bits,qlen,tlen,qheader,theader,qaln,taln

# WBPS18 CDS and proteins
blastx -query CDS.fa -db REF_BLAST -out CDS.xml -outfmt 5 -num_threads 6 -evalue 1e-5
blastx -query CDS.fa -db INCLUSIVE_BLAST -out CDS_inclusive.xml -outfmt 5 -num_threads 14 -evalue 1e-5
blastp -query PROTEIN.fa -db REF_BLAST -out PROTEIN.xml -outfmt 5 -num_threads 8 -evalue 1e-5
```

A high-scoring segment pair (HSP) passed the common filter at alignment length ≥50 amino acids, E value ≤10⁻¹⁰ and identity ≥30%. Genome and diagnostic CDS profiles imposed no coverage floor. The strict CDS profile additionally required ≥70% coverage of both query and subject by the same HSP. Coverage was the inclusive coordinate span divided by full sequence length in the corresponding units, capped at 100%. For genomic and CDS HSP summaries, we removed lower-ranked same-strand overlaps within each hit, prioritizing higher bit scores, lower E values, longer alignments and then query coordinates. Mean identity was weighted by alignment length. For interval construction we independently pooled all threshold-passing family HSPs across targets before overlap pruning. Summing the supporting HSP count over intervals gives the size of this second pool (Table S3). Crossover analyses intersected unique reference `Hit_ID` sets within each family between WBPS18 genomic and diagnostic CDS hits.

### Interval construction, concordance and gene reconciliation

Overlapping or directly adjacent intervals on the same query and strand were merged with a gap allowance of zero. The representative HSP ranked first by decreasing bit score, increasing E value, decreasing alignment length and hit identifier. Its most specific family took precedence over the umbrella labels Adhesion and Adhesin, with ties resolved by the configured family order. Each interval contributed one primary family.

For the benchmark, same-strand interval pairs on a common query were matched greedily in descending order of intersection over union (IoU ≥0.5), using each interval at most once. Interval F1 was twice the matched-pair count divided by the sum of reference and candidate counts. Base-pair F1 used twice the shared span divided by the sum of covered spans. The split and merge audit counted overlaps covering at least 10% of the shorter interval, independently of the one-to-one matching. A reference interval with multiple candidate overlaps counted as split. A candidate overlapping multiple references counted as merged. Family agreement used matched pairs. Pearson and Spearman coefficients compared family-level counts.

WBPS18 intervals were intersected with GFF3 genes on the corresponding sequence and strand. A unique gene overlap was exonic if the larger of the merged exon and merged CDS overlaps reached the smaller of 15 bp and the interval length. The archived `Annotated_Intronic_Intervals` field pools the other 38 unique assignments in the non-self search. Of these, 35 had no exon overlap. The remaining three had exclusively exonic overlap below threshold (7, 9 and 13 bp). Omitting them retained 2,054 assigned genes, including 259 with Fibronectin and 394 with Lectin labels (Table S4). Multiple compatible genes, opposite-strand-only overlaps, intergenic intervals and sequence identifier mismatches were recorded separately. For each primary family we divided the number of exonic intervals by the number of genes with exonic support. This ratio can include discontinuous alignments or repeated domains within a single exon. A sensitivity analysis used the same merged overlap divided by the full inclusive interval length. Requiring a fraction ≥0.50 retained 4,205/4,258 exonic intervals and 2,032/2,049 exonic genes (Table S4). Totals deduplicate genes across families.

### Protein architecture and evidence tiers

BLASTP supplied homology evidence independently of the Pfam and topology classifications. Protein summaries counted every threshold-passing HSP without overlap pruning. A match to the title of a target protein assigned all qualifying HSPs for that target to the corresponding legacy family, regardless of which domain aligned. HMMER 3.4 `hmmsearch` scanned Pfam-A against WBPS18 proteins with `--domE 1e-5`. Domain calls required an independent E value ≤10⁻⁵ and a nonnegative domain score. After removing Pfam version suffixes, domains were ranked by increasing independent E value, decreasing score, envelope start and accession. A lower-ranked envelope was discarded if it overlapped at least half the shorter envelope of a retained pair. The remaining envelopes, in sequence order, defined the architecture.

TMbed runs of at least five signal-peptide residues, five helical residues or three β-strand residues defined signal, helix and strand calls, respectively. DeepSig supplied the eukaryotic signal-peptide call. When the two signal predictions disagreed, topology was ambiguous and the TMbed segment counts were retained. When SP calls agreed, we distinguished SP alone, SP plus TM, TM alone and neither. A DeepSig-only negative left membrane status unknown. Archived category names such as `Secreted` and `Intracellular` encode predicted features. They do not establish localization.

The [classification code](https://github.com/alenben10/taenia-solium-adhesome/blob/cd3669902e205297de599927ed20247775d8c7ef/analysis/deconvolve_adhesome.py) includes FNIII (PF00041, `fn3`) and all six Ig profiles (PF00047, PF07679, PF07686, PF08205, PF13895 and PF13927) in `CANONICAL_ADHESION_ECM_PFAMS`. The list covers selected extracellular matrix and cell adhesion architectures. It omits the Fasciclin and `Integrin_A_Ig_3` domains. A model can therefore match an adhesion-related reference yet lack a qualifying domain. The following rules apply in order.

1. An FNIII or Ig domain with a kinase, phosphatase or sarcomeric marker assigned a model to Tier 2 sarcomeric/signaling regardless of topology.
2. Among remaining models, the high-repeat class (≥5 combined FNIII/Ig domains) took precedence. Compatible SP or TM evidence without an internal stop yielded three Tier 1 proteins. Complete models with neither feature entered Tier 2 sarcomeric/signaling.
3. A remaining canonical adhesion or ECM domain, including one FNIII or Ig domain, sufficed for Tier 1 with compatible SP or TM evidence and no internal stop (84 proteins). Complete models without SP or TM entered Tier 2 linkers. In steps 2 and 3, uncertain topology, internal stops and missing starts without positive topology led to ambiguous classification. A missing start alone did not veto positive topology.
4. Remaining plaque or cytoskeletal models entered Tier 2 linkers unless interrupted by an internal stop. Of 171 linkers, 109 came from this branch and 62 from step 3.
5. Remaining proteins with reference family matches entered Tier 3 unless an internal stop or conflicting signal predictions yielded an ambiguous call. Unmatched models outside these branches formed the background outside the catalog.

The Pfam recovery flag indicates the absence of a qualifying reference family label. Other alignments may appear in the best-hit columns. A descriptive cadherin-domain flag uses PF00028, PF08266 or PF16184. This summary is separate from the classification rules. The model with PF16184 also carries PF00059. Minimal architectures contain one or two FNIII or Ig domains without other detected Pfam domains.

### Assembly quality and protein mapping

Assembly QC separated mitochondrial sequences by header and non-nuclear identifiers. Nuclear sequences supplied N50, L50, maximum length, N content and GC content. GC used called A/C/G/T bases as the denominator. The audit excluded mitochondrial alignments before classification. The miniprot wrapper specified `miniprot -t 8 --gff --outn=5 --outs=0.7 ASSEMBLY.fa PROTEIN.fa`. Alignments were ordered by protein coverage, score and identity. Placements on the same sequence overlapping at least 50% of the shorter genomic span were collapsed.

A full-span placement required ≥85% protein coverage. At ≥70% identity, one intact full-span placement gave *Complete* and two or more gave *Multi_Copy_Candidate*. Without an intact placement, a full-span high-identity match with a frameshift or stop gave *Intact_Frameshift_Or_Stop*. Complementary fragments on at least two sequences required ≥70% identity, pairwise overlap below 25% of the shorter covered protein span and at least 15 percentage points of coverage gain over the best qualifying single alignment. The audit classified these placements as multisequence splits (source field `Multi_Contig_Split`).

For remaining placements, an alignment within 500 bp of a sequence boundary was edge-truncated and other placements were internal partials. If only low-identity full-span matches were available, disrupted matches retained the frameshift/stop label and intact matches were internal partials. No retained alignment gave *Unmapped*. The completeness percentage combines complete and multiple-copy candidates. Fragmentation combines edge truncations and multisequence splits. Multiple placements alone do not establish gene duplication.

**Possible dependence among cadherin models.** We compared nine SP-only with 14 TM-only models bearing cadherin-related domains (126 pairs). We flagged shared best contigs within every assembly or an identical best reference hit. Seven pairs met at least one criterion (Table S5). Sharing a contig does not imply adjacency. These checks cannot establish gene boundaries or distinguish paralogs from parts of the same gene.

| SP-only model | TM-only model | Same contig in all four | Same best hit | Both higher in scolex |
|---|---|---|---|---|
| TsM_000086800 | TsM_000894200 | Yes | No | Yes |
| TsM_000100500 | TsM_000100600 | No | Yes | No |
| TsM_000580400 | TsM_000580500 | Yes | Yes | No |
| TsM_000700900 | TsM_001161800 | Yes | Yes | Yes |
| TsM_000759800 | TsM_000283700 | Yes | No | No |
| TsM_000992900 | TsM_000507600 | Yes | No | No |
| TsM_001100600 | TsM_001100700 | Yes | Yes | No |

The last column requires both models to meet the nominally paired Salmon/DESeq2 criteria. No models were combined or removed.

### Length, repeat structure and HSP burden

The statistical unit was the WBPS18 gene. Five ordinary least-squares models used natural-log transformations of the form $\log(1+x)$. Outcomes were homology HSP counts in all genes and in homology-positive genes, Fibronectin-family HSP counts in genes assigned to that family, and genomic interval counts in all genes and in interval-positive genes. Predictors included an intercept, transformed protein length, exon count and total FNIII plus Ig repeat count, and binary indicators for Tier 2 sarcomeric/signaling and Tier 1 membership. The fit retained finite, linearly independent columns. With residuals $e_i$ and leverages $h_i$, the HC3 covariance estimate was

$$
(X^\top X)^{-1}X^\top\operatorname{diag}\left[\frac{e_i^2}{(1-h_i)^2}\right]X(X^\top X)^{-1}.
$$

Two-sided tests and 95% confidence intervals used the Student *t* distribution with residual degrees of freedom. These are conditional associations. Domain counts and tier indicators share classification inputs. Both tier indicators equal zero in the shared reference group. Each reported coefficient of determination summarizes the entire fitted model. HC3 addresses heteroskedasticity and leaves possible covariance among homologous proteins unresolved.

The five sensitivity cohorts comprised all genes and four separate exclusions covering the sarcomeric/signaling tier, ≥5 combined repeats, lengths above the 99th percentile and lengths above the 95th percentile. For each exclusion, the percentage reduction was $100(1-H_{retained}/H_{all})$, where $H$ counts Fibronectin-family HSPs. NumPy’s default random generator (seed 42) produced 500 shared bootstrap samples, each containing 12,356 gene indices drawn with replacement. Length quantiles were recalculated within each sample. The 2.5th and 97.5th percentiles of reductions with positive denominators defined the confidence limits. The full cohort has zero reduction by definition.

### Within-study RNA sequencing and effective-length offsets

Salmon 1.10.3 indexed the concatenated WBPS18 CDS and matching genome with 31-mers and genomic sequence names designated as decoys. Paired-end quantification used automatic library inference (`-l A`), `--validateMappings --gcBias --seqBias` and four threads per run. Mapping rate was 100 times the mapped fragment count divided by the processed fragment count. All differential expression (DE) analyses were confined to a single BioProject.

For gene $g$ and sample $j$, normalized WBPS identifiers linked transcripts $t$ to genes. Transcript TPM and estimated fragment counts were summed separately. Gene effective length $L_{gj}$ was the abundance-weighted mean of Salmon `EffectiveLength` values $\ell_{tj}$,

$$
L_{gj}=\frac{\sum_{t\in g}\mathrm{TPM}_{tj}\ell_{tj}}{\sum_{t\in g}\mathrm{TPM}_{tj}}.
$$

At zero total TPM the arithmetic mean of available lengths was used. The R normalization step replaced missing or nonpositive gene lengths with 1. DESeq2 used rounded gene counts $K_{gj}$ and retained genes with at least ten counts summed over the fitted libraries. For each gene, the geometric mean across the $m$ fitted libraries defined the relative lengths and normalization factors

$$
\tilde{L}_g = \left(\prod_{j=1}^m L_{gj}\right)^{1/m},\qquad
A_{gj} = L_{gj}/\tilde{L}_g,\qquad
s_j = \operatorname{sizeFactor}_j(K/A),\qquad
F_{gj} = \frac{A_{gj}s_j}{\left(\prod_{k=1}^m A_{gk}s_k\right)^{1/m}}.
$$

DESeq2 estimated median-ratio size factors from length-adjusted counts, with `poscounts` as a fallback if estimation failed. The matrix $F$ supplied `normalizationFactors` in the negative-binomial model $\log\mu_{gj}=\log F_{gj}+x_j^\top\beta_g$. Thus transcript lengths contributed a gene-by-sample offset. TPM served as a descriptive abundance measure.

Dispersion estimation had a separate fallback. For both individual contrasts and the shared culture model, the code first called `DESeq`. If that call failed, it used gene-wise dispersion estimates from `estimateDispersionsGeneEst` for `nbinomWaldTest`. The original logs do not identify either branch. In the verification run, all four porcine tissue fits (Salmon and RSEM, paired and unpaired) used default median-ratio size factors and the standard dispersion fit. The five alternative Salmon pairings also used these settings. Table S1c and the manifest in `data/analysis/revision_statistics` record the choices. The historical culture and human–porcine wall fits remain undocumented in this respect.

The paired porcine contrast used `~ pair_id + condition` on six libraries. The unpaired anatomical fit removed the pair term. The separate human–porcine wall contrast used `~ condition` on the six wall libraries. PRJNA1218421 used a single seven-condition model across 21 libraries, sharing dispersion estimation across its nine contrasts. DESeq2 Wald tests compared case with control at α = 0.05. Only genes with an adjusted *P* value entered the tested denominator. Calls required a Benjamini–Hochberg (BH) adjusted *P* ≤0.05 and absolute log₂ fold change ≥1. The sign gives the direction in the first named condition relative to the second. The Wald null was zero. For the 24 selected genes, we recovered the standard error as the absolute ratio of the estimate to the signed Wald statistic and formed pointwise 95% intervals as estimate ± 1.96 standard errors. These intervals do not account for selection.

For each contrast, Fisher’s exact tests compared the proportion of DE genes in a category with that in its tested complement. Tests considered upregulation, downregulation and either direction. One-sided enrichment and two-sided probabilities received separate BH corrections within category type and direction. Table S9c includes all 1,221 tests. Correction families are defined by BioProject, contrast, category type, direction and test sidedness. `BH_Family_Size` gives the number in each group. `Included_In_Original_S9c` flags the 195 previously displayed rows. The additional adjustment across 108 directional evidence-category tests in culture excludes pooled any-change tests and all other category types.

For a separate moderated *t* assessment of pairing uncertainty, the same six porcine libraries were analyzed under all six possible pairings and once without pairing. The sensitivity analysis used median-ratio normalized counts scaled to counts per million using the mean normalized library total and transformed as $\log_2(\mathrm{CPM}+1)$. The paired statistic used within-pair differences and the unpaired statistic used pooled variance. For residual degrees of freedom $d$, the moderated variance was $(3s_0^2+ds_g^2)/(3+d)$, with $s_0^2$ the median positive variance among tested genes. Two-sided *t* tests used $d+3$ degrees of freedom, followed by BH correction and the same fold-change and adjusted significance thresholds. Jaccard similarity was the intersection divided by the union of DE gene sets. The three prior degrees of freedom were fixed to stabilize noisy variance estimates at this sample size. They were not estimated from the data as in limma. This heuristic uses a different scale and does not reproduce the DESeq2 offsets or dispersion model.

### Ortholog scope and cyst proteomics

The WBPS18 Compara file was joined by normalized gene identifier. The analysis excluded self-species records and applied no additional identity threshold. The export lacked orthology subtype information. Each gene received the broadest observed category in descending order of scope, from fungal outgroup to non-flatworm metazoans, non-cestode flatworms, other cestodes and other *Taenia*. Of 12,356 genes, 3,190 were in the non-flatworm metazoan class (historical code `Broad_Metazoan_Or_Platyhelminth`). The 1,166 classified as `Platyhelminth_Observed` had non-cestode flatworm records without broader evidence and are excluded from the combined percentage in Figure 6A. No gene fell in `Unclassified_Ortholog_Observed`. The 1,258 genes without a recorded ortholog formed a separate category. Three Tier 1 candidates illustrate gaps in Compara clustering. `TsM_000819700` and `TsM_000495600` were classified as `Taenia_Observed_Only` and `TsM_000383800` as `No_WBPS_Ortholog_Recorded`, yet all three had direct BLASTP hits to *Echinococcus multilocularis* (Table S5). Sequence similarity alone does not establish orthology. Database coverage, assembly completeness and annotation affect this hierarchy. It cannot establish lineage restriction, duplication or expansion.

Proteomics support came from the “Taenia solium proteins” worksheet of [Navarrete-Perea et al. (2017), S2 Data](https://doi.org/10.1371/journal.pntd.0005962.s009) (PRIDE PXD005270). All `TsM_` identifiers in the protein ID field were extracted, case-normalized and stripped of numeric version suffixes for exact matching. The source material was the soluble fraction after centrifugation of whole-cyst homogenates prepared in urea and HEPES. These data use a GeneDB reference from 2015 with parsimonious protein inference. Any matched entry defined detection. The second definition required at least two reported peptides. Peptide counts do not establish unique assignment to the corresponding WBPS18 sequence or localization in a dissected tissue.

The analysis compared each tier with proteins outside the catalog and, separately, Tier 3 using gene-level Fisher tests. One-sided *P* values were BH-adjusted across tiers separately for each comparator and detection definition. Self-comparisons have blank test statistics. Of 12,356 WBPS18 genes, 3,336 had a match and 2,825 had support from at least two peptides. Shared peptides, release-specific identifiers and extraction limits constrain interpretation.

**Central nervous system versus skeletal muscle.** All 3,368 parasite identifiers in the source sheet were distinct. None of the 21 mapped Tier 1 detections required choosing a minimum probability across duplicate identifiers. The source column “T test” agreed with unadjusted two-sided, equal-variance *t* tests of the recorded abundances across all 3,368 rows (maximum absolute difference 6.90 × 10⁻⁸). Nine of 21 had nominal *P* < 0.05. BH correction within just these 21 left four, whereas correction across all 3,368 left none of the 21 below 0.05 (Table S10d). These checks refer to that source column, independently of adjustments described elsewhere in the publication. The restricted correction is exploratory.

## Supplementary Note S1. Search engine benchmark

The prespecified thresholds required interval F1 ≥0.85 at IoU ≥0.5, base-pair F1 ≥0.90, family-level Spearman correlations ≥0.95 for both filtered HSPs and intervals, split and merge rates each ≤0.10 and no strand mismatches. **No accelerated comparison against BLASTX met all criteria.** The recorded decision was a conditional allocation by query type. The CPU–GPU comparison addressed implementation concordance separately (Table S2 and Figure S1A).

**Genomic scaffolds.** GPU MMseqs2 returned 210 intervals against 160 BLASTX intervals. The 126 matched pairs gave interval F1 0.6811 and base-pair F1 0.8148. Family-level Spearman correlations were 0.9506 for intervals and 0.9303 for filtered HSPs. Fifteen reference intervals split (9.38%). No candidate merges or strand mismatches were detected. The per-ORF search can retain local matches that compete for reporting space in a scaffold-wide search. GFF3 reconciliation found 202/210 exonic intervals with MMseqs2 (96.2%) and 153/160 with BLASTX (95.6%). These percentages measure annotation overlap. Both methods returned five intergenic intervals. Only two matched exactly in sequence identifier, strand and coordinates. MMseqs2 recovered 23 of the 24 BLASTX-supported genes (95.8%) among 32 supported genes. There were nine MMseqs2-only genes and one BLASTX-only gene. The Jaccard index was 23/33 (69.7%). Neither search establishes ground truth for discordant genes. These observations motivated genomic use with gene reconciliation despite failure of the original interval thresholds.

DIAMOND very-sensitive mode returned 37 candidates and matched only 30 of 160 reference intervals (18.75% recall), consistent with loss of spatially separated matches on long queries. Range culling with frameshift penalty 15 recovered 110 candidates but introduced 24 merged candidates and reduced base-pair precision to 0.7076. Bridging separate exonic matches across introns is consistent with that pattern. Merged candidates flag possible intron bridging. The overlap statistic alone cannot establish the cause of each merge.

**CDS and proteins.** A spliced CDS can encode several conserved domains separated by less conserved sequence. When extension through those intervening regions increases the aggregate alignment score, identity averaged over the longer alignment may fall below the HSP filter. For WBPS18 query `TsM_000212700` and reference `A0ACH3J6D5`, BLASTX reported a Laminin G match with 84 identities in 161 residues (52.2%). MMseqs2 aligned 650 identical positions over 3,066 residues (21.2%) and DIAMOND aligned 654 over 3,058 (21.4%). Both extended alignments failed the 30% threshold. On the CDS panel, MMseqs2 interval F1 rose from 0.7870 to 0.7982 with ten alternative alignments, while DIAMOND reached 0.8134. Production therefore retained BLASTX for CDS and BLASTP for proteins. The benchmark directly evaluated translated nucleotide queries.

**CPU–GPU concordance.** CPU MMseqs2 with `--gpu 0 -s 5.7 --min-length 50` omitted the shortest translated ORFs relative to the GPU baseline (minimum length 30). This reduces the number of queries with little opportunity to satisfy the 50-residue alignment filter. The observed parity was empirical. All 210 GPU intervals had one-to-one CPU matches, with identical primary family assignments and no strand mismatches. Base-pair F1 was 0.9987. The two runs shared 2,493 distinct hit identifiers among 2,902 GPU and 2,916 CPU identifiers. Thus 210/210 describes interval recovery at the specified IoU, without implying identical boundaries or hit lists.

## Supplementary Note S2. Self-match exclusion, CDS coverage and Fibronectin title matches

The frozen inclusive FASTA contained 1,015,762 entries. Removing the 195 headers with `OX=6204` before CD-HIT prevented *T. solium* sequences from serving as cluster representatives or displacing related non-self sequences. Independent clustering yielded 535,431 non-self and 535,561 inclusive representatives. The difference of 130 representatives need not equal the number of excluded records.

In the WBPS18 genome, including self matches changed overlap-pruned HSPs from 67,805 to 68,394, intervals from 4,705 to 4,782 and distinct exonic genes from 2,049 to 2,062. For diagnostic CDS searches, the corresponding HSP counts were 66,898 and 67,012 and interval counts were 2,910 and 2,912. We counted each HSP once across labels. Adding family rows can double-count HSPs.

In the non-self genome search, 67,912 HSPs supported the 4,705 intervals before within-hit overlap pruning. For non-self CDS, the diagnostic and strict profiles had 88,423 and 4,867 supporting HSPs across 2,910 and 404 intervals, respectively (Table S3). The 92.7% reduction refers to the overlap-pruned totals of 66,898 and 4,851. Reciprocal coverage can exclude isolated domain matches between proteins of different architectures. Both profiles use annotated CDS and provide no independent evidence of RNA abundance.

**Fibronectin title matches.** A positive coefficient for FNIII/Ig count and a negative coefficient for the sarcomeric/signaling tier can coexist because the response counts title matches (Table S7). Of 11,006 Fibronectin BLASTP HSPs, 9,508 (86.4%) came from 516 queries without a detected FNIII or Ig domain. Matches to the ankyrin repeats of multidomain targets such as FANK1 inherit “Fibronectin” from the target title. The 35 ankyrin-repeat queries (34 with Ank_2 and one with Ank_4 alone) contributed 5,804 HSPs (52.7%), of which 4,243 matched titles explicitly mentioning ankyrin. Seven longer than 1,167.2 aa accounted for 3,716 of the 4,795 HSPs (77.5%) lost on excluding the longest 5%. Conversely, the PF00041 cross-reference admitted targets whose titles lacked “Fibronectin,” including titin. All 19 Tier 2 sarcomeric/signaling queries and 18 of 35 ankyrin-repeat queries reached the BLASTP reporting limit of 500 targets before filtering (Table S7e). The 18 capped ankyrin queries contributed 5,306/5,804 overlapping HSPs (91.4%), or 48.2% of all 11,006 labeled HSPs. The 19 sarcomeric/signaling queries yielded 23,227 qualifying HSPs, including 65 Fibronectin title matches from the 10 queries that entered the 589-protein regression. The limit could have truncated the results. We cannot infer the number or labels of any omitted matches or the direction of any bias. For each retained Fibronectin-labeled HSP we intersected the inclusive query coordinates with the union of retained Ank and numbered Ank envelopes, counting each covered residue once. The denominator was the inclusive query span. Quantiles in S7d are conditional on positive overlap. Counts meeting 50% and 90% coverage use all 11,006 labeled HSPs as the reference. The archived counts by span and overlap length permit checking other cutoffs. Table S7e counts qualifying HSPs whose reference title contains “ankyrin” regardless of case, and target records per query before HSP filtering.

**Salmon target count.** The WBPS18 `CDS_transcripts.fa` contains all 12,356 model identifiers. Salmon retained one sequence from each of eight identical CDS pairs, leaving 12,348 distinct targets. The archived `duplicate_clusters.tsv` lists these eight CDS pairs and five additional genomic decoy pairs (path and checksum in Table S1c). Only the CDS pairs affect the target count. The eight models without separate estimates comprise seven background genes and one Tier 3 gene. All Tier 1 and Tier 2 models remained represented.

## Supplementary Note S3. RNA representation and sensitivity to design

**Mapping-rate sensitivity.** All 32 paired-end runs yielded quantifications. The strict ≥30% threshold retained all 21 PRJNA1218421 libraries (51.34–60.68%) and none of the nine PRJNA1108604 libraries (10.64–18.01%). The relaxed ≥10% threshold retained the latter nine, each with 3.52–7.22 million mapped pairs. The nine PRJNA1218421 contrasts had identical tested, upregulated and downregulated counts under both thresholds. The two additional PRJNA1108604 contrasts depend on the relaxed analysis. Low mapping rates leave uncertainty about read composition and the representativeness of the mapped fraction.

### Anatomical libraries and their denominators

[Orrego et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11116493/) reported 95.93% and 96.14% alignment in comparisons of subarachnoid walls to vesicular walls and scolices, respectively. Their results refer to genome alignment, while their methods describe RSEM/Bowtie2 quantification against WBPS16 mRNA after trimming. These contrast-level figures do not identify the complete per-run numerator and denominator for the six porcine libraries. Salmon reports the fraction of processed fragments mapped to WBPS18 CDS with the genome as decoys. A genomic match alone need not count as a transcript assignment. The WBPS18 files contained 12,356 CDS records and 12,467 mRNA records (Table S1c). Matching the first identifier in each header and comparing the sequences without line breaks gave 12,345 identical sequences among 12,356 shared identifiers (99.91%). This within-release comparison provides little support for attributing the discrepancy solely to untranslated regions. It does not compare WBPS16 with WBPS18.

**Decoy classification.** Table S9a reports Salmon’s `num_decoy_fragments` divided by `num_processed` in each run. These fragments favored the genomic decoys over CDS targets. They accounted for 23.50–24.07% in scolex, 20.70–22.79% in vesicular wall and 19.77–24.74% in human subarachnoid wall. Corresponding ranges were 9.19–10.52% in culture and 2.25–2.52% in egg libraries. The decoy count overlaps the broader validation filter count and is reported separately. Adding it to the CDS count would not reconstruct a genome alignment rate. Neither count measures host RNA.

The anatomical study used rRNA-depleted RNA and the [culture study](https://doi.org/10.1038/s41597-025-05141-2) used poly(A) selection. These protocols can yield different proportions of noncoding RNA. They do not explain the separation between the two porcine tissues within one study. Both the assigned and decoy fractions were higher in every scolex library than in any vesicular-wall library.

We compared the six [GSE266860 gene files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266860) with the corresponding Salmon estimates (GSM8255124–GSM8255129, Table S9g). We summed expected counts across all 12,467 RSEM identifiers and divided by the number of fragments processed by Salmon in that library. Ratios of 15.17–19.79% describe assigned count totals on a common scale. They do not reconstruct the published alignment rates. All three scolex ratios exceeded all three wall ratios in both summaries (Figure S2A). Tissue and mapping rate are therefore difficult to separate in six observations.

For rank correlations we included zeros and restricted to 12,348 shared identifiers. Of these, 12,337 had identical reported lengths. Spearman correlations were 0.947–0.956 for TPM and 0.984–0.986 for counts. The RSEM refits used rounded expected counts and per-library effective lengths on these same identifiers, with nonpositive lengths replaced by one under the same rule as Salmon (58 identifiers in V2 and 68 in each of the other five libraries, Table S9g). All 17 original candidates had higher mean scolex TPM with RSEM. These comparisons address sensitivity to quantification of the same specimens.

### Sample matching and host origin

The study describes dissection of scolex and vesicular wall. The public record labels the porcine libraries N1–N3 and V1–V3, without an explicit cyst-to-file key or a pig identifier for each pair. We used N1/V1, N2/V2 and N3/V3 as nominal pairs. The size of the wider host collection does not establish independence of the three sampled cysts. We compared the paired and unpaired DESeq2 designs with identical inputs and thresholds, both in their respective tested universes and in the intersection of genes with finite adjusted probabilities (Table S9e). The nominal refit reproduced the recorded classifications across all 12,348 identifiers, including untested genes.

**Alternative pairings under DESeq2.** We held the six Salmon libraries, counts, length offsets, tissue labels and testing procedure fixed and reassigned only the three wall pair identifiers. Across the five non-nominal assignments, 1,304–1,357 of 9,133 genes met both criteria. Among the 76 tested Tier 1 models, 15–18 met the scolex criteria and seven met the wall criteria in each fit. Scolex odds ratios against the tested complement ranged from 3.28 to 3.90 (Table S9l). These are exploratory minima and maxima. They provide neither confidence intervals nor a permutation null. Similar totals need not reflect the same genes, and these comparisons cannot identify the true pairs.

**Comparison with the moderated test.** Nominal paired DESeq2 called 1,330 genes (666 up and 664 down among 9,133 tested). The moderated sensitivity analysis called 890 genes under the nominal pairing, of which **812/890 (91.2%)** also appeared in the DESeq2 set. This percentage uses the nominal sensitivity set as denominator. It does not measure robustness to reassignment. Across all six pairings the number of moderated-test calls ranged from 26 to 890, and only 25 genes met the criteria in every pairing (7 up and 18 down). The unpaired model called 807 genes and shared 651 with the nominal sensitivity set (Jaccard 0.6224). The reassignments test sensitivity to the assumed key, without providing independent replicates or a tissue-label null distribution (Figure S1B).

Of the 17 Tier 1 candidates upregulated in scolex by paired DESeq2, 0/17 met the moderated-test criteria under all six pairings. The unpaired moderated test retained 5/17 as significantly upregulated (`TsM_000428500`, `TsM_000233200`, `TsM_000174200`, `TsM_000086800` and `TsM_000059700`). For 16/17, the lowest scolex TPM exceeded the highest vesicular wall TPM. Wall 1 (`SRR28957002`) had the highest wall TPM for 16/17, with a median of 1.90 TPM across the 17 candidates compared with 0.94 and 0.51 in the other wall libraries. These descriptive differences do not resolve pairing. Table S5 also flags the seven Tier 1 genes enriched in vesicular wall by paired DESeq2. All 17 retained positive estimates under the unpaired moderated test, 16 had estimates ≥1 on the log₂ scale and 16 had adjusted *P* < 0.10. Five met both original criteria, with a sixth positive call outside the original 17 (6/78 versus 328/9,821, one-sided unadjusted *P* = 0.0476). Six of the seven wall increases retained both criteria, compared with seven under unpaired DESeq2.

The separate human subarachnoid versus porcine vesicular wall contrast yielded 14 increases and 27 decreases, compared with 23 and 65 in the original study. Processing, annotation and the additional effect-size criterion can change the number of calls. The published ECM findings, including collagen IV, concern a different gene universe from Tier 1. Cyst morphology, host and anatomical niche are confounded.

### Comparison sets, expression level and gene dependence

Twenty-three of 87 candidates fell in the longest 5% of proteins, compared with 595 of 12,269 outside Tier 1. The topology-restricted comparison used only genes encoding SP alone, SP plus TM or TM alone. We estimated common ORs across these strata and used two-sided Cochran–Mantel–Haenszel tests. Logistic regression modeled the indicator of meeting the scolex criteria as a function of Tier 1 membership, topology class, ln(CDS length in nucleotides) and ln(1 + mean normalized count across the six libraries). Intervals use model-based Wald standard errors. Mean count is a proxy for detectability measured in the same data. Neither procedure corrects for coexpression. The stricter catalog and non-cadherin comparisons retained the original non-Tier 1 background, omitting excluded candidates entirely (Tables S9f and S9i).

For a complementary continuous measure we computed the mean log₂(TPM + 1) across 87 Tier 1 genes minus its mean across 12,261 other quantified identifiers in each library, retaining zeros. We compared mean scores between tissues and reassigned entire libraries, preserving gene dependence within each library. The upper-tail fractions at or above the observed difference include the observed labeling (3/8 within nominal pairs and 4/20 among balanced assignments). Their minima are 1/8 and 1/20 under the respective exchangeability assumptions. This addresses the average relative expression of the full set, a different question from overrepresentation of thresholded calls (Table S9j). The small number of assignments limits resolution. These exploratory analyses had no additional joint multiplicity adjustment.

### Culture and egg-derived libraries

**PRJNA1218421.** [Castaneda-Carpio et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12085659/) removed the vesicle before RNA extraction in all seven groups, including uncultured cysticerci. The retained portion contained scolex, neck and any developing proglottids. Equal RNA amounts from four individual preparations formed each pool. The 21 libraries therefore represent 84 cysts from a single pig. Harvest at 24–48 h depended on morphology. We use POST for the later stage. The paper and [GSM8769788 title](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8769788) specify 120 h, while the GEO protocol describes 48–120 h. Archived fields ending in `120h` follow the paper. Exact individual harvest times remain uncertain.

The [original read summary](https://github.com/dcastanedac/ts-seq/blob/taenia/Data/table_reads_summary.xlsx) yields 98.47% mean uniquely mapped genomic fragments per post-trimming total across the 21 rows. The local 51.34–60.68% refers to Salmon assignments to CDS per processed fragment. The published raw totals repeat across PRE_AT_1 and PRE_AT_2. PRE_AT_2 and PRE_AT_3 differ from the corresponding local processed totals. Table S9k retains both sets of fields without substituting inferred values. Neither the arithmetic agreement with the published mean nor the denominator difference resolves all sources of loss.

At 6 h the primary TA+ versus TA− comparison yielded one increase and no decreases in 71 candidates. Of 74 tested genes at each subsequent time, one increased and one decreased at 24–48 h. At POST one increased and none decreased. For decreases at 24–48 h TA+ versus baseline, BH-adjusted *P* was 0.016 for three curated sets, 0.031 for six categories and 0.140 for six categories × nine contrasts × two directions. The latter family contains exactly 108 directional tests. At POST versus baseline six of 77 decreased. Of the 13 selected earlier, 12 rose in mean TPM, all 13 remained below baseline and five still met both criteria for a decrease. Selection on the earlier result makes regression to the mean plausible. Loss of significance in a second baseline comparison does not test a temporal change.

**PRJNA733169.** The [source study](https://doi.org/10.1371/journal.pntd.0009787) used two eggs per library from separate aliquots of the same stool specimen. The libraries [EN1dxA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5343649) and [EN2dxA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5343650) mapped at 1.32% and 1.50%. They do not represent independent hosts. The separate descriptive atlas retained both for abundance and percentile ranks, with 4,928 of 12,348 genes at mean TPM ≥1. The high mitochondrial transcript representation described in the source study may contribute to the low fraction assigned to nuclear CDS. Nondetection is difficult to interpret. The genomic proglottid run SRR14668031 was excluded. No egg DE test or cross-BioProject contrast was performed.

With a threshold of mean TPM ≥1, the two porcine tissues supported 61/87 candidates. Adding the uncultured, treated 24–48 h and treated POST groups raised this to 68/87 (Figure 6C). Including eggs added three, giving 71/87. Across all ten non-egg condition means, including human walls and all culture groups, the count was 70/87, or 73/87 with eggs (Table S5).

## Supplementary Figures

### [Figure S1. Search concordance and sensitivity to anatomical sample assignments](../figures/FigS1_g4_engine_benchmark_and_pairing_sensitivity.png)

**A. Search comparison.** Dashed lines mark the prespecified minima for interval F1, base-pair F1 and Spearman correlations of HSP and interval counts by family. The last two axes start at 0.90. The highlighted MMseqs2 GPU search met only the interval-count correlation minimum among these four measures. DIAMOND RC F15 used range culling and a frameshift penalty of 15. The last row compares MMseqs2 CPU (minimum 50 amino acids) with GPU (minimum 30 amino acids). The stacked bar partitions the 33 annotated genes identified by BLASTX or MMseqs2 GPU. **B. Pairing sensitivity.** Bars show directional calls from the moderated *t* procedure under six assignments of the same three scolex and three wall libraries and an unpaired model. Points show Jaccard similarity to the nominal call set. Each entry under N1, N2 or N3 identifies the wall library (V1–V3) assigned to that scolex library. The five alternative assignments are sensitivity checks on the pairing key. They do not constitute independent replicates or a permutation test of tissue labels (Tables S2 and S9d). Table S9l reports the separate DESeq2 ranges.

### [Figure S2. Representation and expression in the six anatomical libraries](../figures/FigS2_anatomical_libraries.png)

**A. Library-level summaries.** Filled circles give the percentage of processed fragments mapped by Salmon. Open squares give the sum of deposited RSEM expected counts divided by Salmon’s processed fragment total for that library, expressed as a percentage. Segments connect two summaries of the same library. The second ratio is a count comparison and does not estimate the source study’s alignment rate. **B. Individual expression estimates.** Each row displays the six log₂(TPM + 1) values for one of the 24 Tier 1 genes meeting both criteria in nominally paired DESeq2. Blue denotes scolex and orange denotes wall. Symbols distinguish numbered replicates within tissue. The right margin names the tissue with higher fitted expression. No correspondence between cysts is inferred from these markers (Tables S9g–h).

## Supplementary table index and legends

The PDF includes the workbook `Supplementary_Tables_S1_to_S10.xlsx` and ten full CSV tables in its attachments panel. The same files accompany the editable document in the `supplementary_tables` folder. The workbook opens on a linked index. The Glossary worksheet explains historical field names, including the distinction between predicted topology and observed localization. A `Section` column in multi-part CSVs identifies the source sheet. Blank cells indicate unavailable or inapplicable entries. Zero denotes a measured or calculated value.

| Table | Contents | Data rows |
|---|---|---:|
| S1 | Input checksums, UniProt family counts and provenance | 115 |
| S2 | Search engine benchmark | 7 |
| S3 | Genome, CDS and crossover results | 26 |
| S4 | WBPS18 interval-to-gene reconciliation | 44 |
| S5 | Tier 1 candidates, assembly support and pairing sensitivity | 87 |
| S6 | Tier 2 and ambiguous proteins | 324 |
| S7 | HC3 regression, bootstrap sensitivity and Fibronectin title matches | 94 |
| S8 | Assembly quality and protein mapping | 12 |
| S9 | RNA-seq QC, DE, enrichment and pairing | 1,348 |
| S10 | Compara scope and cyst proteomics | 41 |

**Table S1. References and provenance.** S1a records input checksums and S1b compares the 25 reference categories for non-self and inclusive libraries. Representatives can have multiple labels. S1c records the WBPS18 CDS–mRNA comparison, Salmon duplicate pairs, anatomical DESeq2 fit settings, source records, manifests and checksums for the protein search and eight figures in two formats.

**Table S2. Engine performance.** Four scaffold and three CDS comparisons give agreement measures and individual benchmark criteria. Query counts refer to panel size. Candidate and reference counts refer to filtered intervals. The genomic comparison with GFF3 support includes gene recovery, unique contributions and the Jaccard index. The corrected interpretation distinguishes equal intergenic counts from shared loci and observed mergers from their possible causes.

**Table S3. Family counts.** The 25 family rows and a deduplicated total cover four non-self genomes, the inclusive WBPS18 genome and three WBPS18 CDS profiles. Overlap-pruned HSPs and support summed across intervals are separate counts. Historical `BLAST` column labels also cover genomic MMseqs2 results. The three crossover columns count distinct reference IDs in each WBPS18 arm and their intersection. Each interval contributes all its support to its primary family. The crossover columns have no deduplicated total.

**Table S4. Interval reconciliation.** Each library contributes 21 represented families and a total row. Distinct genes are counted once in totals. Exonic intervals per gene use genes with exonic support as the denominator. Additional columns separate zero from subthreshold exon overlap, give gene counts excluding subthreshold overlaps and assess the requirement for ≥50% interval overlap with exons or CDS.

**Table S5. Candidate profiles.** The 87 rows record domain and topology predictions, missing starts, minimal architectures, cadherin labels and domains, expression evidence and assembly status. Five have no qualifying reference label. The unpaired DESeq2 and moderated *t* results are distinct. The historical `Scolex_Up_Unpaired_Robust` flag refers to joint calls by paired DESeq2 and unpaired moderated *t*. RSEM comparisons reuse the same six libraries. Completeness refers to the annotated model and includes potential multicopy placements.

**Table S6. Linkers, repeat-rich proteins and ambiguous models.** The table includes 171 putative linkers, 19 sarcomeric/signaling proteins and 134 ambiguous or incomplete models. Of the 44 audited rescues, 39 occur here and five in S5. The two catalogs are disjoint.

**Table S7. Alignment counts.** S7a describes five regression models with HC3 intervals. S7b summarizes the full cohort and four exclusions with bootstrap confidence limits. S7c compares all library matches with the subset labeled Fibronectin. The groups overlap. S7d reports the span covered by ankyrin envelopes. S7e records the title and target-count checks for 35 ankyrin-repeat queries and 19 sarcomeric or signaling queries.

**Table S8. Assembly audit.** Each assembly contributes one row for the full proteome (12,356), the combined Tier 1, Tier 2 and ambiguous cohort (411) and Tier 1 alone (87). Assembly metrics repeat across cohorts. Mapping categories are mutually exclusive. Excluded non-nuclear alignments count alignment records.

**Table S9. Within-study expression.** S9a reports 32 libraries, their sample descriptions and separate percentages of processed fragments assigned to CDS or classified as decoys. The two blank `cal10_Included` entries mark egg libraries (PRJNA733169) used only for descriptive summaries. The relaxed 10% inclusion rule did not apply to them. S9b summarizes 11 contrasts under strict and relaxed criteria. S9c contains all enrichment tests. `DE_Rate_Background` includes the category, while `Outside_DE_Rate` uses only its tested complement. S9d reports moderated comparisons. S9e compares designs and quantifications, S9f adjusts for gene properties and S9g compares library-level estimates. S9h gives all 24 selected tissue differences with Wald intervals. S9i describes alternative backgrounds and candidate definitions. S9j summarizes continuous expression under whole-library reassignments. S9k reconciles the culture read summaries. S9l gives the minima and maxima across five alternative pairings with DESeq2.

**Table S10. Ortholog scope and protein detection.** S10a includes mutually exclusive classes. The combined fraction sums only non-flatworm metazoan and fungal outgroup records. S10b compares detection across groups. S10c lists 21 detected candidates, of which 18 have at least two reported peptides. S10d checks duplicate identifiers, the source probabilities, alternative BH adjustments and the exploratory wall versus scolex detection comparison.

### Reproducing the tables

The [project documentation](https://github.com/alenben10/taenia-solium-adhesome) describes the reporting archive, dependency versions and commands. The local reporting package (1.0.0-rc.3) includes manifests with paths and SHA-256 checksums. A permanent deposit is pending. The UniProt query builder and MMseqs2 wrapper linked in Supplementary Methods are outside this package. With matching inputs restored, `scripts/build_supplementary_tables.py` regenerates and checks the workbook and CSV files. The separate statistical refit uses deposited gene estimates and the source culture summary. The archive supports rebuilding the reported tables and figures without repeating the original sequence searches.
