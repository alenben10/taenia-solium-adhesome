# Supplementary information | The *Taenia solium* adhesome

[Supplementary Tables S1–S10](supplementary_tables/Supplementary_Tables_S1_to_S10.xlsx) · [Supplementary Figure S1](../figures/FigS1_g4_engine_benchmark_and_pairing_sensitivity.png) · [Table index and legends](#supplementary-table-index-and-legends)

The analyses distinguish sequence matches, genomic intervals, annotated genes and proteins with predicted adhesion-related architecture. A protein can contribute many matches and a gene can span several intervals. The term *Tier 1* denotes a candidate with compatible domain and topology predictions. Neither expression nor detection in a cyst extract establishes surface exposure or host binding.

## Supplementary Methods

### Reference sequences and library construction

WormBase ParaSite release 18 (WBPS18, PRJNA170813) supplied the reference genome, GFF3 annotation, coding sequences (CDS), mRNA, proteins and Compara orthologs. The additional GenBank assemblies were Mexico (GCA_001870725.1), Huancayo (GCA_002082475.1) and Puno/Huancayo (GCA_002221735.1). All reference-coordinate analyses used the matched WBPS18 bundle. The two paths for each of the CDS and mRNA FASTAs in Table S1 have identical checksums. Only the CDS sequences entered the translated transcript search and Salmon target index.

The frozen UniProtKB release was 2026_04. The following inclusive query is the output (wrapped at Boolean operators) of the repository's [query builder](../src/fetch_uniprot_adhesins.py) for the FASTA stream at `https://rest.uniprot.org/uniprotkb/stream` (`format=fasta`). It covers reviewed and unreviewed entries. The archive retains the FASTA and checksum but lacks the original HTTP request and clustering log. The query and CD-HIT invocation below reconstruct the repository settings. The frozen sequences define the analyzed population.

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

The non-self selection applied the equivalent of `(<inclusive query>) AND NOT (organism_id:6204)` locally to FASTA headers before clustering. The inclusive control retained every taxon. For each input, the CD-HIT settings were `cd-hit -i INPUT -o REPRESENTATIVES -c 0.90 -n 5 -aS 0.80 -T 8 -M 0` (90% identity, word length 5, coverage of at least 80% of the shorter sequence). Full-title deduplication followed clustering. The same word-boundary, plural and alias rules (`word_plural`, [family definitions](../src/families.py)) assigned titles to 25 families. A representative could match more than one family. Family-specific normalized hits divide the raw hit count by the corresponding number of library representatives.

### Held-out search comparisons and production searches

The G4 design specified seed 2026. The scaffold panel contained 1,883,952 bp in three equal strata of ten WBPS18 sequences each, comprising high-exon, medium-genic and unannotated (zero-gene) scaffolds. The CDS panel included the 50 longest transcripts and 350 randomly sampled transcripts. The [design record](../data/analysis/g4_engine_benchmark/g4_prespecified_criteria.json) lists scaffold identifiers, and the two held-out FASTAs preserve panel membership.

The benchmark used NCBI BLASTX XML as the comparator for both panels. MMseqs2 tested ORF translation with zero alternative alignments on each panel and ten alternatives on CDS. The ten-alternative CDS benchmark used `--max-seqs 500 --alt-ali 10`, increasing both the reporting limit and the number of alternatives relative to the zero-alternative run. DIAMOND used very-sensitive mode on both panels, with a second scaffold search using range culling and a frameshift penalty of 15. A separate comparison used GPU MMseqs2 as the reference for CPU MMseqs2. Production used MMseqs2 build `ae60ef69` on genomic assemblies and NCBI BLAST+ 2.17.0+ on CDS and proteins. The [MMseqs2 wrapper](../scripts/run_mmseqs_gpu.sh) supports `--min-length`. Production whole-genome searches used `--gpu 0 -s 5.7 --min-length 50`, overriding the pre-G4 GPU defaults in [parameters.json](../config/parameters.json). The following command templates use symbolic file names and database prefixes. `QUERY_DB` is the nucleotide database created from the assembly, and `REF_MM` and `REF_BLAST` are the corresponding protein databases. The inclusive control substituted its own reference database for the two WBPS18 nucleotide searches.

```bash
# Held-out panels
blastx -query PANEL.fa -db REF_BLAST -out PANEL.xml -outfmt 5 -num_threads 8 -evalue 0.001
mmseqs search PANEL_DB REF_MM RESULT TMP --gpu 1 --search-type 2 -a --threads 4 \
  -e 0.001 --max-seqs 300 --translation-mode 0 --alt-ali 0

# Held-out CDS only, ten alternatives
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

A high-scoring segment pair (HSP) passed the common filter at alignment length ≥50 amino acids, E value ≤10⁻¹⁰ and identity ≥30%. Genome and diagnostic CDS profiles imposed no coverage floor. The strict CDS profile additionally required ≥70% coverage of both query and subject by the same HSP. Coverage was the inclusive coordinate span divided by full sequence length in the corresponding units, capped at 100%. For genomic and CDS HSP summaries, the filter removed lower-ranked same-strand overlaps within each hit, prioritizing higher bit scores, lower E values, longer alignments and then query coordinates. Mean identity was weighted by alignment length. Interval construction independently pooled threshold-passing family HSPs across targets. Crossover analyses intersected unique reference `Hit_ID` sets within each family between WBPS18 genomic and diagnostic CDS hits.

### Interval construction, concordance and gene reconciliation

Overlapping or directly adjacent intervals on the same query and strand were merged with a gap allowance of zero. The representative HSP ranked first by decreasing bit score, increasing E value, decreasing alignment length and hit identifier. Its most specific family took precedence over the umbrella labels Adhesion and Adhesin, with ties resolved by the configured family order. Each interval contributed one primary family.

For G4, same-strand interval pairs on a common query were matched greedily in descending order of intersection over union (IoU ≥0.5), using each interval at most once. Interval F1 was twice the matched-pair count divided by the sum of reference and candidate counts. Base-pair F1 used twice the shared span divided by the sum of covered spans. The split and merge audit counted overlaps covering at least 10% of the shorter interval, independently of the one-to-one matching. A reference interval with multiple candidate overlaps counted as split. A candidate overlapping multiple references counted as merged. Family agreement used matched pairs. Pearson and Spearman coefficients compared family-level counts.

WBPS18 intervals were intersected with GFF3 genes on the corresponding sequence and strand. A unique gene overlap was exonic if the larger of the merged exon and merged CDS overlaps reached the smaller of 15 bp and the interval length. Other unique overlaps were intronic. Multiple compatible genes, opposite-strand-only overlaps, intergenic intervals and sequence identifier mismatches were recorded separately. The exon-splitting ratio was the number of exonic intervals divided by the number of distinct genes with exonic support. Total rows deduplicate genes across families.

### Protein architecture and evidence tiers

BLASTP supplied homology evidence independently of the Pfam and topology classifications. Protein summaries counted every threshold-passing HSP without overlap pruning. A match to the title of a target protein assigned all qualifying HSPs for that target to the corresponding legacy family, regardless of which domain aligned. HMMER 3.4 `hmmsearch` scanned Pfam-A against WBPS18 proteins with `--domE 1e-5`. Domain calls required an independent E value ≤10⁻⁵ and a nonnegative domain score. After removing Pfam version suffixes, domains were ranked by increasing independent E value, decreasing score, envelope start and accession. A lower-ranked envelope was discarded if it overlapped at least half the shorter envelope of a retained pair. The remaining envelopes, in sequence order, defined the architecture.

TMbed runs of at least five signal-peptide residues, five helical residues or three β-strand residues defined signal, helix and strand calls, respectively. DeepSig supplied the eukaryotic signal-peptide call. When the two signal predictions disagreed, topology was ambiguous and the TMbed segment counts were retained. With agreement, signal alone, membrane segments alone, both or neither yielded secreted, transmembrane, secreted/transmembrane or intracellular predictions, respectively. A DeepSig-only negative left membrane status unknown.

The [classification code](../analysis/deconvolve_adhesome.py) includes FNIII (PF00041, `fn3`) and all six Ig profiles (PF00047, PF07679, PF07686, PF08205, PF13895 and PF13927) in `CANONICAL_ADHESION_ECM_PFAMS`. The following rules apply in order.

1. A protein with at least one FNIII or Ig domain and a kinase, phosphatase or sarcomeric marker entered Tier 2 sarcomeric/signaling regardless of topology.
2. Otherwise, one canonical adhesion or extracellular matrix (ECM) domain, including a single FNIII or Ig domain, sufficed for Tier 1 given a predicted secreted or transmembrane topology (SP and/or TM) and no internal stop. A missing initial methionine alone did not override compatible topology. A class B receptor domain (PF00002) alone did not qualify.
3. For complete intracellular models, ≥5 combined FNIII/Ig domains assigned the protein to Tier 2 sarcomeric/signaling. Other intracellular models with a canonical domain entered Tier 2 linkers. Uncertain topology or incomplete models in this step yielded ambiguous calls.
4. In the absence of a canonical domain, a plaque or cytoskeletal domain assigned the protein to Tier 2 linkers unless interrupted by an internal stop. Of the 171 linkers, 109 had cytoplasmic plaque or cytoskeletal architectures and 62 had canonical adhesion/ECM domains with predicted intracellular localization.
5. Remaining proteins with a legacy family match entered Tier 3, except for internal stops or conflicting signal predictions, which yielded ambiguous calls. Remaining unmatched proteins formed the non-adhesin background.

The rescue flag follows the frozen audit by protein identifier. Here “BLASTP-negative” refers to the absence of a qualifying **legacy family assignment**. Other BLASTP alignments can appear in the best-hit columns. The 411-member assembly cohort includes ambiguous proteins with no qualifying adhesion Pfam domain.

### Assembly quality and protein mapping

Assembly QC separated mitochondrial sequences by header and non-nuclear identifiers. Nuclear sequences supplied N50, L50, maximum length, N content and GC content. GC used called A/C/G/T bases as the denominator. The audit excluded mitochondrial alignments before classification. The miniprot wrapper specified `miniprot -t 8 --gff --outn=5 --outs=0.7 ASSEMBLY.fa PROTEIN.fa`. Alignments were ordered by protein coverage, score and identity. Placements on the same sequence overlapping at least 50% of the shorter genomic span were collapsed.

A full-span placement required ≥85% protein coverage. At ≥70% identity, one intact full-span placement gave *Complete* and two or more gave *Multi_Copy_Candidate*. Without an intact placement, a full-span high-identity match with a frameshift or stop gave *Intact_Frameshift_Or_Stop*. Complementary fragments on at least two sequences required ≥70% identity, pairwise overlap below 25% of the shorter covered protein span and at least 15 percentage points of coverage gain over the best qualifying single alignment. The audit classified these placements as multisequence splits (source field `Multi_Contig_Split`).

For remaining placements, an alignment within 500 bp of a sequence boundary was edge-truncated and other placements were internal partials. If only low-identity full-span matches were available, disrupted matches retained the frameshift/stop label and intact matches were internal partials. No retained alignment gave *Unmapped*. The completeness percentage combines complete and multiple-copy candidates. Fragmentation combines edge truncations and multisequence splits. Multiple placements alone do not establish gene duplication.

### Length, repeat structure and HSP burden

The statistical unit was the WBPS18 gene. Five ordinary least-squares models used natural-log transformations of the form $\log(1+x)$. Outcomes were homology HSP counts in all genes and in homology-positive genes, Fibronectin-family HSP counts in genes assigned to that family, and genomic interval counts in all genes and in interval-positive genes. Predictors included an intercept, transformed protein length, exon count and total FNIII plus Ig repeat count, and binary indicators for Tier 2 sarcomeric/signaling and Tier 1 membership. The fit retained finite, linearly independent columns. With residuals $e_i$ and leverages $h_i$, the HC3 covariance estimate was

$$
(X^\top X)^{-1}X^\top\operatorname{diag}\left[\frac{e_i^2}{(1-h_i)^2}\right]X(X^\top X)^{-1}.
$$

Two-sided tests and 95% confidence intervals used the Student *t* distribution with residual degrees of freedom. These are conditional associations. Domain counts and tier indicators share classification inputs.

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

The paired porcine contrast used `~ pair_id + condition` on six libraries. The unpaired wall contrast used `~ condition` on the six wall libraries. PRJNA1218421 used a single seven-condition model across 21 libraries, sharing dispersion estimation across its nine contrasts. DESeq2 Wald tests compared case with control at α = 0.05. Only genes with an adjusted *P* value entered the tested denominator. Calls required a Benjamini–Hochberg (BH) adjusted *P* ≤0.05 and absolute log₂ fold change ≥1. The sign gives the direction in the first named condition relative to the second.

For each contrast, Fisher’s exact tests compared the proportion of DE genes in a category with that in its tested complement. Tests considered upregulation, downregulation and either direction. One-sided enrichment and two-sided probabilities received separate BH corrections within category type and direction. Table S9c retains rows meeting the one-sided adjusted threshold and every category whose name contains `Tier1`, including the combined foreground. Selection took place after correction.

For pairing sensitivity, the same six porcine libraries were analyzed under all six possible pairings and once without pairing. The sensitivity analysis used median-ratio normalized counts scaled to counts per million using the mean normalized library total and transformed as $\log_2(\mathrm{CPM}+1)$. The paired statistic used within-pair differences and the unpaired statistic used pooled variance. For residual degrees of freedom $d$, the moderated variance was $(3s_0^2+ds_g^2)/(3+d)$, with $s_0^2$ the median positive variance among tested genes. Two-sided *t* tests used $d+3$ degrees of freedom, followed by BH correction and the same fold-change and adjusted significance thresholds. Jaccard similarity was the intersection divided by the union of DE gene sets.

### Orthology scope and independent cyst proteomics

The WBPS18 Compara file was joined by normalized gene identifier. The analysis excluded self-species records and applied no additional identity threshold. The export lacked orthology subtype information. Each gene received the broadest observed category in descending order of scope, from fungal outgroup to other metazoans, non-cestode flatworms, other cestodes and other *Taenia*. Of 12,356 genes, 3,190 fell in `Broad_Metazoan_Or_Platyhelminth`, 1,166 in `Platyhelminth_Observed` and 0 in `Unclassified_Ortholog_Observed`. The 1,258 genes without a recorded ortholog formed a separate category. Three Tier 1 candidates illustrate gaps in Compara clustering. `TsM_000819700` and `TsM_000495600` were classified as `Taenia_Observed_Only` and `TsM_000383800` as `No_WBPS_Ortholog_Recorded`, yet all three had direct BLASTP hits to *Echinococcus multilocularis* (Table S5). Sequence similarity alone does not establish orthology. Database coverage, assembly completeness and annotation affect this hierarchy. It cannot establish lineage restriction, duplication or expansion.

Proteomics support came from the “Taenia solium proteins” worksheet of [Navarrete-Perea et al. (2017), S2 Data](https://doi.org/10.1371/journal.pntd.0005962.s009) (PRIDE PXD005270). All `TsM_` identifiers in the protein ID field were extracted, case-normalized and stripped of numeric version suffixes for exact matching. Multiple records per gene contributed the maximum peptide count, mean skeletal-muscle (SM) and central-nervous-system (CNS) abundances, and minimum reported *P* value. The CNS–SM column is the difference of these means. A source-table match defined detection and ≥2 reported peptides defined higher-confidence support. These are reported peptide counts, without a requirement that each peptide be unique to one isoform.

The analysis compared each tier with the non-adhesin and Tier 3 backgrounds using gene-level Fisher tests. One-sided *P* values were BH-adjusted across tiers separately for each comparator and detection definition. Self-comparisons have blank test statistics. Of 12,356 WBPS18 genes, 3,336 had a match and 2,825 had support from at least two peptides. Shared peptides, release-specific identifiers and extraction limits constrain interpretation.

## Supplementary Note S1. Held-out search-engine concordance gate (G4) and hybrid engine allocation

The prespecified thresholds required interval F1 ≥0.85 at IoU ≥0.5, base-pair F1 ≥0.90, family-level Spearman correlations ≥0.95 for both filtered HSPs and intervals, split and merge rates each ≤0.10 and no strand mismatches. **No accelerated comparison against BLASTX met all criteria.** The recorded decision was a conditional allocation by query type. The CPU–GPU comparison addressed implementation concordance separately (Table S2 and Figure S1A).

**Genomic scaffolds.** GPU MMseqs2 returned 210 intervals against 160 BLASTX intervals. The 126 matched pairs gave interval F1 0.6811 and base-pair F1 0.8148. Family-level Spearman correlations were 0.9506 for intervals and 0.9303 for filtered HSPs. Fifteen reference intervals split (9.38%). No candidate merges or strand mismatches were detected. The per-ORF search can retain local matches that compete for reporting space in a scaffold-wide search. GFF3 reconciliation found 202 exonic intervals with MMseqs2 and 153 with BLASTX. Both produced five intergenic intervals. MMseqs2 recovered 23 of the 24 BLASTX-supported genes (95.8%) among 32 supported genes. These observations motivated genomic use with gene reconciliation despite failure of the original interval thresholds.

DIAMOND very-sensitive mode returned 37 candidates and matched only 30 of 160 reference intervals (18.75% recall), consistent with loss of spatially separated matches on long queries. Range culling with frameshift penalty 15 recovered 110 candidates but introduced 24 merged candidates and reduced base-pair precision to 0.7076. Bridging separate exonic matches across introns is consistent with that pattern. Merged candidates flag possible intron bridging. The overlap statistic alone cannot establish the cause of each merge.

**CDS and proteins.** A spliced CDS can encode several conserved domains separated by less conserved sequence. When extension through those intervening regions increases the aggregate alignment score, identity averaged over the longer alignment may fall below the HSP filter. For WBPS18 query `TsM_000212700` and reference `A0ACH3J6D5`, BLASTX reported a Laminin G match with 84 identities in 161 residues (52.2%). MMseqs2 aligned 650 identical positions over 3,066 residues (21.2%) and DIAMOND aligned 654 over 3,058 (21.4%). Both extended alignments failed the 30% threshold. On the CDS panel, MMseqs2 interval F1 rose from 0.7870 to 0.7982 with ten alternative alignments, while DIAMOND reached 0.8134. Production therefore retained BLASTX for CDS and BLASTP for proteins. The benchmark directly evaluated translated nucleotide queries.

**CPU–GPU concordance.** CPU MMseqs2 with `--gpu 0 -s 5.7 --min-length 50` omitted the shortest translated ORFs relative to the GPU baseline (minimum length 30). This reduces the number of queries with little opportunity to satisfy the 50-residue alignment filter. The observed parity was empirical. All 210 GPU intervals had one-to-one CPU matches, with identical primary family assignments and no strand mismatches. Base-pair F1 was 0.9987. The two runs shared 2,493 distinct hit identifiers among 2,902 GPU and 2,916 CPU identifiers. Thus 210/210 describes interval recovery at the specified IoU, without implying identical boundaries or hit lists.

## Supplementary Note S2. Self-match exclusion, CDS coverage and Fibronectin title matches

The frozen inclusive FASTA contained 1,015,762 entries. Removing the 195 headers with `OX=6204` before CD-HIT prevented *T. solium* sequences from serving as cluster representatives or displacing related non-self sequences. Independent clustering yielded 535,431 non-self and 535,561 inclusive representatives. The difference of 130 representatives need not equal the number of excluded records.

In the WBPS18 genome, inclusion of self matches changed filtered HSPs from 67,805 to 68,394, intervals from 4,705 to 4,782 and distinct exonic genes from 2,049 to 2,062. Diagnostic CDS searches returned 66,898 filtered HSPs and 2,910 intervals without self matches, compared with 67,012 and 2,912 with self matches. These are deduplicated totals. Adding the family rows can double-count HSPs.

With the same non-self CDS search, `transcriptome_strict_70` retained 4,851 HSPs and 404 intervals, compared with 66,898 and 2,910 under `diagnostic`. The reciprocal coverage requirement penalizes isolated domain matches in proteins of different lengths or architectures. The strict profile therefore measures sensitivity to a near-full-span criterion. Both profiles use annotated coding sequences and provide no independent evidence of RNA abundance.

**Fibronectin title matches.** A positive coefficient for FNIII/Ig count and a negative coefficient for the sarcomeric/signaling tier can coexist because the response counts title matches (Table S7). Of 11,006 Fibronectin BLASTP HSPs, 9,508 (86.4%) came from 516 queries without a detected FNIII or Ig domain. Matches to the ankyrin repeats of multidomain targets such as FANK1 inherit “Fibronectin” from the target title. The 35 ankyrin-repeat queries (34 with Ank_2 and one with Ank_4 alone) contributed 5,804 HSPs (52.7%), of which 4,243 matched titles explicitly mentioning ankyrin. Seven longer than 1,167.2 aa accounted for 3,716 of the 4,795 HSPs (77.5%) lost on excluding the longest 5%. Conversely, the PF00041 cross-reference admitted targets whose titles lacked “Fibronectin,” including titin. All 19 Tier 2 sarcomeric/signaling queries filled the 500-target BLASTP reporting limit. They yielded 23,227 qualifying library HSPs but only 65 Fibronectin title matches. This saturation limits the family count even for repeat-rich proteins.

**Salmon target count.** The WBPS18 `CDS_transcripts.fa` contains all 12,356 model identifiers. Salmon retained one sequence from each of eight identical CDS pairs, leaving 12,348 distinct targets. The [duplicate-cluster record](../data/analysis/rnaseq_salmon/salmon_index_decoy/duplicate_clusters.tsv) identifies the eight models without separate estimates, comprising seven background genes and one Tier 3 gene. All Tier 1 and Tier 2 models remained represented.

## Supplementary Note S3. RNA-seq quality control, host effects and pairing uncertainty

**Mapping-rate sensitivity.** All 32 paired-end runs yielded quantifications. The strict ≥30% threshold retained all 21 PRJNA1218421 libraries (51.34–60.68%) and none of the nine PRJNA1108604 libraries (10.64–18.01%). The calibrated ≥10% threshold retained the latter nine, each with 3.52–7.22 million mapped pairs. The nine PRJNA1218421 contrasts had identical tested, upregulated and downregulated counts under both thresholds. The two additional PRJNA1108604 contrasts depend on the calibrated analysis. Low mapping rates leave uncertainty about read composition and the representativeness of the mapped fraction.

**PRJNA1108604.** The `racemose_wall` libraries came from human CNS cysts and the `vesicular_wall` libraries from porcine muscle cysts. Morphology, host and tissue niche are inseparable in this comparison. The primary anatomical contrast used scolices and vesicular walls from three porcine cysts. Sequential replicate labels supplied the nominal pairing. The available evidence does not independently verify those pairings by genotype.

Nominal paired DESeq2 called 1,330 genes (666 up and 664 down among 9,133 tested). The moderated sensitivity analysis called 890 genes under the nominal pairing, of which **812/890 (91.2%)** also appeared in the DESeq2 set. This percentage uses the nominal sensitivity set as denominator. It does not measure robustness to reassignment. Across all six pairings the number of calls ranged from 26 to 890, and only 25 genes met the criteria in every pairing (7 up and 18 down). The unpaired model called 807 genes and shared 651 with the nominal sensitivity set (Jaccard 0.6224). Pair identity materially affects the results (Figure S1B).

Of the 17 Tier 1 candidates upregulated in scolex by paired DESeq2, 0/17 met the moderated-test criteria under all six pairings. The unpaired test retained 5/17 as significantly upregulated (`TsM_000428500`, `TsM_000233200`, `TsM_000174200`, `TsM_000086800` and `TsM_000059700`). For 16/17, the lowest scolex TPM exceeded the highest vesicular wall TPM. Wall 1 (`SRR28957002`) had the highest wall TPM for 16/17, with a median of 1.90 TPM across the 17 candidates compared with 0.94 and 0.51 in the other wall libraries. These descriptive differences do not resolve pairing. Table S5 also flags the seven Tier 1 genes enriched in vesicular wall by paired DESeq2.

**PRJNA1218421.** Eighty-four cysts from one naturally infected pig were distributed among seven conditions, each represented by three pools of four cysts. Replication measures within-donor variation among pools. The cultured groups shared a non-cultured baseline. Harvest at 24–48 h depended on morphological evagination, and comparisons across times also changed evagination state. Within-time comparisons of taurocholic acid exposure provide the most direct treatment contrast. Generalization across pigs requires independent host replication.

For a study-wide sensitivity analysis, we applied BH adjustment jointly to 108 one-sided Fisher tests (six evidence tiers × nine contrasts × two directions) before selecting rows for Table S9c. We denote cultures with and without taurocholic acid by TA+ and TA−, respectively. At 24–48 h TA+, downregulation relative to non-cultured cysts had a study-wide FDR of 0.140 for Tier 1 (within-contrast FDR 0.031) and 3.9 × 10⁻⁴ for Tier 2 linkers. Tier 2 sarcomeric/signaling genes were enriched among genes downregulated at 24–48 h TA+ relative to 6 h TA+ (FDR 4.9 × 10⁻⁵). Of the 13 Tier 1 genes downregulated at 24–48 h TA+ versus baseline, 12 showed a rebound in mean TPM at 120 h TA+ and five remained significantly downregulated versus baseline. Across Tier 1, downregulation was no longer enriched at 120 h TA+ (6/77, within-contrast tier FDR 0.720). Neither TA− comparison with baseline showed significant Tier 1 enrichment (24–48 h, 6/78 down, tier FDR 0.353). The time-matched TA+ versus TA− contrasts also showed no significant directional enrichment in Tier 1.

**PRJNA733169.** Two single-egg libraries (EN1dxA and EN2dxA) mapped at 1.32% and 1.50%. The separate descriptive atlas retained both for abundance and percentile ranks, with 4,928 of 12,348 genes at mean TPM ≥1. Low mapping limits interpretation of nondetection. The genomic proglottid run SRR14668031 was excluded. No egg DE test or cross-BioProject contrast was performed.

## Supplementary Figure S1 legend

### [Figure S1. Search-engine concordance and sensitivity to cyst pairing](../figures/FigS1_g4_engine_benchmark_and_pairing_sensitivity.png)

**A. G4 engine concordance on 30 held-out scaffolds.** The “Intervals (cand./ref.)” column gives candidate and reference interval counts. Shading indicates interval and base-pair F1, Pearson correlation of per-family interval counts and primary-family agreement. Darker shading denotes higher concordance. “Merged intervals” counts candidate intervals overlapping multiple reference intervals (nonzero counts boxed). RC F15 indicates DIAMOND range culling with a frameshift penalty of 15. The last row compares CPU MMseqs2 (minimum length 50 aa) against GPU MMseqs2 (minimum length 30 aa). **B. PRJNA1108604 pairing sensitivity for scolex vs. vesicular wall.** Bars count differentially expressed genes (BH-adjusted *P* ≤ 0.05, |log₂ FC| ≥ 1; 9,899 genes tested) in empirical Bayes moderated *t* tests for the nominal pairing, all five alternative pairings of the three porcine cysts and the unpaired analysis. Points give Jaccard similarity to the nominal set. Across all six pairings, 25 genes met the criteria. Of the nominal DE genes, 812 of 890 (91.2%) also appeared among the 1,330 primary DESeq2 DE genes (9,133 tested) in Figure 5. Source data appear in Tables S2 and S9.

## Supplementary table index and legends

The [workbook](supplementary_tables/Supplementary_Tables_S1_to_S10.xlsx) opens on a linked index. The CSV links below provide the same records. In tables with several sections, the `Section` column identifies the corresponding worksheet. Separate CSVs for these sections use the worksheet names prefixed by `Table_`. Short and descriptive full-table filenames contain identical data. Blank cells denote unavailable, undefined or inapplicable values. Zero denotes a recorded numerical value. Percentages are on a 0–100 scale, and proportions, correlations and probabilities retain their original units.

| Table | Contents | Data rows |
|---|---|---:|
| [S1](supplementary_tables/Table_S1.csv) | Input checksums, UniProt family counts and provenance | 85 |
| [S2](supplementary_tables/Table_S2.csv) | G4 held-out search comparisons | 7 |
| [S3](supplementary_tables/Table_S3.csv) | Phase A genome, CDS and crossover results | 25 |
| [S4](supplementary_tables/Table_S4.csv) | WBPS18 interval-to-gene reconciliation | 44 |
| [S5](supplementary_tables/Table_S5.csv) | Tier 1 candidates, assembly support and pairing sensitivity | 87 |
| [S6](supplementary_tables/Table_S6.csv) | Tier 2 and ambiguous proteins | 324 |
| [S7](supplementary_tables/Table_S7.csv) | HC3 regression, bootstrap sensitivity and Fibronectin title matches | 39 |
| [S8](supplementary_tables/Table_S8.csv) | Assembly quality and protein mapping | 12 |
| [S9](supplementary_tables/Table_S9.csv) | RNA-seq QC, DE, enrichment and pairing | 245 |
| [S10](supplementary_tables/Table_S10.csv) | Compara scope and cyst proteomics | 40 |

**Table S1. Frozen references.** S1a lists 11 file paths and SHA-256 digests. S1b compares the 25 legacy adhesin-related family counts for the non-self and inclusive libraries. S1c contains 49 provenance entries covering the production decisions, 59 referenced manifests, library audits, the Navarrete-Perea source citation and SHA-256 digests for the production, proteomics and figure manifests and all PNG and PDF figures. The family assignment sum can exceed the number of unique representatives.

**Table S2. Engine performance.** Four scaffold comparisons and three CDS comparisons report complete concordance statistics. Query counts refer to panel size. Candidate and reference counts refer to filtered intervals. Gate status records the overall decision. GFF3 fields apply to the scaffold comparison for which the decision file provided them.

**Table S3. Phase A family comparison.** Each row contains one family across four non-self genomes, the inclusive WBPS18 genome and the three WBPS18 CDS profiles. Historical `BLAST` column labels also cover genomic MMseqs2 results. The three crossover columns count distinct reference IDs in each WBPS18 arm and their intersection. An interval is assigned to a single primary family.

**Table S4. WBPS18 GFF3 reconciliation.** Each library contributes 21 represented families and a total row. Families without primary intervals are visible in S3. The total counts each assigned gene once. The splitting ratio uses exonic intervals and exonic genes exclusively.

**Table S5. Tier 1 catalog.** One row per candidate combines the integrated evidence fields with best placement, coverage, identity, alignment count and status in each assembly. Five proteins carry the `Pfam_Rescue` flag. Expression columns identify individual contrasts and stages. Paired DESeq2 flags distinguish 17 scolex-enriched and seven vesicular wall-enriched candidates. The unpaired moderated *t* columns give status, log₂ fold change and BH-adjusted probability. `Scolex_Up_Unpaired_Robust` requires upregulation in both paired DESeq2 and the unpaired moderated test. Further columns count pairings with significant upregulation, flag agreement across all six and test whether minimum scolex TPM exceeds maximum wall TPM. A blank adjusted probability indicates no evaluable result for that record.

**Table S6. Linkers, repeat-rich proteins and ambiguous models.** The table includes 171 intracellular linkers, 19 sarcomeric/signaling proteins and 134 ambiguous or incomplete models. Of the 44 audited rescues, 39 occur here and five in S5. The two catalogs are disjoint.

**Table S7. HSP and interval burden.** S7a reports 30 coefficient rows from five models, including intercepts, HC3 standard errors, two-sided tests, confidence intervals and model fit. S7b lists five cohorts, retained gene and HSP counts, interval reductions and percentile confidence limits for Fibronectin-family HSP reduction. Each exclusion uses the full cohort as its reference. [S7c](supplementary_tables/Table_S7c_Fibronectin_Hitchhiking.csv) compares all qualifying library HSPs with those assigned to Fibronectin by target title. The first three rows restrict queries to those with at least one such assignment. Ankyrin repeats comprise Pfam names `Ank` and numbered `Ank` variants. The groups overlap and each row specifies its percentage denominator. The final row includes all 19 sarcomeric/signaling proteins.

**Table S8. Assembly audit.** Each assembly contributes one row for the full proteome (12,356), the combined Tier 1, Tier 2 and ambiguous cohort (411) and Tier 1 alone (87). Assembly metrics repeat across cohorts. Mapping categories are mutually exclusive. Excluded non-nuclear alignments count alignment records.

**Table S9. Within-study expression.** S9a lists 32 runs and their eligibility for each DE analysis. Egg libraries failed strict QC and were outside the calibrated DE analysis. S9b summarizes 11 unique contrasts with strict and calibrated counts side by side. S9c contains 195 unique tests, the union of 107 significant one-sided tests and 99 Tier 1–related tests, with 11 in both sets. The additional study-wide FDR column applies only to PRJNA1218421 directional evidence-tier tests (Note S3). S9d records six paired assignments and the unpaired analysis. The overlap column counts genes shared with primary DESeq2.

**Table S10. Observed orthology and larval cyst detection.** S10a contains six tier summaries and an overall row. S10b gives 12 tier-by-comparator records, including comparator baselines. S10c lists the 21 detected Tier 1 proteins, 18 supported by at least two peptides. These detections concern the whole cyst extract.

### Reproducing the tables

Run `./.venv/bin/python -W error scripts/build_supplementary_tables.py` from the repository root with pandas and openpyxl available. The [builder](../scripts/build_supplementary_tables.py) reads the frozen analysis outputs, raw reference records and figure manifest. It reconstructs the seven moderated tests from the count and TPM matrices using the archived pairing maps, checks their totals against Table S9d and then selects the Tier 1 rows. It validates catalog joins and DE counts, writes each table and reopens the CSV and Excel exports to check headers, values and row counts before replacing the published files.
