# Protein architecture, reference annotations and counting units shape the predicted adhesome of *Taenia solium*

**Running title**  
The predicted adhesome of *Taenia solium*

**Authors and affiliations**  
[Author list to be finalized]  
[Affiliations and corresponding author to be finalized]

## Abstract

**Background**

The scolex of *Taenia solium* develops within the larval cyst and anchors the adult tapeworm in the intestine. Shared domains complicate the identification of proteins involved in adhesion. We asked how sequence architecture and summary measures affect the apparent repertoire and whether candidate transcripts differ between the scolex and vesicular wall.

**Methodology/Principal Findings**

Genome searches yielded 67,805 local alignments after overlap pruning. In a parallel summary, 4,705 genomic intervals implicated 2,056 annotated genes. Collagen led by alignment count, Fibronectin by interval count and Lectin by gene count. Only 60/589 models with Fibronectin-labeled matches had a detectable fibronectin type III (FNIII) domain. Conversely, 60/64 models with FNIII received that label. We identified 87 candidate models with adhesion-related domains and predicted signal peptides or transmembrane segments. Under a relaxed mapping threshold and nominal pairing of six porcine tissue libraries, 17/76 tested candidates met both criteria for higher scolex expression (estimated log₂ fold change ≥1 and adjusted *P* ≤0.05), versus 649/9,057 other genes (odds ratio 3.73, exact 95% confidence interval 2.03–6.54, adjusted *P* = 7.4 × 10⁻⁵). Unpaired DESeq2 retained 15 of the 17. Restriction to models with either predicted feature and adjustment for topology, coding-sequence length and abundance reduced the odds ratios to 1.91 (95% CI 1.02–3.59) with nominal pairing and 1.59 (0.83–3.06) without pairing. The full set showed little evidence of a coordinated expression shift. Whole-cyst proteomics supported 21/87 candidates.

**Conclusions/Significance**

Reference descriptions and counting units can change which family appears most abundant. The anatomical association is consistent with tissue differentiation, subject to low mapping rates and uncertain sample pairing. Cellular localization and involvement in host attachment remain unresolved.

## Author Summary

The adult tapeworm uses its head, or scolex, to anchor itself to the intestine. The scolex forms inside a larval cyst. We asked how reliably the names of similar proteins identify potential adhesion molecules and whether the corresponding genes tend to be more active in the scolex than in the cyst wall.

A single gene can produce many matches, and a match can inherit a name from a different part of a reference protein. Only about one in ten proteins labeled Fibronectin had a detectable fibronectin type III domain, a structural unit found in several types of proteins. We examined these units and predicted signals for protein transport or membrane insertion throughout the tapeworm’s protein catalog. We identified 87 candidates. Among those we could assess, 22% met both our statistical criterion and our threshold of an estimated twofold increase in scolex RNA. The corresponding share among other genes was 7%. The difference narrowed when we compared genes with similar properties. The tissues may also differ in the kinds of cells they contain. The data leave open where these proteins occur and whether they help the tapeworm attach to its host.

## Introduction

Humans acquire intestinal taeniasis by eating pork containing viable *Taenia solium* cysticerci [1]. The scolex evaginates as the tapeworm develops in the intestine. In experimental hamster infections, the suckers and rostellum make close contact with the intestinal villi [2]. The larval scolex already contains specialized neural and muscular structures [3]. How the parasite organizes these tissues before intestinal establishment remains incompletely understood.

Adhesion has different biological contexts across the life cycle. Activated oncospheres interact with cellular substrates [4]. Within a cysticercus, cell contacts and extracellular matrix (ECM) can contribute to tissue integrity. These internal functions have a direct precedent in *T. solium*. Fasciclins with adhesive activity have been localized to the parenchyma of both scolex and bladder wall [5]. A protein involved in tissue organization could thus be abundant in the scolex without being exposed to the host.

Cysticercus transcript surveys identified sequences related to cadherins, cytoskeletal junctions and fibronectin type III (FNIII) domains [6]. Comparative tapeworm genomics revealed diverse extracellular architectures [7], and a predicted *T. solium* secretome contained immunoglobulin-like (Ig), FNIII and cadherin domains [8]. Genome annotations now allow individual local matches to be traced to intervals, gene models and predicted proteins [9].

These units answer different questions. Fibronectin is an ECM protein. An FNIII domain is a structural module shared by proteins with diverse functions. Binding to fibronectin is a separate biochemical property. Here a *Fibronectin-labeled alignment* means that the description of a reference protein matched a name filter. In a multidomain protein, the aligned region may lie outside the domain that supplied the name [10]. Repeated domains and discontinuous coding regions can also yield several local matches to one gene.

The integrin adhesome describes a network of adhesion complexes and their associated proteins [11,12]. We use *predicted adhesome* for a catalog defined by reference sequence matches or selected domain architectures. We distinguish the full catalog from Tier 1, whose models combine selected domains with predicted secretory or membrane features. Membership alone establishes neither physical complex membership nor direct interaction with the host. We asked how the inferred repertoire changes with the unit of analysis and how frequently candidates with predicted secretory or transmembrane features occur among genes expressed more highly in the larval scolex than in the vesicular wall. We examined other developmental samples and whole-cyst proteomics as complementary evidence [13–16].

## Results

### 1. Three reference labels lead at different levels of the genomic analysis

The reference library excluding *T. solium* contained 535,431 representatives after removing 195 records before clustering (Table S1). Benchmarking supported separate search strategies for genomic and spliced sequences (Figure S1, Table S2 and Supplementary Note S1). In the WormBase ParaSite release 18 (WBPS18) genome, 67,805 of 217,554 high-scoring segment pairs (HSPs) remained after filtering and pruning overlaps within each hit. In a separate summary, 67,912 HSPs that passed the alignment thresholds before pruning supported 4,705 non-redundant intervals across targets (Figure 1A, Tables 1 and S3). Of these intervals, 4,258 (90.5%) met the exonic overlap criterion. Another 35 overlapped a single gene without overlapping an exon. Three overlapped only exonic sequence within the gene, spanning 7, 9 and 13 bp of exon, below the 15-bp cutoff. The remaining intervals comprised 371 intergenic, 24 multigene and 14 opposite-strand intervals. The 2,056 assigned genes included 2,049 with exonic support, giving 2.08 exonic intervals per exonic gene (Table S4).

Collagen led the 25 labels with 17,553 overlap-pruned HSPs, compared with 7,217 for Fibronectin and 5,108 for Lectin. Each HSP could carry several labels. With one primary label per interval, Fibronectin led with 735 intervals. Lectin accounted for 692 and Collagen for 487. Removing intergenic intervals excluded 137 Fibronectin matches (18.6%) and 50 Lectin matches (7.2%). This step alone reversed the ranking to 598 versus 642 (Figure 1B). Multiple intervals per annotated gene widened the gap. Fibronectin contributed 585 exonic intervals to 258 genes (2.27 per gene), compared with 632 to 394 (1.60) for Lectin. Including all uniquely assigned intervals gave 261 and 394 distinct genes, respectively. Omitting the three subthreshold overlaps left 2,054 genes overall, including 259 with Fibronectin and 394 with Lectin labels. Across all categories, 166 genes received multiple family labels.

The median exonic fraction of the 4,258 exonic intervals was 97.0%. Requiring at least half the interval to overlap retained 4,205 intervals. Fibronectin and Lectin then had 257 and 387 genes with exonic support, respectively (Table S4). Restoring self-records increased the totals to 4,782 intervals (+1.64%) and 2,069 genes (+0.63%). Changes in individual family assignments were larger. Cadherin declined from 433 to 368 intervals while Protocadherin increased from 221 to 278. These are shifts in reference labels under reclustering of the same query genome.

The parallel search of predicted coding sequences (CDS) gave a different ranking under stringent coverage requirements (Figure 1C). Without a minimum coverage, Lectin accounted for 530 intervals and Fibronectin for 319. Requiring each local alignment to cover at least 70% of both sequences left 41 Lectin and 55 Fibronectin intervals. The coverage requirement reduced the overlap-pruned HSP count by 92.7% (66,898 to 4,851). In the separate interval summary, support fell from 88,423 to 4,867 HSPs and the interval count from 2,910 to 404 (Table S3). It can exclude genuine shared domains in proteins with different architectures.

### 2. Domain architecture and topology define 87 Tier 1 candidate models

Of 12,356 reference proteins, 2,762 matched at least one adhesion-related reference label. Of these, 2,395 had support from sequence similarity alone under our classification (Tier 3). A proteome-wide domain screen added 44 proteins, bringing the catalog to 2,806 models, including 411 in Tiers 1–2 or the ambiguous group (Figure 2A, Table 1). Seventeen of the 44 had hits to references lacking qualifying labels. The other 27, including five Tier 1 candidates, had no retained BLASTP hit. For all 82 Tier 1 models with a retained hit, the best reference entry was unreviewed (UniProtKB/TrEMBL, 75 with evidence code PE=4 and seven with PE=3).

Tier 1 comprised 87 predicted protein models (0.70% of the proteome). We predicted a signal peptide (SP) alone in 26, an SP plus a transmembrane (TM) segment in 28 and TM segments alone in 33 (Figure 2C). Three models lacked an initiating methionine. Nineteen had just one or two FNIII or Ig domains and no other detected Pfam domain (Table S5). Two matched phosphatase-labeled reference proteins, one annotated as PTPRQ. Neither candidate had a detectable catalytic domain.

Cadherin and Protocadherin labels occurred in 43 and 40 candidates, respectively. Of the 44 with either label, 39 had both. Pfam also identified 39 candidates with cadherin-related domains, but only 37 belonged to both groups of 39. Five candidates with a sequence label lacked a detectable cadherin domain (Figure 2B). Similarly, only three of the 12 Tier 1 models with Lectin-labeled matches had a retained Pfam domain with “lectin” in its name.

The domain list shaped both inclusion and exclusion. TsMFas1 (`TsM_000655200`) and TsMFas2 (`TsM_000825900`) fell outside the catalog despite their reported adhesive activity [5]. An integrin-labeled protein (`TsM_000988700`) remained in Tier 3 because its `Integrin_A_Ig_3` domain was outside the qualifying list. The Tier 1 model `TsM_000157100` has an L-type lectin-like domain, an SP and one TM segment (Table S5). The cargo receptor ERGIC-53 illustrates how such an architecture can support intracellular transport [17]. The function of this candidate remains unknown.

Of 171 putative Tier 2 linkers, 109 carried plaque or cytoskeletal domains and 62 carried adhesion or ECM domains without predicted SP or TM segments. For example, `TsM_000925000`, the collagen IV homolog studied by Orrego et al. [13], fell in the latter group despite 112 reported peptides. Absence of a predicted targeting signal leaves localization unresolved. We separately classified 19 sarcomeric or signaling proteins and 134 ambiguous or incomplete models (Table S6).

### 3. Protein architecture and reference descriptions shape alignment counts

Across all 12,356 models, 60 of the 589 with Fibronectin-labeled matches had a detectable FNIII domain (10.2%). Conversely, 60 of the 64 with an FNIII domain received the label (93.8%, Figure 3E). Those 60 accounted for 1,318 of 11,006 labeled protein HSPs (12.0%). Thirteen models had Ig without FNIII and contributed 180 HSPs. The remaining 516 lacked both detected domains yet contributed 9,508 HSPs (86.4%).

In 35 proteins, 5,804 HSPs overlapped an ankyrin-repeat envelope. The median fraction of each overlapping query span covered by ankyrin repeats was 97.7% (interquartile range 94.3–100%). Requiring at least 50% overlap retained 5,801 HSPs and requiring 90% retained 4,862 (Table S7). Among the 5,804, 4,243 matched descriptions explicitly mentioning ankyrin, including variants of “Fibronectin type 3 and ankyrin repeat domain protein 1”. Thus local similarity to an ankyrin repeat could transfer a Fibronectin label.

Among 589 proteins with Fibronectin-labeled matches, the partial regression coefficient for combined FNIII/Ig repeat count was +0.840 (*P* = 2.86 × 10⁻⁵) and that for protein length was +0.221 (*P* = 0.019). The Tier 1 coefficient was −0.117 (95% confidence interval [CI] −0.685 to +0.451, *P* = 0.685). The model explained little of the variation in log-transformed HSP counts (*R*² = 0.065). At fixed length, repeat and exon counts and Tier 1 status, sarcomeric/signaling classification was associated with fewer Fibronectin-labeled HSPs (β = −1.631, *P* = 1.87 × 10⁻⁴) (Figure 3A, Table S7).

Only 10 of the 19 sarcomeric or signaling proteins had Fibronectin-labeled matches and contributed to this regression. Across the full library, the 19 accounted for 23,227 of 253,642 filtered HSPs. Of these 23,227, only 65 carried a Fibronectin label and 23,000 (99.0%) lacked a recognized family label. All 19 queries and 18 of 35 ankyrin-repeat queries reached the 500-target reporting limit before filtering (Table S7e). The 18 capped ankyrin queries contributed 5,306 of the 5,804 overlapping HSPs (91.4%). The number and labels of any omitted matches and the direction of any bias are unknown.

Of the 2,056 genes assigned genomic intervals, 20 were annotated as nontranslating CDS. Among the remaining 2,036 genes with reference proteins, exon count was positively associated with the number of intervals per gene (β = +0.214, *t* = 14.08, *P* = 4.87 × 10⁻⁴³, full model *R*² = 0.336). Across all 12,356 models, the corresponding coefficient was +0.0104 (95% CI −0.0046 to +0.0254, *P* = 0.173, Table S7a). The first estimate describes variation conditional on detection. The Spearman correlation between protein length and interval count was 0.372 among these 2,036 models and 0.220 across all 12,356 models, including those with zero intervals (Figure 3C).

Excluding the 19 sarcomeric or signaling proteins removed 16.7% of genomic Fibronectin intervals assigned to protein models (587 to 489) but only 0.59% of Fibronectin-labeled protein HSPs. Excluding the longest 5% of proteins removed 43.6% of the HSPs (bootstrap 95% CI 18.9–60.0%) and 29.3% of corresponding genomic intervals. Seven ankyrin-repeat proteins accounted for 3,716 of the 4,795 excluded HSPs (77.5%, Figure 3). The length filter also removed 23 of the 87 Tier 1 candidates.

### 4. Seventy-five models meet the alignment criteria in all four assemblies

The four assemblies yielded 4,705 (WBPS18), 4,933 (Mexico), 4,529 (GCA_002082475.1) and 4,601 (Puno/Huancayo) intervals. The leading 15 labels had identical ranks (Table S3). Interval density ranged from 38.0 to 39.6 per nuclear Mb. The relationship between interval count and nuclear span was descriptive (*R*² = 0.985, Figure 1D). The builds share source material.

All 87 Tier 1 queries and all 411 queries in the broader cohort had some alignment in every assembly (Figure 4, Table S8). In the same order, 98.85%, 97.70%, 93.10% and 86.21% of Tier 1 queries had a complete alignment. Across all four assemblies, 75 of 87 (86.2%) met the completeness criteria. Of these 75, 72 had 100% reported coverage in all four builds. Two of the 75 lacked an initiating methionine. Coverage measures recovery of the annotated sequence, which can itself be incomplete. Of the 75, 74 had one qualifying placement per assembly. The exception, `TsM_000449900`, had multiple qualifying placements in Mexico, which alone cannot establish gene duplication. Among the 12 remaining queries, six met the criteria in three assemblies and four in two. One met them in a single assembly and one in none. For `TsM_000439000`, the aligner reported a frameshift or stop in every build despite the absence of an internal stop in the annotated protein. This discrepancy between model and alignment leaves its integrity uncertain.

Seventy-nine Tier 1 models had exonic support in the genomic interval search. The other eight, including all five added without a retained BLASTP hit, met the protein alignment criteria in every assembly. One of the eight, `TsM_000428500`, had no assigned genomic interval. Its best protein match carried a Claudin-4-like label despite the model’s ADAMTS and thrombospondin type 1 domains and absence of a predicted TM segment (Table S5).

Among cadherin-domain models, six pairs comprising one SP-only and one TM-only model had their best placements on the same contig within each of the four builds. Four pairs shared a best reference hit. Three met both conditions, giving seven distinct pairs involving 14 models. These observations are compatible with split annotations or linked paralogs. We retained each annotated model and treated possible dependence as a limitation.

### 5. Candidate transcripts differ between the scolex and vesicular wall

We examined 32 RNA-seq libraries across three studies (Figure 5D, Table S9). Of the 87 Tier 1 genes, 61 reached a mean of at least one transcript per million (TPM) in either porcine tissue. Adding the three selected culture conditions raised the count to 68, and the two egg-derived libraries added three more (Supplementary Note S3).

None of the nine anatomical libraries in PRJNA1108604 passed the initial 30% mapping requirement. We retained them under a relaxed 10% threshold (10.64–18.01% mapped, Figure 5). In the six porcine libraries, every scolex mapping rate exceeded every wall rate (means 17.24% and 14.30%, Figure S2A). The fraction of processed fragments classified as decoys was also higher in scolex (23.50–24.07%) than in wall (20.70–22.79%, Table S9a). Estimated transcript abundances nevertheless agreed closely with the original RSEM estimates from the same libraries (Spearman ρ = 0.947–0.956 across shared identifiers, Table S9g). The source study reported 95.93–96.14% alignment across different contrasts. The exact relation of those percentages to the assigned fragment counts remains unresolved (Supplementary Note S3).

The original study contrasted human subarachnoid cyst walls with each porcine tissue [13]. Here we compared the two porcine tissues directly. Mean scolex TPM exceeded mean wall TPM for 47/76 tested Tier 1 genes. With nominal pairing by replicate number, 40 had positive estimated log₂ fold changes and 17/76 (22.4%) met both criteria for a scolex increase (estimated log₂ fold change ≥1 and adjusted *P* ≤0.05), compared with 649/9,057 (7.2%) outside Tier 1 (odds ratio [OR] 3.73, exact 95% CI 2.03–6.54, Benjamini–Hochberg [BH] adjusted *P* = 7.4 × 10⁻⁵ across three curated sets). The proportion meeting both criteria was 3.12 times that outside Tier 1. Only two of the 17 pointwise 95% Wald intervals lay entirely above +1. All 17 models met the alignment criteria in every build, and four belonged to two of the shared-contig pairs.

Seven other candidates met both criteria for higher expression in the wall (Table 3, Figure S2B). Among Tier 1 genes the largest positive log₂ fold change was +3.65 (`TsM_000428500`), whereas `TsM_000855200` had the largest absolute change (−5.87), with very low wall abundance and zero estimated scolex TPM. Nine of 39 tested candidates with cadherin-related domains and eight of 37 without them met the scolex criteria (OR 1.09, two-sided Fisher *P* = 1.00). Excluding minimal architectures and models lacking an initiating methionine retained 14/62 against the original external background (OR 3.78, Table S9i).

### 6. The strength of the association depends on the comparison genes

Removing the pair term from the Salmon analysis retained 15 of the original 17 scolex calls and gave an OR of 3.37. Among 9,121 genes tested in both designs, the ORs were 3.75 and 3.38 (Table 2). With deposited RSEM estimates, the ORs were 3.02 with nominal pairing and 3.49 without. All four DESeq2 fits used the same six libraries. Across all four, 17/17 original scolex calls retained positive estimates, 15 met the adjusted *P* threshold, 13 had estimated log₂ fold changes ≥1 and 11 met both criteria. Four missed only the magnitude threshold. Their lowest log₂ fold changes across fits were 0.974–0.994. All seven wall calls met both criteria in every fit (Figure 5C, Table S9h).

A separate unpaired moderated *t* analysis changed both model and design. It retained five of the original 17 scolex calls and six of seven wall calls, adding one other scolex call. All 17 retained positive estimates and 16 retained log₂ fold changes ≥1 (Table S9e). Supplementary Note S3 examines alternative pair assignments under each method.

Differential expression was common in both directions among the 224 tested SP-only models, with 39 scolex and 41 wall increases (Table S9c). Selection for Tier 1 required SP or TM features. Among other proteins with these features, 156/1,621 met the scolex criteria, reducing the nominally paired OR to 2.71. Stratification by the three topology classes gave a common OR of 2.33 (95% CI 1.28–4.22). Including CDS length and mean normalized abundance in a logistic model further attenuated the association (paired OR 1.91, 95% CI 1.02–3.59, unpaired OR 1.59, 95% CI 0.83–3.06, Figure 5B). These exploratory estimates allow considerable uncertainty about enrichment beyond the features used for selection.

Among genes meeting the criteria in either direction, the scolex accounted for 17/24 Tier 1 calls and 649/1,306 other calls. These descriptive fractions condition on differential expression.

A different question is whether the whole set shifts in abundance. The between-tissue difference in mean log₂(TPM + 1) relative to other genes was +0.043 for all 87 candidates. Three of eight within-pair label assignments and four of 20 unrestricted balanced assignments gave differences at least this large (Table S9j). With three nominal pairs, the smallest attainable upper-tail fraction was 1/8 (0.125). Thus the excess of genes meeting the expression criteria coexisted with little evidence of a coordinated shift across the catalog.

### 7. Culture-associated expression changes in dissected tissue

In PRJNA1218421 the investigators measured pooled parenchymatous tissue after removal of the vesicle in every group, including the uncultured baseline [14]. All 21 libraries passed the 30% mapping threshold. The primary comparison at 6 h with versus without taurocholic acid (TA) yielded one increase and no decreases among 71 tested Tier 1 genes. No direct comparison at a matched time showed significant enrichment of Tier 1 after adjustment.

In a secondary comparison of TA-treated tissue at 24–48 h with baseline, 13/77 Tier 1 genes decreased (OR 2.13, BH-adjusted *P* = 0.016 across the three curated sets and 0.140 across 108 directional tests of the six evidence categories). Twelve of the 13 had higher mean TPM at the later POST stage than at 24–48 h. All 13 remained below their baseline means and five still met the decrease criteria. These descriptive changes leave the timing and extent of recovery uncertain (Table S9c, Supplementary Note S3).

### 8. Ortholog records and whole-cyst protein detection

The non-flatworm metazoan class contained 63/87 Tier 1 proteins (72.4%) and 48.3% of Tier 3. Adding the mutually exclusive class with fungal outgroup records raised these fractions to 64/87 (73.6%) and 85.6%, respectively (Figure 6A). Neither class includes genes with ortholog records confined to flatworms. Two of three Tier 1 models with ortholog records confined to *Taenia* and one without a recorded ortholog had sequence matches in *Echinococcus multilocularis* (Tables S5 and S10).

Of 3,368 published parasite identifiers [16], 3,336 matched WBPS18 models. Whole-cyst proteomics supported 21/87 Tier 1 candidates (24.1%), including 18 with at least two reported peptides. Detection was similar outside the catalog (2,313/9,550, 24.2%). Among Tier 2 linkers and sarcomeric or signaling proteins, 86/171 and 12/19 were detected, respectively (Figure 6B).

Whole-cyst proteomics supported four of seven wall calls and one of 17 scolex calls (exploratory OR 21.33, exact 95% CI 1.25–1,113, two-sided Fisher *P* = 0.0145). For these 24 models we averaged the two tissue mean TPMs with equal weight. The median was 39.27 TPM for the five detected models and 2.05 for the other 19. These RNA and protein measurements came from separate studies. The entry corresponding to `TsM_000233200` had ten reported peptides. Only this model met all five criteria in Figure 6C when the expression criterion specified a scolex increase. Four wall calls shared the other attributes.

## Discussion

The leading label changed twice. Collagen led by alignment count, where a single match could receive several labels. Fibronectin led when each interval received one label. Lectin took the lead once intergenic intervals were excluded. Counting genes widened that gap because Fibronectin contributed more exonic intervals per gene. Applying a reciprocal coverage requirement to coding sequences changed the ranking again. Comparisons of gene families therefore need to specify how labels are assigned as well as what is counted.

A Fibronectin label accompanied nearly every model with a detected FNIII domain, yet only one in ten models with that label carried the domain. Ankyrin repeats covered much of the aligned region in thousands of these matches. A local alignment can inherit the name of a multidomain reference protein [10], and FNIII domains themselves occur in distinct proteins such as tenascins and fibronectin [18]. Divergent or partial domains can also escape profile detection. These asymmetries limit what a name or domain alone can establish about function.

### What can be inferred about tissue organization?

Gomez and colleagues reported 838 predicted excretory or secretory proteins after excluding 254 with transmembrane regions [8]. They identified 17 proteins with FNIII and eight with cadherin domains. Of our 39 Tier 1 models with cadherin-related domains, 30 have predicted TM segments. Excluding these leaves nine SP-only models. The contrast between 39 and eight therefore depends strongly on the inclusion of membrane proteins. Different domain definitions prevent direct comparison of the remaining models. Within Tier 1, the proportion meeting both scolex criteria was similar with and without cadherin-related domains. The association spans several architectures.

The scolex contains neural and muscular structures, and proliferative cells occur in the adjacent neck [3,19]. The parenchymal distribution of fasciclins in *T. solium* [5] and a cadherin transcript associated with nerve cords in another cestode [20] provide precedents for internal roles. In *T. hydatigena*, protein abundances also differed between the scolex and the rest of the cyst [21]. This comparison concerns another species and a different molecular measurement. These observations make tissue organization a plausible explanation for the anatomical pattern. Bulk RNA measurements cannot distinguish greater expression in a given cell type from a higher proportion of that cell type in the dissected sample.

Recombinant TSOL18 showed adhesive activity [22], while immunolocalization studies differed in the surface signal reported for oncospheres [23,24]. Those observations concern a different life stage. An SP can direct a protein into an intracellular secretory compartment, and a membrane segment can anchor it to an internal membrane. Neither feature establishes exposure of a cysticercus protein to the host.

### Interpreting the anatomical association

The genome-wide comparison gave similar odds ratios across quantifications and DESeq2 designs. With the comparison restricted by topology and adjusted for length and abundance, the unpaired interval included one. Longer or more abundant transcripts may have greater power to pass differential expression thresholds [25]. Effective-length offsets need not remove this selection effect. Mean expression is also measured in the same libraries and may capture genuine tissue differences. The adjusted comparison therefore addresses a narrower question and cannot isolate a causal contribution of domain architecture. The exact intervals assume the gene-level contingency-table model. Correlation among genes can reduce precision [26], particularly if two cadherin models represent parts of one gene. These intervals do not quantify variation among hosts.

The anatomical and culture studies used different animals and preparations [13,14]. They cannot establish a developmental sequence. Removal of the vesicle before RNA extraction rules out direct loss of bladder-wall RNA as an explanation of the culture-associated decreases. Changes in the composition or regulation of the remaining parenchymatous tissue are plausible. Individual variability during early development [27] and selection of genes with large early decreases both complicate interpretation of later means. The direct TA contrasts gave little evidence of coordinated regulation of Tier 1.

### What whole-cyst protein detection adds

The 24.1% detection rate in Tier 1 is close to the 23.2% (187/807) reported for a predicted secretome in the original proteomic comparison (Figure S6C in [16]). Both percentages draw on the same proteome. The wall–scolex comparison rests on five detections, generally among models with higher RNA abundance in the separate tissue study. The wide interval leaves the size of the difference uncertain. Anatomical dilution, baseline abundance, protein length, turnover, solubility and peptide detectability could all contribute. Comparative studies that measure tegumental fractions against whole organisms in other cestodes illustrate the additional evidence needed for compartment assignments [28].

### Limitations

Reference labels depend on library composition, clustering and reporting limits. Missing retrieval logs preclude a record-by-record history of the archived collection. The genome search missed three prespecified concordance targets, and gene reconciliation can miss coding regions absent from the annotation. The related assemblies assess consistency across builds. They cannot support geographic comparisons, and recovery of an annotated sequence cannot establish intact gene boundaries or one-to-one orthology.

The anatomical contrast required a relaxed threshold. The consistent separation of mapping rates by tissue could reflect composition differences that normalization cannot remove. Host inflammatory cells have been observed in the spiral canal of porcine cysticerci [29]. The mapping summaries cannot quantify host material in these libraries. Agreement with another quantification of the same libraries offers no independent biological replication. The public records support dissection of both tissues but leave the precise library pairing and number of independent pigs uncertain. Neither fitting strategy resolves possible host dependence. Culture pools came from a single pig. The two egg libraries had particularly low mapping rates and contribute descriptive evidence only.

### Conclusions

Our analysis of *T. solium* shows how the architecture of a protein, the description of its reference match and the counting unit can each influence a predicted adhesome. For other multidomain protein families, reporting local matches, genomic intervals, annotated genes and domain evidence separately would make these effects visible. Genes encoding Tier 1 models met the scolex expression criteria more often than other tested genes. The association weakened after accounting for topology, length and abundance. Cellular localization and roles in attachment remain open questions.

## Materials and Methods

### Study design and reference inputs

We reanalyzed public data without collecting new human or animal specimens. We used the coordinate-matched WBPS18 PRJNA170813 genome, GFF3, proteins, CDS, mRNA and Compara records [7,9]. We restricted reconciliation to this build. GCA_001870725.1 (Mexico) shares its BioProject but differs in coordinates. For the Peruvian assemblies [30], we identify GCA_002082475.1 by accession because the locality records conflict. GCA_002221735.1 (Puno/Huancayo) shares biological material with it (Supplementary Methods).

The archived UniProtKB 2026_04 collection [31] contained 1,015,762 records. The original retrieval and clustering logs were unavailable. The Supplementary Methods reconstruct the settings from the repository, with the frozen FASTA files defining the analyzed populations. The retrieval definition combined protein names and aliases for 25 reference categories with Pfam cross-references PF00041, PF05720 and PF07675. We removed records bearing `OX=6204` before CD-HIT 4.8.1 clustering [32] at 90% identity (`-c 0.90 -n 5 -aS 0.80`) and deduplicated identical headers. The inclusive sensitivity library retained self-records before clustering and contained 535,561 representatives. We matched subject descriptions with word-boundary regular expressions allowing plurals and defined aliases. Multiple family labels could match one protein. The primary library contained 453,917 representatives with at least one recognized label.

### Search-engine comparison and alignment processing

We used NCBI BLAST+ 2.17.0+ BLASTP for proteins and BLASTX for CDS with XML output and search E value 10⁻⁵ (10⁻³ for BLASTX in the benchmark) [33,34]. The benchmark compared translated MMseqs2 and DIAMOND 2.2.9 searches [35,36] with BLASTX on a benchmark panel of 30 WBPS18 scaffolds spanning 1,883,952 bp and 400 CDS, comprising the 50 longest and 350 randomly sampled CDS. Scaffold strata included exon-rich, moderately genic and unannotated sequences. We assessed same-strand interval matching at intersection over union ≥0.5, base-pair overlap, splits, merges and family agreement.

On the same scaffolds used to guide method selection, MMseqs2 recovered 23 of the 24 BLASTX-supported genes and nine additional genes (Jaccard similarity 23/33). Interval F1 (0.681), base-pair F1 (0.815) and family HSP rank correlation (0.930) missed their respective targets of 0.85, 0.90 and 0.95. Family interval rank correlation reached 0.951. We used MMseqs2 for genomic summaries with explicit gene reconciliation and retained BLASTX for CDS (Figure S1A, Supplementary Note S1).

We required alignment length ≥50 amino acids, identity ≥30% and E value ≤10⁻¹⁰. Primary genome and CDS analyses recorded coverage without a minimum. The CDS sensitivity profile `transcriptome_strict_70` imposed ≥70% coverage of each sequence per HSP. For genome and CDS HSP summaries we suppressed lower-priority overlapping same-strand segments within each hit, ranking by decreasing bit score, increasing E value and decreasing length. Totals counted each retained HSP once across family labels. Independently, interval construction pooled all threshold-passing family HSPs by query and strand and joined overlapping or abutting spans across targets. We counted interval support before within-hit pruning. The highest bit score determined the representative, with lower E value and longer alignment breaking ties. Specific family names took precedence over generic adhesion labels, followed by the configured family order.

We intersected intervals with same-strand GFF3 gene spans using inclusive coordinates. For a unique gene overlap, we classified the interval as exonic if the larger of the merged exon and CDS overlaps reached 15 bp or the full interval length, whichever was smaller. For other unique assignments we separated zero exon overlap from subthreshold exonic overlap. Table S4 preserves the historical pooled field alongside both components. Multiple same-strand genes, opposite-strand-only overlaps, intergenic intervals and unknown sequence identifiers were recorded separately. Each gene counted once in the global union and once per supported family. We also required ≥50% interval coverage in a sensitivity analysis and summarized the number of exonic intervals per gene with exonic support.

### Protein annotation and evidence classification

We counted all threshold-passing BLASTP HSPs by protein and family without within-hit overlap pruning and independently searched all 12,356 proteins with HMMER 3.4 `hmmsearch` and Pfam-A 39.0 [37,38], without restricting Pfam searches to BLASTP hits or capping Pfam hits per query. We required independent domain E value ≤10⁻⁵ and nonnegative domain score. We ranked envelopes by increasing independent E value and decreasing score, discarding a lower-ranked envelope overlapping at least half the shorter envelope. We retained domain order and copy number. FNIII counts used PF00041. Ig counts used PF00047, PF07679, PF07686, PF08205, PF13895 and PF13927. We used a restricted set of profiles to capture selected cell adhesion and extracellular matrix architectures. The profile lists in `analysis/deconvolve_adhesome.py` define the scope of this screen.

TMbed 1.0.2 predicted signal peptides (SP), transmembrane (TM) helices and membrane β-strands [39]. Minimum runs were five residues for signal peptides and helices and three for β-strands. The eukaryotic DeepSig 1.2.5 model predicted signal peptides only [40]. We required agreement between the two SP calls and used TMbed alone for membrane segment counts. SP disagreement yielded ambiguous topology. Otherwise, SP and TM presence defined SP alone, SP with TM, TM alone or neither feature.

The rules prioritized kinase, phosphatase or sarcomeric markers in FNIII/Ig proteins. Next, a high-repeat branch (≥5 FNIII/Ig domains) preceded the general adhesion/ECM domain branch. With unambiguous SP or TM evidence and no internal stop, these branches assigned three and 84 proteins to Tier 1, respectively. A single FNIII or Ig domain could qualify, and absence of an initiating methionine alone did not veto positive topology. Expression, orthology and proteomics were excluded from classification. Supplementary Methods detail the remaining branches.

### Regression and exclusion analyses

We fitted ordinary least squares models with HC3 heteroskedasticity-consistent covariance estimates [41]. We analyzed ln(1 + count) of protein HSPs or assigned genomic intervals as a function of ln(1 + *x*) for protein length, exon count and combined FNIII/Ig count, with indicators for Tier 1 and Tier 2 sarcomeric/signaling. The common reference had both indicators zero. We report two-sided residual-degrees-of-freedom *t* tests and 95% intervals. Fits among positive genes condition on detection. Predictors share inputs with tier assignment, and HC3 does not account for dependence among homologs. We measured overlap of query spans with the union of retained ankyrin domain envelopes.

We separately excluded sarcomeric/signaling proteins, proteins with at least five repeats, and proteins above the 99th or 95th length percentiles. Gene-mapped Fibronectin intervals required a primary Fibronectin label and a corresponding protein model. We measured proportional losses relative to the full cohort and used 500 gene-level bootstrap resamples with replacement (seed 42) for percentile 95% CIs on HSP loss. The same resamples were used across exclusions.

### Assembly quality and spliced protein alignments

We identified mitochondrial sequences from FASTA header terms and accession identifiers. We calculated nuclear span and N50 from retained FASTA record lengths, without breaking scaffold records at gaps. For each build, we mapped WBPS18 proteins with miniprot 0.18-r281 [42] (settings `--gff --outn=5 --outs=0.7`) and classified distinct nuclear alignments. Complete alignments required ≥85% protein coverage, ≥70% identity and no reported frameshift or stop. Multiple qualifying placements were counted as potential multicopy mappings and included in complete percentages. We scored disrupted full-span alignments separately. Complementary fragments on different sequences required ≥70% identity, overlap below 25% of the shorter span and a combined coverage gain of at least 15 percentage points. We used a 500-bp edge margin for boundary truncation. Fragmentation combined boundary truncations and multisequence splits. Internal partial matches were separate. We repeated the summaries for the whole proteome, the union of Tiers 1 and 2 with ambiguous models, and Tier 1 alone. As a post hoc check for potentially related annotations, we compared all SP-only and TM-only cadherin-domain models in pairs, recording shared best contigs across all four assemblies and identical best protein hit identifiers separately.

### RNA sequencing and within-study tests

We used the run assignments in `data/rnaseq_manifest.json` [13–15]. Salmon 1.10.3 indexed WBPS18 CDS targets with the matched genome as decoys (*k* = 31) [43,44]. The input `CDS_transcripts.fa` contained all 12,356 model identifiers. Salmon collapsed eight identical CDS pairs, leaving 12,348 quantified gene identifiers. The eight models without separate estimates comprised seven outside the catalog and one in Tier 3 (Supplementary Note S2). Paired-end quantification used automatic library detection, mapping validation, sequence-bias and GC-bias correction. We aggregated TPM, estimated counts and abundance-weighted effective lengths by normalized WBPS18 gene identifier. For the RNA attribute in Figure 6 we required a mean of at least one transcript per million (TPM) in scolex, vesicular wall, uncultured tissue, TA-treated tissue at 24–48 h or TA-treated POST tissue (the late group labeled 120 h in the paper, with a broader interval in the GEO protocol). We examined the contribution of egg libraries separately.

We defined mapping rate as the fraction of processed fragments assigned to CDS targets. The initial minimum was 30%. We relaxed it to 10% to retain the anatomical study, with no externally validated cutoff implied. We assigned nominal pairs by matching numeric suffixes and also analyzed the six libraries without pairing. We compared these estimates to the deposited RSEM gene files from [GSE266860](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266860). We analyzed human versus porcine walls separately. The culture study used three pools of four cysts per group from one pig, each with equal RNA contributions following removal of the vesicle. The primary treatment contrast compared TA exposure at 6 h. Each of two egg-derived libraries represented two eggs from an aliquot of the same stool specimen [15]. We used them descriptively. No model pooled BioProjects.

DESeq2 1.50.2 in R 4.5.3 [45] used rounded estimated counts, a minimum total count of ten and effective-length normalization factors scaled by library size. We fitted `~ pair_id + condition` or `~ condition`, sharing dispersion estimates across the seven groups for culture. The four anatomical refits (Salmon and RSEM, each with and without nominal pairing) used default size factors and standard dispersion estimation. Historical logs leave the fit choices for culture and the human–porcine wall contrast unresolved (Supplementary Methods). Wald tests against zero were followed by BH adjustment [46]. Calls required adjusted *P* ≤0.05 and observed absolute log₂ fold change ≥1. This filter does not test whether the true change exceeds twofold. Genes lacking an adjusted probability were excluded from the tested universe.

One-sided Fisher tests compared each set against its tested complement. The primary BH adjustment covered three curated sets per contrast and direction (Tier 1, Tier 1 plus linkers, and proteins with reference family matches). We also adjusted separately across the six evidence categories and, in culture, jointly across the 108 directional category tests. Sample ORs have conditional exact intervals unless otherwise indicated. We explored topology strata using the Mantel–Haenszel estimator and added length and abundance in logistic regression. We also compared continuous expression scores under whole-library label reassignments. These post hoc comparisons are exploratory (Supplementary Note S3).

### Observed orthology and cyst protein support

We grouped species in the WBPS18 Compara export by taxonomic scope and assigned each gene the broadest observed class, prioritizing fungal outgroup, non-flatworm metazoan, non-cestode flatworm, other cestode and *Taenia* records in that order. We distinguished unclassified species from missing ortholog records. We made no inference of gene-family gain or loss.

We matched the parasite identifiers in Navarrete-Perea et al. S2 Data [16] to WBPS18 models. The material comprised supernatants of whole-cyst homogenates in urea and HEPES. The source study used a 2015 GeneDB reference and parsimonious protein inference. We retained the reported peptide counts without assigning spectra or establishing peptide uniqueness in WBPS18. For each detection definition (any or ≥2 peptides), one-sided Fisher tests compared each category with proteins outside the catalog, followed by BH adjustment across categories. We used an exploratory two-sided Fisher test for the comparison between wall- and scolex-enriched candidates.

### Visualization

We generated figures from the analysis tables using Matplotlib [47] at a width of 170 mm, with 8-point labels and 12-point panel letters. We provide PDF figures with vector text and 300 dpi PNGs. The figure manifest lists each input and output with its checksum.

## Data and Code Availability

The coordinate-matched reference is [WormBase ParaSite WBPS18, PRJNA170813](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS18/species/taenia_solium/PRJNA170813/). GenBank assemblies are [GCA_001870725.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001870725.1/), [GCA_002082475.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002082475.1/) and [GCA_002221735.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002221735.1/). Reference annotations used [UniProtKB](https://www.uniprot.org/) release 2026_04 and [Pfam](https://www.ebi.ac.uk/interpro/entry/pfam/) 39.0. RNA-seq runs are under [PRJNA1108604](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1108604), [PRJNA1218421](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1218421) and [PRJNA733169](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA733169). Cyst proteomics is available as [PXD005270](https://www.ebi.ac.uk/pride/archive/projects/PXD005270) and [S2 Data](https://doi.org/10.1371/journal.pntd.0005962.s009).

The [project repository](https://github.com/alenben10/taenia-solium-adhesome) contains the analysis code. Tables S1–S10 accompany this article as a workbook and CSV files. The local reporting package (1.0.0-rc.3) includes the code, derived-data archive and checksums for rebuilding the tables and figures. A permanent deposit and DOI are pending. The archive excludes the large original sequence collections. Their checksums verify existing copies but cannot reconstruct them or the missing retrieval logs.

### Reproducibility and scope

The archived inputs reproduce the reporting stage. The sample-level design checks start from estimated counts and effective lengths. Repeating these steps does not reprocess the raw reads. The tissue comparison uses [GEO series GSE266860](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266860) and the culture comparison uses [GEO series GSE288552](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288552). Supplementary Note S3 identifies the data and assumptions behind each denominator. Figure and table manifests provide file checksums.

## Declarations

**Study material.** This secondary analysis used public records. No new human or animal samples were collected for this analysis. The source studies describe their respective sampling procedures [13–16].

**Author contributions.** [To be confirmed by the authors.]

**Funding.** [Funding sources, award numbers and funder roles to be confirmed.]

**Competing interests.** [Declarations to be confirmed by all authors.]

## Main Tables

### Table 1. Parallel summaries of genome, coding sequence and protein analyses

| Analysis | Counting unit | Count | Interpretation |
|-----------------------|------------------------|-------------:|---------------------------------------|
| Non-self reference | Cluster representatives | 535,431 | Species excluded before clustering |
| WBPS18 genome | Raw family HSPs | 217,554 | Includes multiple targets per query region |
| WBPS18 genome | Overlap-pruned HSPs | 67,805 | After alignment thresholds and within-hit pruning |
| WBPS18 genome | Strand-specific intervals | 4,705 | 67,912 supporting HSPs before overlap pruning |
| WBPS18 GFF3 | Exonic intervals | 4,258 | 90.5% of intervals |
| WBPS18 GFF3 | Distinct genes | 2,056 | 2,049 supported by exonic intervals |
| Predicted CDS | Overlap-pruned HSPs | 66,898 | 88,423 supporting HSPs across 2,910 intervals |
| CDS, ≥70% reciprocal coverage | Overlap-pruned HSPs | 4,851 | 4,867 supporting HSPs across 404 intervals |
| WBPS18 proteome | Protein models | 12,356 | One model per catalog gene |
| BLASTP family screen | Proteins with family labels | 2,762 | 115,154 family-associated HSPs |
| Domain screen | Additional proteins | 44 | Five in Tier 1 |
| Combined catalog | Models in either screen | 2,806 | Union of both screens |
| Tier 1 | Adhesion-related domains with SP or TM | 87 | 26 SP alone, 28 SP plus TM, 33 TM alone |
| Tier 2 | Putative linkers | 171 | 109 plaque/cytoskeletal and 62 adhesion/ECM models without predicted SP or TM |
| Tier 2 | Sarcomeric/signaling | 19 | FNIII/Ig architectures |
| Ambiguous | Unresolved or incomplete | 134 | Kept separate from assigned tiers |
| Tier 3 | Sequence similarity alone | 2,395 | 85.4% of the combined catalog |
| Outside catalog | Other proteins | 9,550 | Proteomic comparison group |

Genome, CDS and protein searches ran in parallel. The interval summaries pool all qualifying HSPs across targets before within-hit pruning. Only the five catalog categories sum to 2,806. SP denotes a predicted signal peptide and TM a predicted transmembrane segment. HSP denotes a high-scoring segment pair.

### Table 2. Sensitivity of Tier 1 enrichment among genes with higher scolex expression

**A. Quantification and design**

| Quantification | Analysis | Tier 1 up | Other genes up | OR (95% CI) |
|---|---|---:|---:|---:|
| Salmon | DESeq2, paired | 17/76 | 649/9,057 | 3.73 (2.03–6.54) |
| Salmon | DESeq2, unpaired | 15/77 | 619/9,236 | 3.37 (1.77–6.03) |
| Salmon | Moderated *t*, unpaired | 6/78 | 328/9,821 | 2.41 (0.85–5.57) |
| RSEM | DESeq2, paired | 14/73 | 628/8,615 | 3.02 (1.55–5.51) |
| RSEM | DESeq2, unpaired | 15/75 | 600/8,977 | 3.49 (1.83–6.27) |

All rows use the same six tissue libraries. Paired fits assume that N1–N3 correspond to V1–V3 by suffix. RSEM denotes deposited estimates. Up denotes higher expression in the scolex with BH-adjusted *P* ≤0.05 and an estimated log₂ fold change ≥1. Denominators include only genes with adjusted probabilities. ORs compare the odds of meeting both criteria inside and outside Tier 1. Exact 95% intervals are conditional on gene-table margins and assume independent gene observations.

The first two rows differ only in design. The moderated test also changes the transformation, variance estimation and treatment of effective length. It retained five of the original 17 scolex calls and added one. Unpaired DESeq2 with RSEM estimates identified 15/75 candidates, retaining 13 of the original 17 and adding two outside Figure 5C (`TsM_001017800` and `TsM_001086300`, Tables S5 and S9e). Table S9e also compares designs on a common set of genes.

**B. Choice of comparison genes and covariates**

| Comparison | Analysis | Paired *n* | Paired OR (95% CI) | Unpaired OR (95% CI) |
|---|---|---:|---:|---:|
| All genes | Fisher | 9,133 | 3.73 (2.03–6.54) | 3.37 (1.77–6.03) |
| SP or TM | Fisher | 1,697 | 2.71 (1.44–4.84) | 2.65 (1.36–4.86) |
| SP or TM | Stratified by topology | 1,697 | 2.33 (1.28–4.22) | 2.21 (1.18–4.13) |
| SP or TM | Topology, length and abundance | 1,697 | 1.91 (1.02–3.59) | 1.59 (0.83–3.06) |

Panel B uses Salmon and DESeq2 throughout. The first row repeats the two design estimates from panel A. The unpaired analysis included 9,313 genes overall and 1,725 with predicted SP or TM features. Fisher comparisons report sample ORs and conditional exact intervals. The next two methods give a common Mantel–Haenszel OR with an asymptotic interval and a logistic regression OR with a Wald interval, respectively.

These comparisons ask whether membership in Tier 1 is associated with meeting both expression criteria among genes with similar properties. Length is the annotated CDS length and abundance is the mean normalized count across all six samples. The final unpaired interval includes one. Tables S9f and S9i give all estimates and nominal probabilities.

### Table 3. Tier 1 genes with higher expression in the scolex or vesicular wall

| WBPS18 gene | Domain summary | Scolex | Wall | log₂ FC | 95% CI | BH *P* | Unpaired |
|---|---|---:|---:|---:|---:|---:|:---:|
| TsM_000428500 | ADAMTS / TSP1 | 15.96 | 1.44 | +3.65 | 3.08 to 4.21 | 8.22 × 10⁻³³ | Yes |
| TsM_000489300 | fn3 | 1.25 | 0.27 | +2.72 | 1.32 to 4.12 | 0.002 | Yes |
| TsM_000804700 | Cadherin(2) | 1.66 | 0.43 | +2.32 | 0.62 to 4.01 | 0.039 | No |
| TsM_000659500 | fn3 | 2.43 | 0.77 | +1.72 | 0.45 to 2.98 | 0.040 | Yes |
| TsM_000086800 | Cadherin_2-Cadherin(3) | 3.22 | 0.96 | +1.62 | 0.99 to 2.26 | 1.47 × 10⁻⁵ | Yes |
| TsM_000940600 | LRR_8(2)-I-set | 2.23 | 0.69 | +1.55 | 0.59 to 2.51 | 0.012 | Yes |
| TsM_000174200 | Ig_3-ZU5-UPA | 2.64 | 0.92 | +1.40 | 0.74 to 2.06 | 5.12 × 10⁻⁴ | Yes |
| TsM_001161800 | Cadherin(2) | 4.65 | 1.76 | +1.35 | 0.72 to 1.98 | 4.14 × 10⁻⁴ | Yes |
| TsM_000590600 | fn3-Ig_ANOS1 | 1.11 | 0.35 | +1.34 | 0.41 to 2.26 | 0.027 | Yes |
| TsM_000233200 | I-set-Ig_3(3) | 57.18 | 21.37 | +1.30 | 0.83 to 1.77 | 2.69 × 10⁻⁶ | Yes |
| TsM_000109100 | Cadherin(2) | 1.59 | 0.65 | +1.21 | 0.39 to 2.03 | 0.023 | Yes |
| TsM_000894200 | Cadherin(2) | 2.88 | 1.21 | +1.17 | 0.45 to 1.89 | 0.011 | Yes |
| TsM_000895600 | Cadherin(2) | 4.97 | 2.09 | +1.15 | 0.56 to 1.74 | 0.002 | Yes |
| TsM_000059700 | Cadherin(6) | 7.70 | 3.06 | +1.13 | 0.63 to 1.64 | 2.28 × 10⁻⁴ | Yes |
| TsM_000700900 | Cadherin_2-Cadherin(4) | 6.73 | 2.78 | +1.10 | 0.52 to 1.67 | 0.002 | Yes |
| TsM_001015300 | Cadherin(3) | 4.18 | 1.74 | +1.02 | 0.34 to 1.70 | 0.021 | Yes |
| TsM_000464700 | fn3 | 3.52 | 1.51 | +1.01 | 0.40 to 1.63 | 0.010 | No |
| TsM_000067600 | Cadherin(4) | 2.64 | 4.87 | −1.12 | −1.67 to −0.57 | 8.73 × 10⁻⁴ | Yes |
| TsM_001015200 | Laminin G / EGF | 30.21 | 56.10 | −1.13 | −1.61 to −0.65 | 9.06 × 10⁻⁵ | Yes |
| TsM_000148100 | fn3 | 1.08 | 2.16 | −1.24 | −1.96 to −0.52 | 0.007 | Yes |
| TsM_000157100 | Lectin_leg-like | 23.19 | 47.58 | −1.24 | −1.87 to −0.62 | 0.001 | Yes |
| TsM_000061600 | IGFBP-I-set | 29.21 | 78.50 | −1.67 | −2.25 to −1.10 | 5.86 × 10⁻⁷ | Yes |
| TsM_000276300 | Cadherin_2-Cadherin(3) | 1.83 | 7.36 | −2.15 | −2.76 to −1.55 | 2.68 × 10⁻¹⁰ | Yes |
| TsM_000855200 | fn3(2) | 0.00 | 0.15 | −5.87 | −9.25 to −2.49 | 0.006 | Yes |

Scolex and wall columns give mean TPM in three libraries per tissue. Rows follow decreasing log₂ fold change (FC) in the nominally paired Salmon/DESeq2 analysis. Positive estimates favor the scolex (17 genes) and negative estimates favor the wall (seven genes). The intervals are pointwise Wald intervals. BH-adjusted probabilities test a zero change. The final column indicates whether unpaired DESeq2 retained both thresholds in the same direction.

Domain names summarize detected Pfam architectures. Parentheses indicate repeat counts. The two longest architectures are abbreviated. Tables S5 and S9h provide full architectures, model flags and estimates across analyses. Nine of the 17 scolex increases involve proteins with cadherin-related domains.

## Figure Legends

### [Figure 1. Counting units, annotation overlap and alignment coverage change family rankings](../figures/Fig1_genomic_reconciliation_and_cross_assembly.png)

**A. Genomic search.** The WBPS18 non-self search summarizes high-scoring segment pairs (HSPs) after within-hit pruning. A separate count pools HSPs before pruning to define intervals. Gene counts include all unique assignments. **B. Leading labels.** Highlighting indicates the largest count across all 25 categories for each row. HSP labels can overlap. Intervals have a single primary label. Lectin overtakes Fibronectin on exclusion of intergenic intervals. Each gene counts once per supported label. **C. Parallel coding-sequence search.** Lines connect the same reference label across two BLASTX coverage criteria. The ten leading labels without a coverage minimum are reordered within this subset after requiring at least 70% coverage of both query and subject. Numbers count intervals. PH denotes pleckstrin homology. **D. Assembly comparison.** The line summarizes the relationship between nuclear span and genomic interval count across four partially dependent assemblies. Density uses nuclear megabases. The fit is descriptive. Interval counts and nuclear spans come from Tables S3 and S8, respectively. Table S4 gives the gene assignments in A and B.

### [Figure 2. Protein classification, cadherin labels and predicted topology](../figures/Fig2_proteome_deconvolution_architecture.png)

**A. WBPS18 proteome.** The six mutually exclusive categories comprise 2,806 proteins in the candidate catalog and 9,550 outside it. **B. Cadherin evidence.** Each bar counts the Tier 1 proteins with the exact combination of BLASTP reference labels and Pfam domains indicated below. Filled circles denote presence and open circles absence. Of 39 proteins carrying both labels, 37 also had a detectable cadherin-related domain (PF00028, PF08266 or PF16184). **C. Domain architectures.** Each tile represents one protein. Nine arrangements of retained domains occur in at least three proteins each. Numbers in parentheses after domain names indicate copy counts. The last row pools 41 proteins with 36 less frequent arrangements. Signal peptide and transmembrane (TM) predictions alone cannot establish surface exposure (Tables S5–S6).

### [Figure 3. Associations of protein architecture and reference labels with alignment counts](../figures/Fig3_fniii_length_repeat_inflation.png)

**A. Regression coefficients.** Whiskers show HC3-robust 95% confidence intervals. The models include proteins with Fibronectin-labeled BLASTP HSPs (left) or WBPS18 protein models with assigned genomic intervals (right). Outcomes and continuous predictors use ln(1 + *x*). Both tier indicators share the reference group with neither indicator present. Each *R*² describes the entire model. **B. Exclusion analysis.** Each row omits one group from the full proteome. Whiskers show 95% intervals from 500 gene-level bootstrap replicates for HSP loss. The right panel includes 587 of the 594 Fibronectin-labeled intervals assigned to genes (Figure 1B). Seven mapped to two genes without a translated model. **C. Length and interval count.** The plot includes all 12,356 protein models (Spearman ρ = 0.220). Restricting the analysis to 2,036 models with assigned intervals gives ρ = 0.372. Axes use logarithmic length and ln(1 + interval count). Points can overlap. **D. Query composition.** The first two groups can overlap and use all 11,006 labeled HSPs as the denominator. Seven long ankyrin-repeat queries contributed 3,716 of the 4,795 HSPs removed by excluding the longest 5% of proteins (Table S7). **E. Label and domain overlap.** The same 60 models have both a Fibronectin label and a detectable FNIII domain. Each bar uses the indicated set of protein models as its denominator.

### [Figure 4. Nuclear assembly contiguity and recovery of WBPS18 protein models](../figures/Fig4_cross_assembly_miniprot_completeness.png)

**A. Contiguity.** Sequence N50 excludes mitochondrial sequences. **B. Alignment classes.** From top to bottom within each assembly, points show the whole proteome, the audit cohort comprising Tiers 1–2 and ambiguous models, and Tier 1 alone. Completeness combines single and multiple complete placements. Fragmentation combines sequence-edge truncations and splits across sequences. **C. Tier 1 recovery.** All 87 models matched every assembly. Completeness is relative to the annotated protein sequence. The upper table groups proteins by the number of assemblies with a complete alignment (≥85% coverage, ≥70% identity and no reported frameshift or stop). The lower table lists the 12 with fewer than four. For example, `TsM_000061600` had three complete alignments and a partial match in Puno/Huancayo. It met both criteria for higher RNA abundance in the wall. RNA calls come from a separate, nominally paired comparison. “No call” identifies 52 tested genes that did not meet both expression criteria. “No result” identifies 11 genes without an adjusted *P* value, nine because of low counts and two after filtering (Tables S5 and S8).

### [Figure 5. Anatomical expression differences and sensitivity of Tier 1 enrichment](../figures/Fig5_within_study_rnaseq_expression.png)

**A. Scolex versus vesicular wall.** The nominally paired DESeq2 analysis tested 9,133 genes under the relaxed 10% mapping criterion. Dashed lines mark an absolute observed log₂ fold change of 1 and a Benjamini–Hochberg (BH) adjusted *P* of 0.05. Colors identify Tier 1 calls in each direction. **B. Enrichment.** Points show the odds ratio for a scolex increase in Tier 1 versus other tested genes on a logarithmic scale. Whiskers show 95% intervals. The first two rows show conditional exact intervals before and after restriction to models with a signal peptide or transmembrane segment. Within this subset the last two rows stratify by topology (Mantel–Haenszel) or adjust for topology, coding-sequence length and mean normalized count (logistic regression). **C. Sensitivity of individual calls.** Rows show only the 17 scolex and seven wall calls from the nominally paired Salmon analysis, ordered by log₂ fold change with 95% Wald intervals. Filled circles mark calls meeting both criteria in the same direction. P denotes nominal pairing and U denotes an unpaired model. Salmon and RSEM columns use DESeq2 on the same libraries. The last column uses a separate moderated *t* procedure. **D. Mapping.** Each dot represents one library. Human subarachnoid cyst walls are separate from the two porcine tissues. Dashed lines mark the relaxed 10% and strict 30% thresholds. TA+ and TA− indicate culture with and without taurocholic acid. POST denotes the late culture group. Each descriptive egg library used two eggs (Table S9 and Figure S2).

### [Figure 6. Recorded ortholog scope and whole-cyst protein detection](../figures/Fig6_orthology_and_cyst_proteomics.png)

**A. Ortholog scope.** Bars combine two mutually exclusive classes in WBPS18 Compara. “Fungal outgroup” identifies models with fungal ortholog records. The non-flatworm metazoan class excludes these models. Flatworm-only records are excluded from these sums. **B. Whole-cyst proteomics.** Filled circles and labels show any detection by identifier matching. Open squares require at least two reported peptides. The rows follow panel A. **C. Concurrent attributes.** Bars count models with each combination of attributes. The gray row marks the Tier 1 inclusion rule. RNA detection requires mean TPM ≥1 in at least one of five groups (scolex, vesicular wall, uncultured tissue or either later TA+ group). This gives 68/87 candidates, compared with 70/87 across all ten non-egg groups. Orthology includes either broad class. Only `TsM_000233200` had all five attributes when higher RNA in the scolex was required. These attributes share information, and whole-cyst protein detection cannot establish tissue-specific localization (Tables S5 and S10).

## References

1. García HH, Gonzalez AE, Evans CAW, Gilman RH, Cysticercosis Working Group in Peru. [*Taenia solium* cysticercosis](https://doi.org/10.1016/S0140-6736%2803%2914117-7). Lancet. 2003;362:547–556.
2. Merchant MT, Aguilar L, Avila G, Robert L, Flisser A, Willms K. [*Taenia solium*: description of the intestinal implantation sites in experimental hamster infections](https://doi.org/10.2307/3284569). J Parasitol. 1998;84:681–685.
3. Vasantha S, Kumar BV, Roopashree SD, Das S, Shankar SK. [Neuroanatomy of Cysticercus cellulosae (Cestoda) as revealed by acetylcholinesterase and nonspecific esterase histochemistry](https://doi.org/10.1007/bf00936456). Parasitol Res. 1992;78:581–586.
4. Verastegui M, Gilman RH, Arana Y, Barber D, Velásquez J, Farfán M, et al. [*Taenia solium* oncosphere adhesion to intestinal epithelial and Chinese hamster ovary cells in vitro](https://doi.org/10.1128/IAI.01175-06). Infect Immun. 2007;75:5158–5166.
5. Ahn CS, Kim JG, Bae YA, Kim SH, Shin JH, Yang Y, et al. [Fasciclin-calcareous corpuscle binary complex mediated protein-protein interactions in *Taenia solium* metacestode](https://doi.org/10.1186/s13071-017-2359-2). Parasit Vectors. 2017;10:438.
6. Almeida CR, Stoco PH, Wagner G, Sincero TC, Rotava G, Bayer-Santos E, et al. [Transcriptome analysis of *Taenia solium* cysticerci using Open Reading Frame ESTs (ORESTES)](https://doi.org/10.1186/1756-3305-2-35). Parasit Vectors. 2009;2:35.
7. Tsai IJ, Zarowiecki M, Holroyd N, Garciarrubio A, Sanchez-Flores A, Brooks K, et al. [The genomes of four tapeworm species reveal adaptations to parasitism](https://doi.org/10.1038/nature12031). Nature. 2013;496:57–63.
8. Gomez S, Adalid-Peralta L, Palafox-Fonseca H, Cantu-Robles VA, Soberón X, Sciutto E, et al. [Genome analysis of Excretory/Secretory proteins in *Taenia solium* reveals their Abundance of Antigenic Regions (AAR)](https://doi.org/10.1038/srep09683). Sci Rep. 2015;5:9683.
9. Howe KL, Bolt BJ, Shafie M, Kersey P, Berriman M. [WormBase ParaSite – a comprehensive resource for helminth genomics](https://doi.org/10.1016/j.molbiopara.2016.11.005). Mol Biochem Parasitol. 2017;215:2–10.
10. Hegyi H, Gerstein M. [Annotation transfer for genomics: measuring functional divergence in multi-domain proteins](https://doi.org/10.1101/gr.183801). Genome Res. 2001;11:1632–1640.
11. Zaidel-Bar R, Itzkovitz S, Ma’ayan A, Iyengar R, Geiger B. [Functional atlas of the integrin adhesome](https://doi.org/10.1038/ncb0807-858). Nat Cell Biol. 2007;9:858–867.
12. Horton ER, Byron A, Askari JA, Ng DHJ, Millon-Frémillon A, Robertson J, et al. [Definition of a consensus integrin adhesome and its dynamics during adhesion complex assembly and disassembly](https://doi.org/10.1038/ncb3257). Nat Cell Biol. 2015;17:1577–1587.
13. Orrego MA, Szczesniak MW, Vasquez CM, Verastegui MR, Bustos JA, Garcia HH, et al. [Transcriptomic analysis of subarachnoid cysts of *Taenia solium* reveals mechanisms for uncontrolled proliferation and adaptations to the microenvironment](https://doi.org/10.1038/s41598-024-61973-9). Sci Rep. 2024;14:11833.
14. Castaneda-Carpio D, Gutierrez-Loli R, Maravi-Jaime J, Del Aguila SW, Villar-Davila V, Moyano LM, et al. [Transcriptome of *Taenia solium* during in vitro cyst activation and initial growth into the tapeworm stage](https://doi.org/10.1038/s41597-025-05141-2). Sci Data. 2025;12:808.
15. Sadlowski H, Schmidt V, Hiss J, Kuehn JA, Schneider CG, Zulu G, et al. [Diagnosis of *Taenia solium* infections based on “mail order” RNA-sequencing of single tapeworm egg isolates from stool samples](https://doi.org/10.1371/journal.pntd.0009787). PLoS Negl Trop Dis. 2021;15:e0009787.
16. Navarrete-Perea J, Isasa M, Paulo JA, Corral-Corral R, Flores-Bautista J, Hernández-Téllez B, et al. [Quantitative multiplexed proteomics of *Taenia solium* cysts obtained from the skeletal muscle and central nervous system of pigs](https://doi.org/10.1371/journal.pntd.0005962). PLoS Negl Trop Dis. 2017;11:e0005962.
17. Appenzeller C, Andersson H, Kappeler F, Hauri HP. [The lectin ERGIC-53 is a cargo transport receptor for glycoproteins](https://doi.org/10.1038/14020). Nat Cell Biol. 1999;1:330–334.
18. Adams JC, Chiquet-Ehrismann R, Tucker RP. [The evolution of tenascins and fibronectin](https://doi.org/10.4161/19336918.2014.970030). Cell Adh Migr. 2015;9:22–33.
19. Orrego MA, Verastegui MR, Vasquez CM, Koziol U, Laclette JP, Garcia HH, et al. [Identification and culture of proliferative cells in abnormal *Taenia solium* larvae: Role in the development of racemose neurocysticercosis](https://doi.org/10.1371/journal.pntd.0009303). PLoS Negl Trop Dis. 2021;15:e0009303.
20. Rozario T, Quinn EB, Wang J, Davis RE, Newmark PA. [Region-specific regulation of stem cell-driven regeneration in tapeworms](https://doi.org/10.7554/elife.48958). Elife. 2019;8:e48958.
21. Cai M, Li Y, He G, Guo X, Zhang S, Yan L, et al. [Comparative proteomic analysis of different parts of *Taenia hydatigena*](https://doi.org/10.3389/fvets.2021.626579). Front Vet Sci. 2021;8:626579.
22. Parkhouse RM, Bonay P, González LM, Ferrer E, Gárate T, Aguilar CM, et al. [TSOL18/HP6-Tsol, an immunogenic *Taenia solium* oncospheral adhesion protein and potential protective antigen](https://doi.org/10.1007/s00436-007-0853-8). Parasitol Res. 2008;102:921–926.
23. Jabbar A, Verástegui M, Lackenby JA, Walduck AK, Gauci CG, Gilman RH, et al. [Variation in the cellular localization of host-protective oncospheral antigens in Taenia saginata and *Taenia solium*](https://doi.org/10.1111/j.1365-3024.2010.01230.x). Parasite Immunol. 2010;32:684–695.
24. Martinez-Ocaña J, Romero-Valdovinos M, de Kaminsky RG, Maravilla P, Flisser A. [Immunolocalization of TSOL18 and TSOL45-1A, the successful protective peptides against porcine cysticercosis, in *Taenia solium* oncospheres](https://doi.org/10.1186/1756-3305-4-3). Parasit Vectors. 2011;4:3.
25. Young MD, Wakefield MJ, Smyth GK, Oshlack A. [Gene ontology analysis for RNA-seq: accounting for selection bias](https://doi.org/10.1186/gb-2010-11-2-r14). Genome Biol. 2010;11:R14.
26. Wu D, Smyth GK. [Camera: a competitive gene set test accounting for inter-gene correlation](https://doi.org/10.1093/nar/gks461). Nucleic Acids Res. 2012;40:e133.
27. Maravi J, Castaneda-Carpio D, Gutierrez-Loli R, Del Aguila SW, Villar-Davila V, Blume-La-Torre J, et al. [Validation of reference genes for RT-qPCR relative expression analysis during cyst-to-early adult development of *Taenia solium*](https://doi.org/10.1371/journal.pntd.0013893). PLoS Negl Trop Dis. 2026;20:e0013893.
28. Guarnaschelli I, Lima A, Velazco R, Bergmann M, Preza M, Calvelo J, et al. [Comparative proteomics reveals a conserved core of tegumental proteins in parasitic flatworms](https://doi.org/10.1016/j.ijpara.2026.104963). Int J Parasitol. 2026;56:104963.
29. de la Torre P, Merchant MT, Willms K, Laclette JP. [Host cells in the spiral canal of *Taenia solium* (Cestoda) cysticerci](https://doi.org/10.2307/3284551). J Parasitol. 1998;84:167–171.
30. Pajuelo MJ, Eguiluz M, Dahlstrom E, Requena D, Guzmán F, Ramirez M, et al. [Identification and Characterization of Microsatellite Markers Derived from the Whole Genome Analysis of *Taenia solium*](https://doi.org/10.1371/journal.pntd.0004316). PLoS Negl Trop Dis. 2015;9:e0004316.
31. The UniProt Consortium. [UniProt: the Universal Protein Knowledgebase in 2025](https://doi.org/10.1093/nar/gkae1010). Nucleic Acids Res. 2025;53:D609–D617.
32. Fu L, Niu B, Zhu Z, Wu S, Li W. [CD-HIT: accelerated for clustering the next-generation sequencing data](https://doi.org/10.1093/bioinformatics/bts565). Bioinformatics. 2012;28:3150–3152.
33. Altschul SF, Madden TL, Schäffer AA, Zhang J, Zhang Z, Miller W, et al. [Gapped BLAST and PSI-BLAST: a new generation of protein database search programs](https://doi.org/10.1093/nar/25.17.3389). Nucleic Acids Res. 1997;25:3389–3402.
34. Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, et al. [BLAST+: architecture and applications](https://doi.org/10.1186/1471-2105-10-421). BMC Bioinformatics. 2009;10:421.
35. Steinegger M, Söding J. [MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets](https://doi.org/10.1038/nbt.3988). Nat Biotechnol. 2017;35:1026–1028.
36. Buchfink B, Reuter K, Drost HG. [Sensitive protein alignments at tree-of-life scale using DIAMOND](https://doi.org/10.1038/s41592-021-01101-x). Nat Methods. 2021;18:366–368.
37. Eddy SR. [Accelerated profile HMM searches](https://doi.org/10.1371/journal.pcbi.1002195). PLoS Comput Biol. 2011;7:e1002195.
38. Mistry J, Chuguransky S, Williams L, Qureshi M, Salazar GA, Sonnhammer ELL, et al. [Pfam: the protein families database in 2021](https://doi.org/10.1093/nar/gkaa913). Nucleic Acids Res. 2021;49:D412–D419.
39. Bernhofer M, Rost B. [TMbed: transmembrane proteins predicted through language model embeddings](https://doi.org/10.1186/s12859-022-04873-x). BMC Bioinformatics. 2022;23:326.
40. Savojardo C, Martelli PL, Fariselli P, Casadio R. [DeepSig: deep learning improves signal peptide detection in proteins](https://doi.org/10.1093/bioinformatics/btx818). Bioinformatics. 2018;34:1690–1696.
41. MacKinnon JG, White H. [Some heteroskedasticity-consistent covariance matrix estimators with improved finite sample properties](https://doi.org/10.1016/0304-4076%2885%2990158-7). J Econom. 1985;29:305–325.
42. Li H. [Protein-to-genome alignment with miniprot](https://doi.org/10.1093/bioinformatics/btad014). Bioinformatics. 2023;39:btad014.
43. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. [Salmon provides fast and bias-aware quantification of transcript expression](https://doi.org/10.1038/nmeth.4197). Nat Methods. 2017;14:417–419.
44. Srivastava A, Malik L, Sarkar H, Zakeri M, Almodaresi F, Soneson C, et al. [Alignment and mapping methodology influence transcript abundance estimation](https://doi.org/10.1186/s13059-020-02151-8). Genome Biol. 2020;21:239.
45. Love MI, Huber W, Anders S. [Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8). Genome Biol. 2014;15:550.
46. Benjamini Y, Hochberg Y. [Controlling the false discovery rate: a practical and powerful approach to multiple testing](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x). J R Stat Soc Series B. 1995;57:289–300.
47. Hunter JD. [Matplotlib: a 2D graphics environment](https://doi.org/10.1109/MCSE.2007.55). Comput Sci Eng. 2007;9:90–95.
