# Carrot heat-stress RNA-seq

RNA-seq workflow used to analyse the leaf response of two carrot genotypes, **PRESTO** and **ROBILA**, under non-heated and high-temperature conditions.

This repository contains only the scripts and the metadata subset required for the transcriptomic analysis. Raw FASTQ files, reference files, large intermediate files and local computing-environment settings are not included.

## Experimental design

The analysis uses 24 RNA-seq libraries:

| Genotype | Condition | Code | Replicates |
|---|---|---|---:|
| ROBILA | non-heated | T0 / NH | 4 |
| ROBILA | progressive heat regime | T1 / HS-7 | 4 |
| ROBILA | rapid heat regime | T2 / HS-2 | 4 |
| PRESTO | non-heated | T0 / NH | 4 |
| PRESTO | progressive heat regime | T1 / HS-7 | 4 |
| PRESTO | rapid heat regime | T2 / HS-2 | 4 |

Only the **P1 sampling point** used for this heat-stress transcriptomic analysis is provided in `metadata/metadata.csv`.

HS-2 and HS-7 are treated as two distinct heat-exposure regimes, not as successive time points of the same time course.

## Repository structure

```text
carrot-heat-rnaseq/
├── README.md
├── metadata/
│   └── metadata.csv
└── scripts/
    ├── preprocessing/
    │   ├── 01_build_STAR_index.sh
    │   ├── 02_RNAseq_pipeline.sh
    │   ├── 03_check_strandedness_STAR.sh
    │   └── 04_check_strandedness_featureCounts.sh
    └── analysis/
        ├── 00_config.R
        ├── 01_helpers.R
        ├── 02_prepare_data.R
        ├── 03_edgeR_DE.R
        ├── 04_GO_enrichment.R
        ├── 05_global_plots.R
        ├── 06_summary.R
        ├── 07_TF_HSP_overview.R
        ├── 08_functional_modules.R
        ├── 09_HSP_heatmaps.R
        ├── 10_TF_heatmaps.R
        ├── 11_functional_heatmaps.R
        └── 12_immune_genes.R
```

## RNA-seq workflow

The preprocessing workflow is:

```text
paired-end FASTQ
      ↓
FastQC
      ↓
fastp
      ↓
FastQC
      ↓
STAR alignment
      ↓
BAM indexing / flagstat
      ↓
featureCounts
      ↓
gene-count matrix
```

Reads are aligned with **STAR** to the carrot **DH13M14** reference genome. Gene-level counts are generated with **featureCounts** using exon features and `gene_id`. Reverse-stranded counting (`-s 2`) is retained after independent strandedness checks with STAR gene counts and featureCounts `-s 0/1/2`.

## Differential-expression analysis

Differential expression is performed with **edgeR** using one dataset containing both genotypes and the three temperature regimes.

Main steps:

1. remove lowly expressed genes with `filterByExpr`;
2. TMM library normalization;
3. cell-means design based on genotype × temperature, with block included when appropriate;
4. robust quasi-likelihood fitting;
5. four heat-versus-control contrasts:
   - ROBILA HS-7 vs NH;
   - ROBILA HS-2 vs NH;
   - PRESTO HS-7 vs NH;
   - PRESTO HS-2 vs NH;
6. Benjamini-Hochberg FDR correction.

Genes are considered differentially expressed when:

```text
FDR < 0.05
|log2FC| >= 0.5
```

## Downstream analyses

The R scripts cover:

- PCA and global transcriptome structure;
- DEG tables and volcano plots;
- GO over-representation analysis and GSEA;
- DEG overlap and global plots;
- HSP/chaperone families;
- transcription-factor families;
- curated functional modules;
- pathway-resolved heatmaps;
- complementary analysis of immune-associated genes.

# Construction of the functional dictionaries

The term **functional dictionary** is used here for the reproducible rules that connect DH13M14 genes to biological categories used in the figures and summaries. These dictionaries were **not produced from the RNA-seq fold changes themselves**. They were built from independent genome annotation, KEGG/KO information, transcription-factor family calls, protein-family/domain annotations and published literature.

The exact rules are encoded directly in the analysis scripts so that the classification is transparent and reproducible rather than stored in an undocumented spreadsheet.

## 1. Reference annotation and gene-ID harmonisation

The analyses use the **DH13M14 carrot reference genome and annotation** described by Liu et al. (2024). The count matrix can contain local analysis gene IDs, whereas annotation resources can use DH13M14/PlanT2T identifiers. Therefore, an explicit mapping table is used before functional classification.

Expected annotation fields include, when available:

| Field | Use |
|---|---|
| `gene_ID` | DH13M14/PlanT2T gene identifier |
| `function` | functional/domain annotation used for conservative keyword-based refinement |
| `tf_type` | identifies annotated transcription factors |
| `tf_family` | source transcription-factor family assignment |
| KEGG `Pathway` | broad functional-module assignment |
| KEGG `KO` | refinement into pathway subfamilies |
| `my_gene_id` ↔ `plant2t_id` | correspondence between count-matrix IDs and annotation IDs |

The mapping is an **ID conversion only**. It does not create biological assignments by itself.

**Reference:** Liu et al. (2024), *The Plant Journal* 120:1643–1661, DOI: `10.1111/tpj.17049`.

## 2. GO annotation: ontology-based, not a hand-made dictionary

The GO analysis in `04_GO_enrichment.R` is different from the curated dictionaries below. Biological Process (BP), Molecular Function (MF) and Cellular Component (CC) terms are taken from the species-specific DH13M14 annotation resource (`org.Daucus.carota.DH13M14.eg.db`) rather than assigned manually.

For over-representation analysis, up- and downregulated DEG lists are tested separately with `clusterProfiler::enrichGO`. The expressed, annotation-mapped genes form the background universe. GSEA uses ranked gene lists and `gseGO` rather than a DEG-only list.

This follows the Gene Ontology controlled vocabulary and the `clusterProfiler` framework.

**References:** Ashburner et al. (2000), *Nature Genetics* 25:25–29, DOI: `10.1038/75556`; Wu et al. (2021), *The Innovation* 2:100141, DOI: `10.1016/j.xinn.2021.100141`.

## 3. Curated functional-module dictionary

Implemented mainly in `08_functional_modules.R` and used for the pathway-resolved displays in `11_functional_heatmaps.R`.

### Construction principle

The functional dictionary was built in two levels.

**Level 1 — broad module assignment.** A gene is assigned to a broad module when its KEGG pathway annotation belongs to one of the predefined KEGG pathway sets for that module. KEGG pathway IDs are retrieved through the DH13M14 OrgDb annotation and then converted to the count-matrix gene IDs through the mapping table.

**Level 2 — subfamily refinement.** Within each broad module, the script examines:

1. exact **KEGG Orthology (KO)** identifiers when KO information is available; and
2. explicit terms in the DH13M14 functional annotation (`function`).

A subfamily rule is therefore a combination of biologically selected KO identifiers and annotation terms. KO identifiers are matched exactly; textual terms are searched case-insensitively. Genes that enter a broad KEGG module but do not match a refinement rule remain labelled **`Other`**.

Broad modules are intentionally **not mutually exclusive** because one gene or KEGG pathway can participate in several biological processes. Within a given module, subfamily rules are evaluated in their scripted order, and the first informative assignment is retained.

The KEGG resource is used as the primary pathway framework rather than deriving pathways from the observed expression data.

**KEGG reference:** Kanehisa & Goto (2000), *Nucleic Acids Research* 28:27–30, DOI: `10.1093/nar/28.1.27`.

### Functional modules used in this study

| Broad dictionary | Main KEGG pathways used | Main subfamilies/refinements |
|---|---|---|
| **Protein folding, processing and degradation** | `04141`, `04120`, `03050`, `04130`, `03060`, `04140` | sHSP/HSP20; HSP70/HSC70; HSP90; HSP60/Cpn60; HSP101/ClpB; DnaJ; BiP/GRP78; FKBP/cyclophilin; proteasome; ubiquitin/E3 ligases; ERAD; autophagy |
| **Hormone signalling and metabolism** | `04075`, `00906`, `00592`, `00591`, `00270`, `00100`, `00905`, `00908` | ABA signalling and biosynthesis; ethylene signalling/biosynthesis; JA; SA; auxin; brassinosteroid; cytokinin; gibberellin; zeatin metabolism |
| **MAPK, calcium and stress signalling** | `04016`, `04626`, `04070`, `00562`, `02020`, `04712` | MAPKKK; MAPKK; MAPK; WRKY; CNGC/calcium channels; calmodulin/CML; CPK/CDPK; CBL/CIPK; RBOH; receptor kinases; phosphoinositide signalling; two-component signalling; circadian components |
| **Photosynthesis and energy metabolism** | `00195`, `00196`, `00710`, `00190`, `00194`, `01200` | PSII core; PSII oxygen-evolving complex; PsbS/photoprotection; PSI; LHC antenna; cytochrome b6f; ATP synthase; ferredoxin/FNR; Calvin cycle; oxidative phosphorylation; carbon metabolism |
| **Terpenoid and specialised metabolism** | `00900`, `00902`, `00909`, `00904`, `00906`, `00905`, `00908`, `00940`, `00941`, `00944`, `00945`, `00950`, `00960`, `00965`, `00966` | terpenoid backbone; monoterpenoids; sesqui-/triterpenoids; diterpenoids; carotenoids; phenylpropanoids; flavonoids; lignin; alkaloids; betalains; glucosinolates |
| **ROS, redox and glutathione metabolism** | `00480`, `04146`, `00053`, `00270`, `00920`, `00190`, `01240` | SOD; catalase; APX; GPX; GR/DHAR/MDHAR; GST; peroxiredoxin/thioredoxin/glutaredoxin; AOX; ascorbate pathway; sulfur/cysteine metabolism; peroxisome; redox cofactors |
| **Lipid and membrane metabolism** | `00061`, `00062`, `00071`, `00073`, `00564`, `00565`, `00600`, `00561`, `00592`, `00591`, `01040`, `04070`, `00562` | fatty-acid synthesis; elongation; desaturation; degradation; cutin/wax; phospholipids; glycerolipids; sphingolipids; linolenic acid/LOX; lipid-transfer proteins |
| **Carbon, starch, sucrose and osmoprotection** | `00500`, `00051`, `00052`, `00260`, `00330`, `00053`, `00010`, `00030`, `00630`, `01200`, `00620`, `00020` | starch synthesis/degradation; sucrose metabolism; trehalose; raffinose/galactinol; proline; betaine/BADH; LEA/dehydrin; cell wall; glycolysis; pentose-phosphate pathway; TCA/pyruvate metabolism |

The detailed KO identifiers and text patterns are intentionally kept in `08_functional_modules.R`, which is the authoritative machine-readable version of this dictionary.

## 4. HSP/chaperone dictionary

Implemented in `09_HSP_heatmaps.R`.

The HSP dictionary was constructed conservatively from explicit HSP/chaperone annotations and characteristic protein-family/domain terms. A gene was not called an HSP simply because a generic domain name happened to contain an HSP-related word.

### Families retained

- HSP20 / small HSP (sHSP)
- HSP40 / DnaJ
- HSP60 / Cpn60
- HSP10 / Cpn10
- CCT / TCP-1
- HSP70 / HSC70
- HSP90
- HSP100 / ClpB
- explicit HSP70/HSP90 co-chaperones

### Main operational rules

| Family | Evidence used in the dictionary | Conservative safeguard |
|---|---|---|
| **HSP20/sHSP** | explicit small-HSP annotation plus HSP20/α-crystallin-domain evidence | an α-crystallin domain alone is insufficient because non-canonical ACD proteins exist; multidomain catalytic proteins are flagged rather than automatically retained |
| **HSP40/DnaJ** | J-domain/DnaJ annotation | A-, B- and C-like subclasses are inferred only when zinc-finger and/or DnaJ C-terminal architecture supports the call |
| **HSP60/Cpn60** | GroEL/Cpn60/60-kDa chaperonin signatures | kept separate from the type-II CCT/TCP-1 system |
| **HSP10/Cpn10** | Cpn10/10-kDa cochaperonin signatures | GroES-like folds occurring in unrelated enzymes are excluded |
| **HSP70/HSC70** | HSP70/DnaK names and HSP70-family signatures | generic sugar-kinase/HSP70/actin nucleotide-binding-domain matches are excluded without canonical HSP70 evidence |
| **HSP90** | HSP90-specific names/signatures or HSP90-specific HATPase annotation | generic HATPase domains in receptors, histidine kinases or phytochromes are not treated as HSP90 |
| **HSP100/ClpB** | explicit ClpB/HSP101 evidence, supported by ClpA/B-type signatures | generic ClpA/B-like ATPases are treated more cautiously |
| **Co-chaperones** | explicit Aha1, HOP/STI1, Fes1/HspBP-like annotations | shown separately from canonical HSP families |

Subcellular localisation is assigned only when the annotation explicitly supports it (for example ER BiP, chloroplast HSP70, mitochondrial HSP70, endoplasmin/GRP94, chloroplast or mitochondrial ClpB). The script does **not** infer an organellar localisation from a generic family name alone.

Potential false positives and ambiguous candidates are exported for inspection, and the script supports a manual override table so that any exceptional case can be curated without changing the automatic rules.

**References supporting these rules:** Waters et al. (2008), *Cell Stress & Chaperones* 13:127–142, DOI: `10.1007/s12192-008-0023-7`; Bondino et al. (2012), *Planta* 235:1299–1313, DOI: `10.1007/s00425-011-1575-9`; Pulido & Leister (2018), *New Phytologist* 217:480–490, DOI: `10.1111/nph.14827`; Zhang et al. (2018), *Genome* 61:405–415, DOI: `10.1139/gen-2017-0206`; Sung et al. (2001), *Plant Physiology* 126:789–800, DOI: `10.1104/pp.126.2.789`; Hill & Hemmingsen (2001), *Cell Stress & Chaperones* 6:190–200; Krishna & Gloor (2001), *Cell Stress & Chaperones* 6:238–246; Lee et al. (2007), *The Plant Journal* 49:115–127, DOI: `10.1111/j.1365-313X.2006.02940.x`.

## 5. Transcription-factor dictionary

Implemented in `10_TF_heatmaps.R`, with an initial overview in `07_TF_HSP_overview.R`.

The TF analysis deliberately does **not** reconstruct transcription-factor families from arbitrary free-text keywords. The starting point is the DH13M14 annotation fields `tf_type` and `tf_family`. These source calls are retained and then harmonised conservatively to PlantTFDB/PlantRegMap-style top-level family names.

Main harmonisation rules include:

- spelling aliases are standardised (`MYB-related` → `MYB_related`, MADS aliases, etc.);
- explicit `DREB` calls are placed in the top-level **ERF** family while DREB is retained as a subgroup;
- explicit AP2/ERF-ERF, AP2/ERF-AP2 and AP2/ERF-RAV calls are harmonised to ERF, AP2 and RAV, respectively;
- a generic AP2/ERF annotation is resolved only when its functional annotation explicitly supports DREB, ERF, AP2 or RAV; otherwise it remains `AP2_ERF_unresolved`;
- HSF A/B/C-like subgroups and other TF subgroups are assigned only when the source annotation contains sufficient explicit evidence;
- the current PlantTFDB *Daucus carota* family repertoire is used as an **audit/reference**, not as a filter that removes DH13M14 genes.

This is important because PlantTFDB/PlantRegMap family definitions are based primarily on DNA-binding domains and additional domain rules, not on heat responsiveness. Heat responsiveness is applied only **after** the independent TF annotation has been established.

**References:** Jin et al. (2017), *Nucleic Acids Research* 45:D1040–D1045, DOI: `10.1093/nar/gkw982`; Tian et al. (2020), *Nucleic Acids Research* 48:D1104–D1113, DOI: `10.1093/nar/gkz1020`; Nakano et al. (2006), *Plant Physiology* 140:411–432, DOI: `10.1104/pp.105.073783`.

## 6. Immune-associated gene dictionary

Implemented in `12_immune_genes.R`.

This dictionary is **literature-guided** rather than a claim of an exhaustive carrot immune-gene catalogue. Its purpose is to ask whether heat alone changes the basal transcript abundance of genes whose homologues or families are implicated in plant–microbe recognition, immune signalling or defence.

The starting point is the DH13M14 annotation. The carrot-specific repertoire described by Liu et al. (2024) for the carrot–*Alternaria dauci* interaction provides the principal species-specific anchor, including LRR-RLKs, LysM receptors, NLRs, calcium/ROS signalling components, PBS1/RIN4-associated machinery, SGT1/HSP90 and defence-associated genes. Additional established plant-immunity components were included from the broader literature.

### Biological layers represented

1. cell-surface immune receptors;
2. co-receptors and receptor scaffolds;
3. receptor-proximal RLCKs;
4. Ca²⁺ signalling;
5. ROS/redox signalling;
6. MAPK signalling;
7. intracellular NLR receptors;
8. ETI-support/guardee machinery;
9. SA/NHP/systemic-immunity components;
10. JA/ethylene defence crosstalk;
11. immune transcriptional regulators;
12. PR proteins, chitinases, glucanases and cell-wall defence;
13. beneficial-microbe/symbiosis perception;
14. other immune-associated candidates.

### Confidence levels

The script assigns an evidence level to avoid treating every receptor-like kinase as a validated immune receptor:

- **High confidence:** an explicit immune/microbe-interaction gene name or a strongly supported immune annotation is present (for example FLS2-, CERK1/LYK-, BAK1/SERK-, BIK1-, PBS1-, RBOH-, EDS1/PAD4-, SGT1/HSP90- or PR1-like annotations).
- **Medium confidence:** the gene belongs to an immune-relevant receptor/signalling family for which many members participate in immunity, but the individual carrot gene is not functionally validated (for example broad LRR-RLK, LysM, CRK, LecRLK, WAK, NLR or RLCK candidates).
- **Low confidence:** only a generic receptor-like-kinase annotation is available without sufficient immune-specific/domain evidence. These generic low-confidence RLKs are excluded from the main immune-network figure by default but retained for curation/QC.

The immune dictionary also contains manual-curation hooks so that a gene can be included, excluded or reassigned without altering the automatic classifier.

Importantly, a gene being in this dictionary or being induced by heat **does not demonstrate PTI, ETI or increased disease resistance**. It only shows that heat changed the basal transcript abundance of an immune-associated gene before pathogen challenge.

**Key references:** Liu et al. (2024), *The Plant Journal*, DOI: `10.1111/tpj.17049`; Sun et al. (2013), *Science* 342:624–628, DOI: `10.1126/science.1243825`; Cao et al. (2014), *eLife* 3:e03766, DOI: `10.7554/eLife.03766`; Stegmann et al. (2017), *Science* 355:287–289, DOI: `10.1126/science.aal2541`; Kim et al. (2022), *Nature* 607:339–344, DOI: `10.1038/s41586-022-04902-y`.

## 7. Why the dictionaries are kept independent from differential expression

The functional classifications are defined from external biological annotation and literature **before** interpreting the RNA-seq contrasts. Differential-expression status is then overlaid onto these pre-defined categories.

This separation is intentional:

```text
reference annotation / KEGG / KO / domains / literature
                        ↓
              functional dictionary
                        ↓
            gene-to-function assignment
                        ↓
             overlay RNA-seq logFC/FDR
```

This avoids defining a biological category simply because a gene behaves in the expected direction in the experiment.

## Inputs not stored in this repository

For reproducibility without exposing local infrastructure or uploading large files, the following inputs must be supplied locally:

- raw paired-end FASTQ files;
- DH13M14 genome FASTA;
- DH13M14 GTF annotation;
- gene-count matrix generated by featureCounts;
- DH13M14 functional annotation containing the fields required by the advanced analyses;
- mapping between local gene IDs and DH13M14/PlanT2T IDs.

Local paths can be provided through environment variables. They should **not** be committed to the public repository.

For example:

```bash
export PROJECT_ROOT=/path/to/local/project
export DATA_DIR=/path/to/fastq
export GENOME_DIR=/path/to/STAR/index
export GTF_FILE=/path/to/DH13M14.gtf
```

For the R analysis:

```bash
export COUNTS_FILE=/path/to/gene_counts_featureCounts.txt
export CARROT_ANNOT_FILE=/path/to/DH13M14_annotation.txt
export PLANT2T_MAP_FILE=/path/to/gene_mapping.csv
```

Then run the R scripts from `scripts/analysis/` in numerical order.

## Main references

1. Liu W, Xu S, Ou C, Liu X, Zhuang F, Deng XW. 2024. T2T genomes of carrot and *Alternaria dauci* and their utility for understanding host–pathogen interactions during carrot leaf blight disease. *The Plant Journal* 120:1643–1661. DOI: `10.1111/tpj.17049`.
2. Dobin A et al. 2013. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* 29:15–21. DOI: `10.1093/bioinformatics/bts635`.
3. Liao Y, Smyth GK, Shi W. 2014. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* 30:923–930. DOI: `10.1093/bioinformatics/btt656`.
4. Robinson MD, McCarthy DJ, Smyth GK. 2010. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* 26:139–140. DOI: `10.1093/bioinformatics/btp616`.
5. Ashburner M et al. 2000. Gene Ontology: tool for the unification of biology. *Nature Genetics* 25:25–29. DOI: `10.1038/75556`.
6. Wu T et al. 2021. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. *The Innovation* 2:100141. DOI: `10.1016/j.xinn.2021.100141`.
7. Kanehisa M, Goto S. 2000. KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic Acids Research* 28:27–30. DOI: `10.1093/nar/28.1.27`.
8. Jin J et al. 2017. PlantTFDB 4.0: toward a central hub for transcription factors and regulatory interactions in plants. *Nucleic Acids Research* 45:D1040–D1045. DOI: `10.1093/nar/gkw982`.
9. Tian F et al. 2020. PlantRegMap: charting functional regulatory maps in plants. *Nucleic Acids Research* 48:D1104–D1113. DOI: `10.1093/nar/gkz1020`.
10. Nakano T et al. 2006. Genome-wide analysis of the ERF gene family in *Arabidopsis* and rice. *Plant Physiology* 140:411–432. DOI: `10.1104/pp.105.073783`.
11. Waters ER, Aevermann BD, Sanders-Reed Z. 2008. Comparative analysis of the small heat shock proteins in three angiosperm genomes identifies new subfamilies and reveals diverse evolutionary patterns. *Cell Stress & Chaperones* 13:127–142. DOI: `10.1007/s12192-008-0023-7`.
12. Bondino HG, Valle EM, ten Have A. 2012. Evolution and functional diversification of the small heat shock protein/α-crystallin family in higher plants. *Planta* 235:1299–1313. DOI: `10.1007/s00425-011-1575-9`.
13. Sung DY, Vierling E, Guy CL. 2001. Comprehensive expression profile analysis of the *Arabidopsis* Hsp70 gene family. *Plant Physiology* 126:789–800. DOI: `10.1104/pp.126.2.789`.
14. Hill JE, Hemmingsen SM. 2001. *Arabidopsis thaliana* type I and II chaperonins. *Cell Stress & Chaperones* 6:190–200.
15. Krishna P, Gloor G. 2001. The Hsp90 family of proteins in *Arabidopsis thaliana*. *Cell Stress & Chaperones* 6:238–246.
16. Pulido P, Leister D. 2018. Novel DNAJ-related proteins in *Arabidopsis thaliana*. *New Phytologist* 217:480–490. DOI: `10.1111/nph.14827`.
17. Lee U et al. 2007. The *Arabidopsis* ClpB/Hsp100 family of proteins: chaperones for stress and chloroplast development. *The Plant Journal* 49:115–127. DOI: `10.1111/j.1365-313X.2006.02940.x`.
18. Cao Y et al. 2014. The kinase LYK5 is a major chitin receptor in *Arabidopsis* and forms a chitin-induced complex with related kinase CERK1. *eLife* 3:e03766. DOI: `10.7554/eLife.03766`.
19. Stegmann M et al. 2017. The receptor kinase FER is a RALF-regulated scaffold controlling plant immune signaling. *Science* 355:287–289. DOI: `10.1126/science.aal2541`.
20. Kim JH et al. 2022. Increasing the resilience of plant immunity to a warming climate. *Nature* 607:339–344. DOI: `10.1038/s41586-022-04902-y`.
21. Sun Y et al. 2013. Structural basis for flg22-induced activation of the *Arabidopsis* FLS2–BAK1 immune complex. *Science* 342:624–628. DOI: `10.1126/science.1243825`.

## Notes

- Raw sequencing data and BAM files are intentionally not tracked in Git.
- Computing-cluster configuration, user accounts, institutional paths and scheduler settings are intentionally excluded.
- The repository focuses on the transcriptomic analysis associated with the heat-stress experiment.
- Functional dictionaries are operational classifications for this analysis; they do not replace sequence-level validation or experimental functional validation of individual carrot genes.
