# Coffee miRNA to Human Gene Target Mapping

This pipeline collects coffee miRNAs, identifies human miRNAs with identical seed sequences, and maps them to their predicted human gene targets, using TCGA expression data to validate.


## 01_collect_coffee_miRNAs.py  
Aggregates miRNAs from Coffea arabica and Coffea canephora reported across multiple sources into one DataFrame.

**Input:**
- All source files from `coffee_miRNA_data/` (`.gff3`, `.fas`, `.tsv`)

**Output:**
- `results/coffee_miRNAs.tsv` — merged and cleaned list of coffee miRNAs with sequence, seed, and columns showing the name given by different sources


## 01-1_histogram_sources.py  
Visualizes how frequently miRNAs appear across sources.

**Input:**
- `results/coffee_miRNAs.tsv` (output step 1)

**Output:**
- `plots/sources_histogram.png` — histogram plot showing how many sources each miRNA is supported by


## 02_human_miRNAs_id_seed.py  
Matches coffee miRNAs with human miRNAs based on identical seed sequences.

**Input:**
- `results/coffee_miRNAs.tsv` (output step 1)
- `human_miRNA_data/mature.fa` — human miRNAs from https://www.mirbase.org/download/mature.fa

**Output:**
- `results/coffea_miRNAs_human_matches.tsv` — added matched human miRNAs by seed and calculated full sequence similarity


## 03_TCGA_data_processing.py  
Processes human mRNA and miRNA expression data from TCGA and calculates log fold changes.

**Input:**
- `TCGA_data/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena` — mRNA expression from TCGA
- `TCGA_data/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena` — miRNA expression from TCGA

**Output:**
- `TCGA_data/mRNA_filtered.tsv` — mRNA data for paired tumor/normal samples (types 01 and 11)
- `TCGA_data/miRNA_filtered.tsv` — miRNA data for paired tumor/normal samples (types 01 and 11)
- `TCGA_data/mRNA_logFC.tsv` — log fold change of gene expression
- `TCGA_data/miRNA_logFC.tsv` — log fold change of miRNA expression


## 04_isar_human_gene_targets_correlation_analysis.py  
Links human miRNAs (with identical seed to at least one coffee miRNA) to target genes based on sequence and correlation analysis with TCGA expression data.

**Input:**
- `results/coffea_miRNAs_human_matches.tsv` (output step 2)
- `TCGA_data/mRNA_logFC.tsv` (output step 3)
- `TCGA_data/miRNA_logFC.tsv` (output step 3)
- `human_miRNA_data/mirtarbase.isar.homo_sapiens.grch38.p14_ensembl-113.tsv` — database of human miRNA–gene interactions based on sequence

**Output:**
- `results/gene_targets.tsv`  
  → filtered human miRNA–gene interactions with only human miRNAs that have full seed sequence identity with at least one coffee miRNA  
  → includes a column indicating whether the interaction is supported by expression data (Spearman correlation < 0 and p-value < 0.05)

- `results/supported_interactions_summary.tsv` — summary of miRNAs and genes involved in seed matching and correlation analysis


## 05_KEGG_pathway_with_miRNA_interactions.py  
Extracts genes from a KEGG pathway and identifes their proposed miRNA (human and coffee) interactions.

**Usage:** ```bash python 05_KEGG_network_with_miRNA_interactions.py [KEGG_ID] ```

**Input:**  
- KEGG pathway ID (e.g. `hsa04150`) — replace `[KEGG_ID]` in the command above
- `results/gene_targets.tsv`

**Output:**
- `networks/[KEGG_ID].tsv` — contains all human miRNAs and corresponding coffee miRNAs that have data-supported interactions with genes from the given KEGG pathway


## 06_KEGG_mTOR_with_human_miRNA_coordinates.py  
Extracts genes from a KEGG pathway and identifes their proposed miRNA (only human) interactions with coordinates to keep the original layout from KEGG for plotting.

**Usage:** ```bash python06_KEGG_mTOR_with_human_miRNA_coordinates.py [KEGG_ID] ```

**Input:**  
- KEGG pathway ID (e.g. `hsa04150`) — replace `[KEGG_ID]` in the command above
- `results/gene_targets.tsv`

**Output:**
- `networks/[KEGG_ID]_xy.tsv` — contains all gene–gene interaction edges from KEGG and added miRNA–gene edges that have data-supported interactions with genes involved in the KEGG edges


## 06-1_KEGG_mTOR_adjust_xy.py 
Makes manual adjustment to the node coordinates.

**Input:**
- `networks/hsa04150_xy.tsv`

**Output:**
- `networks/hsa04150_xy_adjusted.tsv` 


## 06-2_plot_KEGG_mTOR.py  
Plots the KEGG network with miRNA edges.

**Input:**
- `networks/hsa04150_xy_adjusted.tsv`

**Output:**
- `plots/KEGG_mTOR_network.png` — network plot of the KEGG mTOR pathway, augmented with data-supported interactions between human miRNAs (with identical seed to at least one coffee miRNA) and genes present in the pathway
