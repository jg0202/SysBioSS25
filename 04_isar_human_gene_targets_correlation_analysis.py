import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from pathlib import Path

# paths
input_df_path = "results/coffea_miRNAs_human_matches.tsv"
isar_path = "human_miRNA_data/mirtarbase.isar.homo_sapiens.grch38.p14_ensembl-113.tsv"
genes_file = "TCGA_data/mRNA_log2fc.tsv"
mirnas_file = "TCGA_data/miRNA_log2fc.tsv"
final_output_path = Path("results/supported_interactions.tsv")

# load data
input_df = pd.read_csv(input_df_path, sep="\t", low_memory=False)
isar_df = pd.read_csv(isar_path, sep="\t", low_memory=False)

# normalize seeds
input_df["seed"] = input_df["seed"].astype(str).str.upper().str.replace("U", "T", regex=False)
isar_df["seed"] = isar_df["seed"].astype(str).str.upper()

# merge on seed
merged_df = pd.merge(isar_df, input_df[["seed", "ID"]], on="seed", how="inner")
cols = ['ID'] + [c for c in merged_df.columns if c != 'ID']
merged_df = merged_df[cols]

# load expr data
genes_df = pd.read_csv(genes_file, sep='\t', index_col=0)
mirnas_df = pd.read_csv(mirnas_file, sep='\t', index_col=0)

# keep common samples
common_samples = genes_df.columns.intersection(mirnas_df.columns)
genes_df = genes_df[common_samples]
mirnas_df = mirnas_df[common_samples]

# filter by expr data
valid_genes = set(genes_df.index)
valid_mirnas = set(mirnas_df.index)
isar_with_data = merged_df[
    merged_df['geneName'].isin(valid_genes) &
    merged_df['mirnaName'].isin(valid_mirnas)
].copy()

# correlation filtering
filtered_rows = set()
for _, row in isar_with_data.iterrows():
    gene, mirna, coffea_id = row['geneName'], row['mirnaName'], row['ID']
    gene_vals = genes_df.loc[gene].values
    mirna_vals = mirnas_df.loc[mirna].values
    if np.std(gene_vals) == 0 or np.std(mirna_vals) == 0:
        continue
    corr, pval = spearmanr(gene_vals, mirna_vals)
    if np.isfinite(corr) and np.isfinite(pval) and corr < 0 and pval < 0.05:
        filtered_rows.add((coffea_id, mirna, gene))

# create final table
filtered_df = pd.DataFrame(list(filtered_rows), columns=['coffea_miRNA', 'hsa_miRNA', 'gene'])
filtered_df.to_csv(final_output_path, sep='\t', index=False)

# summary func
def compute_summary(df: pd.DataFrame, stage: str):
    return {
        'stage': stage,
        'coffea_miRNAs': df['ID'].nunique() if 'ID' in df.columns else df['coffea_miRNA'].nunique(),
        'hsa_miRNAs': df['mirnaName'].nunique() if 'mirnaName' in df.columns else df['hsa_miRNA'].nunique(),
        'genes': df['geneName'].nunique() if 'geneName' in df.columns else df['gene'].nunique()
    }

summary_all = compute_summary(merged_df, 'sequence match')
summary_data = compute_summary(isar_with_data, 'data available')
summary_verified = compute_summary(filtered_df, 'supported interactions')

summary_df = pd.DataFrame([summary_all, summary_data, summary_verified]).set_index("stage").T
summary_df.to_csv(final_output_path.with_name("supported_interactions_summary.tsv"), sep='\t')
