import pandas as pd
from collections import Counter
import os

# file paths
rna_path = "TCGA_data/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena"
mirna_path = "TCGA_data/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena"

# load data
rna_df = pd.read_csv(rna_path, sep='\t', index_col=0)
mirna_df = pd.read_csv(mirna_path, sep='\t', index_col=0)

# filter columns ending with '01' or '11' and with ≥2 samples per prefix
def filter_columns(df):
    suffixes = ('01', '11')
    prefixes = [col[:-2] for col in df.columns if col.endswith(suffixes)]
    prefix_counts = Counter(prefixes)
    keep_cols = [col for col in df.columns if col.endswith(suffixes) and prefix_counts[col[:-2]] >= 2]
    return df[keep_cols]

rna_df_filtered = filter_columns(rna_df)
mirna_df_filtered = filter_columns(mirna_df)

# keep common columns
common_columns = sorted(set(rna_df_filtered.columns) & set(mirna_df_filtered.columns))
rna_df_filtered = rna_df_filtered[common_columns]
mirna_df_filtered = mirna_df_filtered[common_columns]

# remove duplicate rows by index
if rna_df_filtered.index.duplicated().any():
    rna_df_filtered = rna_df_filtered[~rna_df_filtered.index.duplicated()]
if mirna_df_filtered.index.duplicated().any():
    mirna_df_filtered = mirna_df_filtered[~mirna_df_filtered.index.duplicated()]

# save filtered data
rna_filtered_path = os.path.join(os.path.dirname(rna_path), "mRNA_filtered.tsv")
mirna_filtered_path = os.path.join(os.path.dirname(mirna_path), "miRNA_filtered.tsv")

rna_df_filtered.to_csv(rna_filtered_path, sep='\t')
mirna_df_filtered.to_csv(mirna_filtered_path, sep='\t')

# get tumor-control sample pairs
def get_sample_pairs(df):
    prefixes = set(col[:-2] for col in df.columns if col.endswith(('01', '11')))
    pairs = [(p + '01', p + '11') for p in prefixes if (p + '01') in df.columns and (p + '11') in df.columns]
    return pairs

# calculate log2 fold change for pairs
def compute_log2fc(df, pairs):
    result = pd.DataFrame(index=df.index)
    for tumor_col, control_col in pairs:
        sample_id = tumor_col[:-2]
        result[sample_id] = df[tumor_col] - df[control_col]
    return result

rna_pairs = get_sample_pairs(rna_df_filtered)
mirna_pairs = get_sample_pairs(mirna_df_filtered)

# keep pairs with common prefixes
rna_prefixes = {p[0][:-2] for p in rna_pairs}
mirna_prefixes = {p[0][:-2] for p in mirna_pairs}
common_prefixes = rna_prefixes & mirna_prefixes

rna_pairs = [p for p in rna_pairs if p[0][:-2] in common_prefixes]
mirna_pairs = [p for p in mirna_pairs if p[0][:-2] in common_prefixes]

rna_log2fc = compute_log2fc(rna_df_filtered, rna_pairs).round(4)
mirna_log2fc = compute_log2fc(mirna_df_filtered, mirna_pairs).round(4)

# save log2fc results
rna_log2fc_path = rna_filtered_path.replace("mRNA_filtered.tsv", "mRNA_logFC.tsv")
mirna_log2fc_path = mirna_filtered_path.replace("miRNA_filtered.tsv", "miRNA_logFC.tsv")

rna_log2fc.to_csv(rna_log2fc_path, sep='\t')
mirna_log2fc.to_csv(mirna_log2fc_path, sep='\t')

print("log2FC calculation done.")
print(f"RNA log2FC saved to: {rna_log2fc_path}")
print(f"miRBA log2FC saved to: {mirna_log2fc_path}")
