import pandas as pd
import matplotlib.pyplot as plt


df = pd.read_csv(
    'results/coffea_miRNAs.tsv',
    sep='\t'
)

source_cols = [f'source_{i}' for i in range(1, 13)]
df_sources = df[source_cols]

non_empty_counts = (df_sources != '-') & (df_sources != '')
non_empty_counts = non_empty_counts.sum(axis=1)

# count how many miRNAs fall into each number of sources
value_counts = non_empty_counts.value_counts().sort_index()

# plot histogram
plt.figure(figsize=(6, 4))
bars = plt.bar(value_counts.index, value_counts.values, edgecolor='black')

# label bar
for bar in bars:
    height = bar.get_height()
    plt.text(bar.get_x() + bar.get_width()/2, height + 1, f'{int(height)}',
             ha='center', va='bottom', fontsize=9)
    
plt.ylim(top=650)
plt.xlabel('Number of independent publications reporting the miRNA')
plt.ylabel('Number of unique miRNAs')
plt.xticks(value_counts.index)
plt.grid(axis='y', linestyle='--', alpha=0.7)
plt.tight_layout()

# save
plt.savefig('plots/histogram_sources.png', dpi=300)

