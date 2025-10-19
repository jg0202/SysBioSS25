import pandas as pd
from Bio import SeqIO
import os
from collections import defaultdict
import re


miRNA_dfs = []
df_sources = [] 

#parse GFF3
def parse_gff3_to_df(filepath, prefix):
    data = []
    with open(filepath, 'r') as file:
        for line in file:
            line = line.strip()
            if line.startswith("#") or not line:
                continue
            fields = line.split('\t')
            if len(fields) != 9:
                continue
            seqid, source, feature_type, start, end, score, strand, phase, attributes = fields
            attr_dict = dict(item.split("=") for item in attributes.split(";") if "=" in item)
            row = {
                "seqid": seqid,
                "name": prefix + source, 
                "type": feature_type,
                "start": int(start),
                "end": int(end),
                "strand": strand,
                "ID": attr_dict.get("ID", ""),
                "sequence": attr_dict.get("seq", ""),
                "derives_from": attr_dict.get("Derives_from", "")
            }
            data.append(row)
    df = pd.DataFrame(data)
    return df[df["type"] == "miRNA"]

#parse fasta
def parse_fasta_to_df(filepath):
    records = []
    for record in SeqIO.parse(filepath, "fasta"):
        records.append({
            "name": record.id,  
            "sequence": str(record.seq)
        })
    return pd.DataFrame(records)


file_configs = [
    {
        "path": "coffee_miRNA_data/source_1.gff3",
        "type": "gff3",
        "prefix": "car-"
    },
    {
        "path": "coffee_miRNA_data/source_2.gff3",
        "type": "gff3",
        "prefix": "cca-"
    },
    {
        "path": "coffee_miRNA_data/source_3.fas",
        "type": "fasta"
    },
    {
        "path": "coffee_miRNA_data/source_4.fas",
        "type": "fasta"
    },
]

# process database filkes
for config in file_configs:
    if config["type"] == "gff3":
        miRNA_dfs.append(parse_gff3_to_df(config["path"], config["prefix"]))
    elif config["type"] == "fasta":
        miRNA_dfs.append(parse_fasta_to_df(config["path"]))
#
    base_name = os.path.splitext(os.path.basename(config["path"]))[0]
    df_sources.append(base_name)

# load pulication tsvs
folder_path = 'coffee_miRNA_data'

def natural_sort_key(s):
    return [int(text) if text.isdigit() else text.lower() for text in re.split('([0-9]+)', s)]

csv_files = sorted(
    [f for f in os.listdir(folder_path) if f.endswith('.tsv')],
    key=natural_sort_key
)

for file in csv_files:
    path = os.path.join(folder_path, file)
    df = pd.read_csv(path, sep='\t')
    miRNA_dfs.append(df)

    base_name = os.path.splitext(file)[0]
    df_sources.append(base_name)

# replace ccp- with cca-
for i, df in enumerate(miRNA_dfs):
    if 'name' in df.columns:
        df['name'] = df['name'].astype(str).str.replace('ccp-', 'cca-', regex=False)
        miRNA_dfs[i] = df  

# 'car-' prefix in source_8
if len(miRNA_dfs) >= 8 and 'name' in miRNA_dfs[7].columns:
    miRNA_dfs[7]['name'] = 'car-' + miRNA_dfs[7]['name'].astype(str)

# 'cca-' in source_9 and recurrent filter publications
if len(miRNA_dfs) >= 9 and 'name' in miRNA_dfs[8].columns and 'publication' in miRNA_dfs[8].columns:
    df9 = miRNA_dfs[8].copy()

  
    df9['name'] = df9['name'].astype(str)
    df9['name'] = df9['name'].apply(lambda x: x if x.lower().startswith('cca-') else 'cca-' + x)


    substrings_to_exclude = [
        "Loss-Morais G, Ferreira DCR, Margis R",
        "Chaves SS, Fernandes-Brum CN, Silva GFF",
        "Fernandes-Brum CN, Rezende PM, Ribeiro THC"
    ]

    df9 = df9[~df9['publication'].astype(str).apply(lambda x: any(sub in x for sub in substrings_to_exclude))]


    miRNA_dfs[8] = df9

# 'car-' and 'cca-' prefixes in source_10
if len(miRNA_dfs) >= 10 and 'name' in miRNA_dfs[9].columns:
    df10 = miRNA_dfs[9]
    df10['name'] = df10['name'].astype(str)


    df10['name'] = df10['name'].apply(lambda x: f"car-{x}, cca-{x}")

    miRNA_dfs[9] = df10


# normalize miRNA names
for i, df in enumerate(miRNA_dfs):
    df.columns = df.columns.str.strip().str.lower()
    if 'name' in df.columns:
        df['name'] = df['name'].astype(str).str.lower()
    if 'sequence' in df.columns:
        df['sequence'] = df['sequence'].astype(str).str.strip().str.upper().str.replace('T', 'U')
    miRNA_dfs[i] = df



# summarize all unqiue seqeunces
def summarize_miRNA_dfs(miRNA_dfs, output_path):
    counts_dict = {}
    names_dict = {}
    valid_dfs = []

    for idx, df in enumerate(miRNA_dfs):
        df.columns = df.columns.str.strip().str.lower()
        if 'sequence' not in df.columns or 'name' not in df.columns:
            print(f"⚠️  Skipping DF {idx+1}: Missing 'name' or 'sequence'")
            continue
        valid_dfs.append((idx, df))

    all_seeds = set()

    for i, (orig_idx, df) in enumerate(valid_dfs):
        df['sequence'] = df['sequence'].astype(str).str.upper()
        df = df[df['sequence'].str.fullmatch(r'[AGUC]+')]
        df['name'] = df['name'].astype(str).str.lower()
        df['seed'] = df['sequence'].str.slice(1, 8)

        key_col = 'sequence'

        value_counts = df[key_col].value_counts()
        name_groups = df.groupby(key_col)['name'].apply(lambda x: ', '.join(sorted(set(x)))).to_dict()
        seed_map = df.set_index(key_col)['seed'].to_dict()

        for key, count in value_counts.items():
            if key not in counts_dict:
                counts_dict[key] = [0] * len(valid_dfs)
                names_dict[key] = ['-'] * len(valid_dfs)
            counts_dict[key][i] = count
            names_dict[key][i] = name_groups.get(key, '-')
            all_seeds.add(seed_map.get(key, 'NNNNNNN'))


    summary_df = pd.DataFrame.from_dict(names_dict, orient='index').reset_index()
    summary_df = summary_df.rename(columns={'index': 'sequence'})

    # source cols
    source_cols = [f"source_{i+1}" for i in range(len(valid_dfs))]
    summary_df.columns = ['sequence'] + source_cols[:summary_df.shape[1] - 1]

    # seed and seed_number
    summary_df['seed'] = summary_df['sequence'].str.slice(1, 8)
    unique_seeds = sorted(summary_df['seed'].dropna().unique())
    seed_number_map = {seed: i + 1 for i, seed in enumerate(unique_seeds)}
    summary_df['seed_number'] = summary_df['seed'].map(seed_number_map)

    # miRNA ID
    summary_df.insert(1, "ID", [f"miRNA_{i}" for i in range(len(summary_df))])

    # reorder cols
    first_cols = ['sequence', 'ID', 'seed', 'seed_number']
    remaining_cols = [col for col in summary_df.columns if col not in first_cols]
    summary_df = summary_df[first_cols + remaining_cols]

    # sort by seed_number
    summary_df = summary_df.sort_values(by='seed_number')


    summary_df.to_csv(output_path, index=False, sep='\t')
    print(f"saved to: {output_path}")

summarize_miRNA_dfs(miRNA_dfs, "results/coffea_miRNAs.tsv")
