import pandas as pd
from Bio import SeqIO


mirbase_fasta = "human_miRNA_data/mature.fa"
input_tsv = "results/coffea_miRNAs.tsv"
output_tsv = input_tsv.replace(".tsv", "_human_matches.tsv")

# load human miRNAs
seed_to_human_ids = {}
human_seqs = {}

for record in SeqIO.parse(mirbase_fasta, "fasta"):
    if not record.id.startswith("hsa-"):
        continue
    seq = str(record.seq).upper()
    human_seqs[record.id] = seq
    if len(seq) >= 8:
        seed = seq[1:8]
        seed_to_human_ids.setdefault(seed, []).append(record.id)

print(f"loaded {len(human_seqs)} human miRNAs")

# load coffea miRNAs
df = pd.read_csv(input_tsv, sep="\t")
df['sequence'] = df['sequence'].astype(str).str.upper()

# sequence identity function
def sequence_identity(seq1, seq2):
    length = min(len(seq1), len(seq2))
    if length == 0:
        return 0.0
    matches = sum(b1 == b2 for b1, b2 in zip(seq1[:length], seq2[:length]))
    return matches / length

# match seed and compute all identities
seed_matches = []
seq_identities = []

print("matching seeds and computing sequence identities...")

for seq in df['sequence']:
    if len(seq) >= 8:
        seed = seq[1:8]
        matched_ids = seed_to_human_ids.get(seed, [])
        seed_matches.append(','.join(matched_ids))

        identity_string = ','.join([f"{sequence_identity(seq, human_seqs[hsa_id]):.3f}" for hsa_id in matched_ids])
        seq_identities.append(identity_string)
    else:
        seed_matches.append('')
        seq_identities.append(0.0)

df['human_seed_match'] = seed_matches
df['human_sequence_identity'] = seq_identities

# reorder columns
new_cols = ['human_seed_match', 'human_sequence_identity']
cols = df.columns.tolist()

for col in new_cols:
    cols.remove(col)

for i, col in enumerate(new_cols):
    cols.insert(4 + i, col)

df = df[cols]

# save output
df.to_csv(output_tsv, sep='\t', index=False)
print(f"saved: {output_tsv}")
