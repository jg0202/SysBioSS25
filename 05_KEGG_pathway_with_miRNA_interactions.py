import os
import sys
import tempfile
import pandas as pd
from Bio.KEGG import REST
from Bio.KEGG.KGML import KGML_parser

# paths
output_dir = "results/networks"
isar_targets_path = 'results/gene_targets.tsv'
os.makedirs(output_dir, exist_ok=True)

def parse_kegg_to_dataframe(pathway_id):
    with tempfile.TemporaryDirectory() as tmpdir:
        kgml_text = REST.kegg_get(pathway_id, "kgml").read()
        if not kgml_text:
            print(f"error: no kgml for {pathway_id}")
            sys.exit(1)

        kgml_file = os.path.join(tmpdir, f"{pathway_id}.kgml")
        with open(kgml_file, "w") as f:
            f.write(kgml_text)

        pathway = KGML_parser.read(open(kgml_file))

        node_to_group = {}
        for entry in pathway.entries.values():
            if entry.type == "group":
                for comp in getattr(entry, "components", []):
                    node_to_group[comp.id] = entry.id

        nodes = {}
        for entry in pathway.entries.values():
            if entry.graphics and len(entry.graphics) > 0:
                gname = entry.graphics[0].name
                if gname:
                    node_name = gname.split(",")[0].strip()
                    node_id = entry.id
                    node_type = entry.type
                    x = entry.graphics[0].x
                    y = entry.graphics[0].y
                    nodes[node_id] = {
                        "id": node_id, "name": node_name, "type": node_type,
                        "x": x, "y": y
                    }

        for nid, group_id in node_to_group.items():
            if nid in nodes:
                orig = nodes[nid]
                suffix = 1
                while f"{group_id}_{suffix}" in nodes:
                    suffix += 1
                key = f"{group_id}_{suffix}"
                nodes[key] = {
                    "id": group_id,
                    "name": orig["name"],
                    "type": orig["type"],
                    "x": orig["x"],
                    "y": orig["y"]
                }

        edges = []
        for rel in pathway.relations:
            source_id = rel.entry1.id
            target_id = rel.entry2.id
            src_nodes = [n for n in nodes.values() if n["id"] == source_id]
            tgt_nodes = [n for n in nodes.values() if n["id"] == target_id]
            if src_nodes and tgt_nodes:
                for s in src_nodes:
                    for t in tgt_nodes:
                        edges.append({"source_name": s["name"], "target_name": t["name"]})
        return pd.DataFrame(edges)

def extract_kegg_genes(df):
    genes = pd.concat([df["source_name"], df["target_name"]])
    return set(genes.dropna().unique())

def filter_supported_interactions(genes_set):
    df = pd.read_csv(isar_targets_path, sep='\t', dtype=str)
    df = df[
        (df['data_supported'].str.lower() == 'yes') &
        (df['geneName'].isin(genes_set))
    ]
    out = df[['ID', 'mirnaName', 'geneName']].copy()
    out.columns = ['coffee miRNA', 'seed-conserved human miRNA', 'KEGG target gene']
    return out.drop_duplicates()

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: python kegg_to_miRNA_targets.py <pathway_id>")
        sys.exit(1)

    pid = sys.argv[1]
    print(f"parsing kegg pathway: {pid}")

    net_df = parse_kegg_to_dataframe(pid)
    genes = extract_kegg_genes(net_df)
    print(f"found {len(genes)} unique genes")

    filtered = filter_supported_interactions(genes)
    print(f"found {len(filtered)} supported miRNA–gene interactions")

    out_file = os.path.join(output_dir, f"{pid}.tsv")
    filtered.to_csv(out_file, sep='\t', index=False)
    print(f"saved to: {out_file}")
