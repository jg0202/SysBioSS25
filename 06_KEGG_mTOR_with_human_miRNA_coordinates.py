import os
import sys
import tempfile
import csv
import pandas as pd
import numpy as np
from pathlib import Path
from Bio.KEGG import REST
from Bio.KEGG.KGML import KGML_parser
from collections import defaultdict
import math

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
                rel_type = rel.type
                subtypes = ", ".join([sub[0] for sub in rel.subtypes]) if rel.subtypes else "none"
                for s in src_nodes:
                    for t in tgt_nodes:
                        edges.append({
                            "source_id": s["id"], "source_name": s["name"], "source_type": s["type"],
                            "source_x": s["x"], "source_y": s["y"],
                            "target_id": t["id"], "target_name": t["name"], "target_type": t["type"],
                            "target_x": t["x"], "target_y": t["y"],
                            "relation_type": rel_type, "relation_subtypes": subtypes
                        })
        return pd.DataFrame(edges)

def add_supported_mirnas(network_df):
    isar_df = pd.read_csv(isar_targets_path, sep='\t', dtype=str)
    isar_filtered = isar_df[isar_df['data_supported'].str.lower() == 'yes'].copy()

    gene_names = set(network_df['target_name'].unique()) | set(network_df['source_name'].unique())

    gene_to_mirnas = defaultdict(set)
    for _, row in isar_filtered.iterrows():
        gene = row['geneName']
        mirna = row['mirnaName']
        if gene in gene_names:
            gene_to_mirnas[gene].add(mirna)

    gene_instances = defaultdict(list)
    for _, row in network_df.iterrows():
        for role in ['source', 'target']:
            gene = row[f'{role}_name']
            if gene in gene_to_mirnas:
                x = float(row[f'{role}_x'])
                y = float(row[f'{role}_y'])
                gene_instances[gene].append({
                    'id': row[f'{role}_id'],
                    'type': row[f'{role}_type'],
                    'x': x,
                    'y': y
                })

    edges = []
    radius = 70
    angle_total = 180

    for gene, mirnas in gene_to_mirnas.items():
        if gene not in gene_instances:
            continue
        instances = gene_instances[gene]
        info = instances[1] if len(instances) > 1 else instances[0]
        gene_x, gene_y = info['x'], info['y']
        angle_step = angle_total / max(len(mirnas) - 1, 1)
        for i, mirna in enumerate(sorted(mirnas)):
            angle_rad = math.radians(i * angle_step)
            mirna_x = gene_x + radius * math.cos(angle_rad)
            mirna_y = gene_y + radius * math.sin(angle_rad)
            mirna_clean = mirna.replace("hsa-", "")
            edges.append({
                'source_id': f"{mirna}_{gene}", 'source_name': mirna_clean, 'source_type': 'miRNA',
                'source_x': mirna_x, 'source_y': mirna_y,
                'target_id': info['id'], 'target_name': gene,
                'target_type': info['type'], 'target_x': gene_x, 'target_y': gene_y,
                'relation_type': 'miprel', 'relation_subtypes': 'inhibition'
            })

    return pd.DataFrame(edges)

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: python kegg_mirna_network.py <pathway_id>")
        sys.exit(1)

    pid = sys.argv[1]
    print(f"processing KEGG pathway: {pid}")

    network_df = parse_kegg_to_dataframe(pid)
    mirna_df = add_supported_mirnas(network_df)

    final_df = pd.concat([network_df, mirna_df], ignore_index=True)

    out_path = os.path.join(output_dir, f"{pid}_xy.tsv")
    final_df.to_csv(out_path, sep='\t', index=False)
    print(f"saved final network with supported miRNAs to: {out_path}")
