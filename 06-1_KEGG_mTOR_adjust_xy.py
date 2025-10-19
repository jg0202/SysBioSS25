import pandas as pd
from pathlib import Path

path = "results/networks/hsa04150_xy.tsv"

df = pd.read_csv(path, sep='\t')

df = df.replace('107080638...', 'TBC1D7')
df = df.replace('P3R3URF-PIK3R3', 'PIK3')
df = df.replace('PRKAA1', 'AMPK')

df = df[
    ~df['source_name'].isin(['SLC7A5', 'SLC7A2']) &
    ~df['target_name'].isin(['SLC7A5', 'SLC7A2']) &
    ~df['source_name'].isin(['C00123', 'C00062']) &
    ~df['target_name'].isin(['C00123', 'C00062'])
]

def offset_node_position(df, source_name, target_name, dx_source=0, dy_source=0, dx_target=0, dy_target=0):
    mask = (df['source_name'] == source_name) & (df['target_name'] == target_name)
    df.loc[mask, 'source_x'] = df.loc[mask, 'source_x'].astype(float) + dx_source
    df.loc[mask, 'source_y'] = df.loc[mask, 'source_y'].astype(float) + dy_source
    df.loc[mask, 'target_x'] = df.loc[mask, 'target_x'].astype(float) + dx_target
    df.loc[mask, 'target_y'] = df.loc[mask, 'target_y'].astype(float) + dy_target
    return df

offset_node_position(df, 'miR-484', 'RHEB', dx_source=-70, dy_source=40)
offset_node_position(df, 'miR-107', 'IKBKB', dx_source=-140, dy_source=50)
offset_node_position(df, 'miR-107', 'IGF1R', dy_source=70)
offset_node_position(df, 'miR-484', 'IGF1R', dy_source=70)
offset_node_position(df, 'miR-654-5p', 'GRB2', dx_source=-70, dy_source=-50)
offset_node_position(df, 'miR-107', 'IRS1', dy_source=50)
offset_node_position(df, 'miR-484', 'RRAGD', dx_source=140, dy_source=30)
offset_node_position(df, 'miR-484', 'EIF4B', dx_source=140, dy_source=30)
offset_node_position(df, 'miR-507', 'RPS6KB1', dx_source=-70, dy_source=50)
offset_node_position(df, 'miR-507', 'GRB10', dx_source=140, dy_source=-40)
offset_node_position(df, 'miR-484', 'GRB10', dx_source=70, dy_source=-33)
offset_node_position(df, 'miR-103a-3p', 'CLIP1', dx_source=-70, dy_source=-50)
offset_node_position(df, 'miR-484', 'ULK1', dx_source=140, dy_source=-37)
offset_node_position(df, 'miR-107', 'CAB39', dx_source=70, dy_source=-50)
offset_node_position(df, 'miR-455-5p', 'CAB39', dx_source=140, dy_source=-20)
offset_node_position(df, 'miR-4473', 'PTEN', dx_source=140, dy_source=10)
offset_node_position(df, 'miR-20a-3p', 'PTEN', dy_source=-10)

def offset_node_by_name(df, node_name, dx=0, dy=0):
    mask_source = df['source_name'] == node_name
    df.loc[mask_source, 'source_x'] = df.loc[mask_source, 'source_x'].astype(float) + dx
    df.loc[mask_source, 'source_y'] = df.loc[mask_source, 'source_y'].astype(float) + dy
    mask_target = df['target_name'] == node_name
    df.loc[mask_target, 'target_x'] = df.loc[mask_target, 'target_x'].astype(float) + dx
    df.loc[mask_target, 'target_y'] = df.loc[mask_target, 'target_y'].astype(float) + dy
    return df

offset_node_by_name(df, 'STRADB', dx=8)
offset_node_by_name(df, 'CAB39', dx=-8)
offset_node_by_name(df, 'DEPTOR', dx=-40, dy=-10)
offset_node_by_name(df, 'MLST8', dx=22, dy=95)
offset_node_by_name(df, 'TELO2', dx=-30, dy=71)
offset_node_by_name(df, 'TTI1', dx=-80, dy=47)
offset_node_by_name(df, 'RPTOR', dy=102)
offset_node_by_name(df, 'AKT1S1', dy=-5)
offset_node_by_name(df, 'PRR5', dy=-9)
offset_node_by_name(df, 'RICTOR', dy=52)
offset_node_by_name(df, 'MAPKAP1', dy=112)
offset_node_by_name(df, 'CHUK', dx=-10)

input_path = Path(path)
output_filename = input_path.stem + "_adjusted" + input_path.suffix
output_path = input_path.parent / output_filename
df.to_csv(output_path, sep='\t', index=False)

print(f"Modified file saved to: {output_path}")
