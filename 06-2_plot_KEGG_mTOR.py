import csv
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

def plot_network_from_tsv(tsv_path):
    rect_width, rect_height = 42, 15

    nodes = []
    id_to_positions = {}
    id_to_names = {}
    id_to_types = {}
    edges = []

    with open(tsv_path, newline='') as f:
        reader = csv.reader(f, delimiter='\t')
        for row in reader:
            if row[0].lower() == "source_id":
                continue

            (src_id, src_name, src_type, src_x, src_y,
             tgt_id, tgt_name, tgt_type, tgt_x, tgt_y,
             rel_type, rel_subtypes) = row

            src_x, src_y = float(src_x), float(src_y)
            tgt_x, tgt_y = float(tgt_x), float(tgt_y)

            nodes.append({'id': src_id, 'name': src_name, 'type': src_type, 'pos': (src_x, src_y)})
            id_to_positions.setdefault(src_id, []).append((src_x, src_y))
            id_to_names.setdefault(src_id, set()).add(src_name)
            id_to_types[src_id] = src_type.lower()

            nodes.append({'id': tgt_id, 'name': tgt_name, 'type': tgt_type, 'pos': (tgt_x, tgt_y)})
            id_to_positions.setdefault(tgt_id, []).append((tgt_x, tgt_y))
            id_to_names.setdefault(tgt_id, set()).add(tgt_name)
            id_to_types[tgt_id] = tgt_type.lower()

            edges.append({
                'src_id': src_id, 'src_x': src_x, 'src_y': src_y, 'src_type': src_type.lower(),
                'tgt_id': tgt_id, 'tgt_x': tgt_x, 'tgt_y': tgt_y, 'tgt_type': tgt_type.lower(),
                'rel_type': rel_type, 'rel_subtypes': rel_subtypes
            })

    mirna_regulated_genes = {e['tgt_id'] for e in edges if e['src_type'] == 'mirna' and e['tgt_type'] == 'gene'}

    id_draw_positions = {}
    for node_id, positions in id_to_positions.items():
        if len(id_to_names[node_id]) > 1:
            xs, ys = zip(*positions)
            id_draw_positions[node_id] = (sum(xs) / len(xs), sum(ys) / len(ys))
        else:
            id_draw_positions[node_id] = positions[0]

    all_y = [n['pos'][1] for n in nodes]
    min_y, max_y = min(all_y), max(all_y)

    def flip_y(y):
        return max_y + min_y - y

    for node in nodes:
        x, y = node['pos']
        node['pos'] = (x, flip_y(y))

    for node_id in id_draw_positions:
        x, y = id_draw_positions[node_id]
        id_draw_positions[node_id] = (x, flip_y(y))

    for edge in edges:
        edge['src_y'] = flip_y(edge['src_y'])
        edge['tgt_y'] = flip_y(edge['tgt_y'])

    def get_edge_style(subtypes):
        s = subtypes.lower() if subtypes else ""
        if 'activation' in s:
            return "->"
        elif 'inhibition' in s:
            return "-|>"
        elif 'binding/association' in s:
            return "-"
        return "->"

    def get_edge_color(subtypes):
        s = subtypes.lower() if subtypes else ""
        if "binding/association" in s:
            return "blue"
        elif "activation" in s:
            return "green"
        elif "inhibition" in s:
            return "red"
        return "black"

    fig, ax = plt.subplots(figsize=(12, 9))

    # Rectangles
    rects = [
        ((650, 330), (875, 495), "mTORC1"),
        ((650, 100), (875, 265), "mTORC2")
    ]

    for (x1, y1), (x2, y2), label in rects:
        rect = patches.Rectangle((x1, y1), x2 - x1, y2 - y1,
                                 linewidth=2, edgecolor='gray', facecolor='lightgray', alpha=0.7)
        ax.add_patch(rect)
        ax.text((x1 + x2)/2, y1 - 10, label, ha='center', va='top', fontsize=8, color='gray', fontweight='heavy')

    ax.set_aspect('equal')

    def get_rect_line_intersection(cx, cy, w, h, dx, dy, padding=7):
        half_w, half_h = w / 2, h / 2
        tx = float('inf') if dx == 0 else half_w / abs(dx)
        ty = float('inf') if dy == 0 else half_h / abs(dy)
        t = min(tx, ty) + padding
        return cx + dx * t, cy + dy * t

    for edge in edges:
        if edge['src_type'] == 'mirna':
            x1, y1 = edge['src_x'], edge['src_y']
            x2, y2 = edge['tgt_x'], edge['tgt_y']
        else:
            if edge['src_id'] not in id_draw_positions or edge['tgt_id'] not in id_draw_positions:
                continue
            x1, y1 = id_draw_positions[edge['src_id']]
            x2, y2 = id_draw_positions[edge['tgt_id']]

        dx, dy = x2 - x1, y2 - y1
        dist = np.hypot(dx, dy)
        if dist == 0:
            continue

        ux, uy = dx / dist, dy / dist

        style = get_edge_style(edge['rel_subtypes'])
        padding = 0 if style == "-" else 7

        start_x, start_y = get_rect_line_intersection(x1, y1, rect_width, rect_height, ux, uy, padding)
        end_x, end_y = get_rect_line_intersection(x2, y2, rect_width, rect_height, -ux, -uy, padding)

        color = get_edge_color(edge['rel_subtypes'])

        if style == "-":
            ax.plot([start_x, end_x], [start_y, end_y], color=color, lw=1)
        elif style == "-|>":
            ax.plot([start_x, end_x], [start_y, end_y], color=color, lw=1)
            bar_len = 8
            perp_ux, perp_uy = -uy, ux
            bar_xs = [end_x + perp_ux * bar_len / 2, end_x - perp_ux * bar_len / 2]
            bar_ys = [end_y + perp_uy * bar_len / 2, end_y - perp_uy * bar_len / 2]
            ax.plot(bar_xs, bar_ys, color=color, lw=1)
        else:
            ax.plot([start_x, end_x], [start_y, end_y], color=color, lw=1)
            arrow_len, arrow_w = 4, 4
            base_x = end_x - ux * arrow_len
            base_y = end_y - uy * arrow_len
            perp_ux, perp_uy = -uy, ux
            left_x = base_x + perp_ux * arrow_w / 2
            left_y = base_y + perp_uy * arrow_w / 2
            right_x = base_x - perp_ux * arrow_w / 2
            right_y = base_y - perp_uy * arrow_w / 2
            arrowhead = plt.Polygon([[end_x, end_y], [left_x, left_y], [right_x, right_y]], closed=True, color=color)
            ax.add_patch(arrowhead)

    for node in nodes:
        x, y = node['pos']
        lower_x, lower_y = x - rect_width / 2, y - rect_height / 2
        t = node['type'].lower()
        facecolor = (
            'lightcoral' if t == 'mirna' else
            'salmon' if t == 'coffea_mirna' else
            'lightgreen' if t == 'gene' and node['id'] in mirna_regulated_genes else
            'lightblue'
        )
        rect = patches.Rectangle((lower_x, lower_y), rect_width, rect_height, linewidth=1, edgecolor='black', facecolor=facecolor)
        ax.add_patch(rect)
        ax.text(x, y, node['name'], ha='center', va='center', fontsize=4)

    xs = [n['pos'][0] for n in nodes]
    ys = [n['pos'][1] for n in nodes]
    pad = 50
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.axis('off')

    output_path = "plots/KEGG_mTOR_network.png"
    plt.savefig(output_path, bbox_inches='tight', dpi=300)
    plt.close()

    print(f"plot saved as: {output_path}")

plot_network_from_tsv("results/networks/hsa04150_xy_adjusted.tsv")
