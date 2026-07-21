#!/usr/bin/env python3
"""
Build heatmap_data.json for the interactive 2-page heatmap web viewer
(similarity + coverage) from per-pair PAF statistics.

Aggregates all heatmap_build/stats/chunk_*.tsv files into a single
heatmap_web/heatmap_data.json. Works on partial input (only some chunks
present) and is safe to simply re-run later once all chunks exist.

Adapted from heatmap_build/reference/export_heatmap_data.py.

Use the interpreter: /opt/apps/python/3.12.11/bin/python3
"""

import csv
import glob
import json
import os
import sys
import argparse

import numpy as np
from Bio import Phylo

# --- Project root: this script lives in <root>/heatmap_build/ ---
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(SCRIPT_DIR)

# --- Optional args: stats_dir, output_path ---
parser = argparse.ArgumentParser()
parser.add_argument(
    "stats_dir",
    nargs="?",
    default=os.path.join(PROJECT_ROOT, "heatmap_build", "stats"),
)
parser.add_argument(
    "output_path",
    nargs="?",
    default=os.path.join(PROJECT_ROOT, "heatmap_web", "heatmap_data.json"),
)
parser.add_argument(
    "--blank-similarity",
    action="store_true",
    help="Publish Coverage while leaving every Similarity matrix cell null.",
)
args = parser.parse_args()
stats_dir = args.stats_dir
output_path = args.output_path

if not os.path.isabs(stats_dir):
    stats_dir = os.path.join(PROJECT_ROOT, stats_dir)
if not os.path.isabs(output_path):
    output_path = os.path.join(PROJECT_ROOT, output_path)

SAMPLE_TXT = os.path.join(PROJECT_ROOT, "sample.txt")
TREE_NWK = os.path.join(PROJECT_ROOT, "tree.nwk")
INFO_TXT = os.path.join(PROJECT_ROOT, "VGP_phase1.info.txt")

# ---------------------------------------------------------------------------
# 1. Build accession -> species mapping
# ---------------------------------------------------------------------------
acc_to_species = {}
with open(SAMPLE_TXT, "r") as f:
    reader = csv.reader(f, delimiter="\t")
    next(reader)
    for row in reader:
        if len(row) < 3:
            continue
        species = row[0].strip().replace(" ", "_")
        acc_to_species[row[1].strip()] = species
        acc_to_species[row[2].strip()] = species

sample_to_tree_renames = {"Lepidogalaxias_salamandroides": "Melanonus_zugmayeri"}
for acc, sp in list(acc_to_species.items()):
    if sp in sample_to_tree_renames:
        acc_to_species[acc] = sample_to_tree_renames[sp]

# ---------------------------------------------------------------------------
# 2. Read tree and get leaf order
# ---------------------------------------------------------------------------
tree = Phylo.read(TREE_NWK, "newick")
leaf_order = [c.name for c in tree.get_terminals()]
n = len(leaf_order)
species_to_idx = {sp: i for i, sp in enumerate(leaf_order)}
for sp in leaf_order:
    stripped = sp.rstrip("_")
    if stripped != sp and stripped not in species_to_idx:
        species_to_idx[stripped] = species_to_idx[sp]

# ---------------------------------------------------------------------------
# 3. Parse all stats chunk_*.tsv -> similarity + coverage matrices
#    Columns (13, tab-separated):
#      filename query_acc target_acc query_size query_covered query_frac
#      target_size target_covered target_frac intersection union jaccard
#      est_identity
# ---------------------------------------------------------------------------
S = np.full((n, n), np.nan)   # similarity (symmetric, weighted jaccard)
C = np.full((n, n), np.nan)   # coverage (directional)

chunk_files = sorted(glob.glob(os.path.join(stats_dir, "chunk_*.tsv")))
rows_read = 0
rows_skipped = 0

for cf in chunk_files:
    with open(cf, "r") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 13:
                rows_skipped += 1   # malformed/truncated row — count it
                continue
            if parts[0] == "filename" or parts[1] == "query_acc":
                continue  # header row, if any
            query_acc = parts[1].strip()
            target_acc = parts[2].strip()
            try:
                query_frac = float(parts[5])
                target_frac = float(parts[8])
                jaccard = float(parts[11])
            except ValueError:
                rows_skipped += 1
                continue
            qsp = acc_to_species.get(query_acc)
            tsp = acc_to_species.get(target_acc)
            if qsp is None or tsp is None:
                rows_skipped += 1
                continue
            qi = species_to_idx.get(qsp)
            ti = species_to_idx.get(tsp)
            if qi is None or ti is None:
                rows_skipped += 1
                continue
            rows_read += 1
            # Similarity matrix (symmetric)
            S[qi, ti] = jaccard
            S[ti, qi] = jaccard
            # Coverage matrix (directional)
            C[qi, ti] = query_frac
            C[ti, qi] = target_frac

# Similarity may intentionally remain unpublished while its source calculation
# is still running. Coverage remains available from the same validated rows.
if args.blank_similarity:
    S[:] = np.nan

# Diagonals
for i in range(n):
    if not args.blank_similarity:
        S[i, i] = 1.0
    C[i, i] = 1.0

# ---------------------------------------------------------------------------
# 4. vmin / vmax in log10 space, off-diagonal finite strictly-positive values
# ---------------------------------------------------------------------------
def compute_vmin_vmax(matrix):
    m = matrix.copy()
    off = ~np.eye(n, dtype=bool)
    vals = m[off]
    vals = vals[np.isfinite(vals) & (vals > 0)]
    if vals.size == 0:
        return 0.0, 0.0
    log_vals = np.log10(vals)
    vmin = float(np.percentile(log_vals, 1))
    vmax = float(np.percentile(log_vals, 99))
    return round(vmin, 4), round(vmax, 4)

s_vmin, s_vmax = compute_vmin_vmax(S)
c_vmin, c_vmax = compute_vmin_vmax(C)

# ---------------------------------------------------------------------------
# 5. Clade definitions
# ---------------------------------------------------------------------------
clade_defs = [
    ("Mammalia",       "Globicephala_melas",          "Tachyglossus_aculeatus"),
    ("Aves",           "Melospiza_georgiana",          "Struthio_camelus_australis"),
    ("Crocodilia",     "Alligator_mississippiensis",   "Gavialis_gangeticus"),
    ("Testudines",     "Lepidochelys_olivacea",        "Podocnemis_expansa"),
    ("Lepidosauria",   "Podarcis_erhardii",            "Dibamus_smithi"),
    ("Amphibia",       "Anomaloglossus_baeobatrachus", "Rhinatrema_bivittatum"),
    ("Actinopterygii", "Acanthopagrus_schlegelii",     "Erpetoichthys_calabaricus"),
    ("Chondrichthyes", "Carcharodon_carcharias",       "Hydrolagus_colliei"),
    ("Cyclostomata",   "Petromyzon_marinus",           "Myxine_glutinosa"),
    ("Tunicata",       "Trididemnum_clinides",         "Thalia_democratica"),
    ("Cephalochordata","Branchiostoma_lanceolatum",    "Branchiostoma_belcheri"),
    ("Ambulacraria",   "Asterias_rubens",              "Balanoglossus_misakiensis"),
]
singleton_clades = {
    "Latimeria_chalumnae": "Sarcopterygii",
    "Protopterus_annectens": "Sarcopterygii",
}

leaf_name_set = {c.name: c for c in tree.get_terminals()}
species_clade = {}
for sp, clade_name in singleton_clades.items():
    species_clade[sp] = clade_name
for clade_name, sp1, sp2 in clade_defs:
    t1 = leaf_name_set.get(sp1)
    t2 = leaf_name_set.get(sp2)
    if t1 is None or t2 is None:
        continue
    mrca = tree.common_ancestor(t1, t2)
    for leaf in mrca.get_terminals():
        if leaf.name not in species_clade:
            species_clade[leaf.name] = clade_name
for sp in leaf_order:
    if sp not in species_clade:
        species_clade[sp] = "Other"

clade_colors = {
    "Mammalia":        "#E64B35",
    "Aves":            "#4DBBD5",
    "Crocodilia":      "#3C5488",
    "Testudines":      "#00A087",
    "Lepidosauria":    "#F39B7F",
    "Amphibia":        "#8491B4",
    "Sarcopterygii":   "#91D1C2",
    "Actinopterygii":  "#B09C85",
    "Chondrichthyes":  "#7E6148",
    "Cyclostomata":    "#DC0000",
    "Tunicata":        "#FCCDE5",
    "Cephalochordata": "#BC80BD",
    "Ambulacraria":    "#CCEBC5",
    "Other":           "#CCCCCC",
}

clade_ranges = {}
for i, sp in enumerate(leaf_order):
    c = species_clade[sp]
    if c not in clade_ranges:
        clade_ranges[c] = [i, i]
    else:
        clade_ranges[c][1] = i

# ---------------------------------------------------------------------------
# 6. Cladogram lines
# ---------------------------------------------------------------------------
def compute_node_depth(clade, depth=0):
    result = {id(clade): depth}
    for child in clade.clades:
        result.update(compute_node_depth(child, depth + 1))
    return result

node_depths = compute_node_depth(tree.root)
max_depth = max(node_depths.values())

def build_tree_lines(clade, leaf_y, depth=0):
    lines = []
    x_this = depth / max_depth
    if clade.is_terminal():
        y = leaf_y[clade.name]
        c = species_clade.get(clade.name, "Other")
        color = clade_colors.get(c, "#888888")
        lines.append([round(x_this, 5), round(y, 2), 1.0, round(y, 2), color])
        return lines, y
    child_ys = []
    for child in clade.clades:
        child_lines, cy = build_tree_lines(child, leaf_y, depth + 1)
        lines.extend(child_lines)
        child_ys.append(cy)
    y_mid = (child_ys[0] + child_ys[-1]) / 2.0
    leaves = [l.name for l in clade.get_terminals()]
    clades_set = set(species_clade.get(l, "Other") for l in leaves)
    node_color = clade_colors.get(clades_set.pop(), "#888888") if len(clades_set) == 1 else "#888888"
    x_child = round((depth + 1) / max_depth, 5)
    lines.append([round(x_this, 5), round(y_mid, 2), x_child, round(y_mid, 2), node_color])
    lines.append([x_child, round(child_ys[0], 2), x_child, round(child_ys[-1], 2), node_color])
    return lines, y_mid

leaf_y = {leaf_order[i]: n - 0.5 - i for i in range(n)}
tree_lines, _ = build_tree_lines(tree.root, leaf_y)

# ---------------------------------------------------------------------------
# 7. Common names (best-effort from VGP_phase1.info.txt)
# ---------------------------------------------------------------------------
common_name_map = {}
if os.path.exists(INFO_TXT):
    with open(INFO_TXT, "r") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if header:
            try:
                sci_col = header.index("Scientific Name")
            except ValueError:
                sci_col = None
            try:
                eng_col = header.index("English Name")
            except ValueError:
                eng_col = None
            if sci_col is not None and eng_col is not None:
                for row in reader:
                    if len(row) <= max(sci_col, eng_col):
                        continue
                    sci = row[sci_col].strip().replace(" ", "_")
                    eng = row[eng_col].strip()
                    if sci and eng:
                        common_name_map[sci] = eng

common_names = []
for sp in leaf_order:
    name = common_name_map.get(sp, "")
    if not name:
        name = common_name_map.get(sp.rstrip("_"), "")
    common_names.append(name)

# ---------------------------------------------------------------------------
# 8. Species accession map
# ---------------------------------------------------------------------------
species_to_acc = {}
with open(SAMPLE_TXT, "r") as f:
    reader = csv.reader(f, delimiter="\t")
    next(reader)
    for row in reader:
        if len(row) < 3:
            continue
        species = row[0].strip().replace(" ", "_")
        if species in sample_to_tree_renames:
            species = sample_to_tree_renames[species]
        if species in species_to_idx:
            species_to_acc[species] = [row[1].strip(), row[2].strip()]

# ---------------------------------------------------------------------------
# 9. Clade name array and per-species clade index
# ---------------------------------------------------------------------------
clade_names = list(clade_colors.keys())
clade_idx_map = {c: i for i, c in enumerate(clade_names)}
species_clade_indices = [clade_idx_map[species_clade[sp]] for sp in leaf_order]

# ---------------------------------------------------------------------------
# 10. Flatten matrices (row-major, index i*n+j; round floats, null for NaN)
# ---------------------------------------------------------------------------
def flatten(matrix):
    flat = []
    filled = 0
    for i in range(n):
        for j in range(n):
            v = matrix[i, j]
            if np.isnan(v):
                flat.append(None)
            else:
                flat.append(round(float(v), 7))
                filled += 1
    return flat, filled

s_flat, s_filled = flatten(S)
c_flat, c_filled = flatten(C)

# ---------------------------------------------------------------------------
# 11. Assemble output
# ---------------------------------------------------------------------------
data = {
    "n": n,
    "leafOrder": leaf_order,
    "commonNames": common_names,
    "cladeNames": clade_names,
    "cladeColors": [clade_colors[c] for c in clade_names],
    "speciesCladeIdx": species_clade_indices,
    "cladeRanges": clade_ranges,
    "treeLines": tree_lines,
    "speciesToAcc": species_to_acc,
    "pages": [
        {
            "key": "similarity",
            "label": "Similarity (Weighted Jaccard)",
            "labelZh": "相似性",
            "colorTransform": "log10",
            "vmin": s_vmin,
            "vmax": s_vmax,
            "matrix": s_flat,
        },
        {
            "key": "coverage",
            "label": "Coverage",
            "labelZh": "覆盖度",
            "colorTransform": "log10",
            "vmin": c_vmin,
            "vmax": c_vmax,
            "matrix": c_flat,
        },
    ],
}

out_dir = os.path.dirname(output_path)
if out_dir:
    os.makedirs(out_dir, exist_ok=True)
with open(output_path, "w") as f:
    json.dump(data, f, separators=(",", ":"))

# ---------------------------------------------------------------------------
# 12. Summary
# ---------------------------------------------------------------------------
size_mb = os.path.getsize(output_path) / 1024 / 1024
print("=== build_heatmap_json.py summary ===")
print(f"stats dir            : {stats_dir}")
print(f"chunk files found    : {len(chunk_files)}")
print(f"species (tree leaves): n = {n}")
print(f"stats rows read      : {rows_read}")
print(f"stats rows skipped   : {rows_skipped}")
print(f"similarity filled    : {s_filled} / {n*n} cells  vmin={s_vmin} vmax={s_vmax}")
print(f"coverage   filled    : {c_filled} / {n*n} cells  vmin={c_vmin} vmax={c_vmax}")
print(f"output file          : {output_path}")
print(f"output size          : {size_mb:.2f} MB")
