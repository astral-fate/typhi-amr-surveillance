"""Plot publication-ready annotated core-genome ML phylogeny + GenoTyphi lineage
+ plasmid replicon matrix (Fig10_phylo_ndm_xdr.pdf / .png) for the 98 S. Typhi
assemblies (32 bla_NDM + 50 XDR + 15 non-XDR ESBL + CT18 reference).

Inputs:
  results/phylo/ska/typhi_ml.treefile
  results/tables/T13_ndm_xdr_plasmids_lineages.csv
Outputs:
  results/figures/Fig10_phylo_ndm_xdr.pdf / .png
  manuscript/arxiv/figures/Fig10_phylo_ndm_xdr.pdf
"""
import os
import re
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from style import AXIS, CAT, GRID, INK, INK2, MUTED, apply_style, savefig

TREE_PATH = os.path.join(ROOT, "results", "phylo", "ska", "typhi_ml.treefile")
META_PATH = os.path.join(ROOT, "results", "tables", "T13_ndm_xdr_plasmids_lineages.csv")
FIG_DIR = os.path.join(ROOT, "results", "figures")
ARXIV_FIG = os.path.join(ROOT, "manuscript", "arxiv", "figures")
os.makedirs(FIG_DIR, exist_ok=True)
apply_style()


# ---- Minimal Newick parser + outgroup rerooter + ladderizer -----------------
class Node:
    def __init__(self, name="", length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None
        self.bootstrap = None

    def is_leaf(self):
        return len(self.children) == 0


def parse_newick(s):
    s = s.strip().rstrip(";")
    tokens = re.findall(r"\(|\)|,|[^(),]+", s)
    root = Node()
    curr = root
    for tok in tokens:
        if tok == "(":
            child = Node()
            child.parent = curr
            curr.children.append(child)
            curr = child
        elif tok == ",":
            parent = curr.parent
            child = Node()
            child.parent = parent
            parent.children.append(child)
            curr = child
        elif tok == ")":
            curr = curr.parent
        else:
            if ":" in tok:
                label, bl = tok.split(":", 1)
                curr.length = float(bl)
            else:
                label = tok
            label = label.strip()
            if curr.is_leaf():
                curr.name = label
            else:
                try:
                    curr.bootstrap = float(label)
                except ValueError:
                    curr.name = label
    return root


def find_leaf(node, target):
    if node.is_leaf():
        return node if node.name == target else None
    for c in node.children:
        res = find_leaf(c, target)
        if res is not None:
            return res
    return None


def reroot_at_outgroup(root, outgroup_name):
    og = find_leaf(root, outgroup_name)
    if og is None or og.parent is None:
        return root
    # Rebuild undirected adjacency
    adj = {}
    def add_edges(u):
        adj.setdefault(u, [])
        for v in u.children:
            adj.setdefault(v, [])
            adj[u].append((v, v.length, v.bootstrap))
            adj[v].append((u, v.length, u.bootstrap))
            add_edges(v)
    add_edges(root)

    # Split edge between og and its neighbor
    nbr, bl, _ = adj[og][0]
    new_root = Node(name="root", length=0.0)
    og_node = Node(name=og.name, length=bl / 2.0)
    og_node.parent = new_root
    new_root.children.append(og_node)

    def build_dir(u, prev, edge_len, boot):
        n = Node(name=u.name, length=edge_len)
        n.bootstrap = boot
        for v, w, b in adj[u]:
            if v is prev or (u is nbr and v is og):
                continue
            ch = build_dir(v, u, w, b)
            ch.parent = n
            n.children.append(ch)
        return n

    other = build_dir(nbr, og, bl / 2.0, None)
    other.parent = new_root
    new_root.children.append(other)
    # Collapse degree-2 internal nodes
    def collapse(u):
        u.children = [collapse(c) for c in u.children]
        if not u.is_leaf() and len(u.children) == 1 and u is not new_root:
            c = u.children[0]
            c.length += u.length
            return c
        return u
    return collapse(new_root)


def count_leaves(u):
    if u.is_leaf():
        return 1
    return sum(count_leaves(c) for c in u.children)


def ladderize(u):
    for c in u.children:
        ladderize(c)
    u.children.sort(key=count_leaves)


def layout(root):
    coords = {}
    leaf_order = []
    y_counter = [0]

    def dfs(u, x):
        if u.is_leaf():
            y = y_counter[0]
            y_counter[0] += 1
            coords[u] = (x, y)
            leaf_order.append(u.name)
            return y
        ys = [dfs(c, x + c.length) for c in u.children]
        y = float(np.mean(ys))
        coords[u] = (x, y)
        return y

    dfs(root, 0.0)
    return coords, leaf_order


def main():
    meta = pd.read_csv(META_PATH).set_index("asm_acc")
    tree = parse_newick(open(TREE_PATH, encoding="utf-8").read())
    tree = reroot_at_outgroup(tree, "GCA_000195995.1")
    ladderize(tree)
    coords, leaf_order = layout(tree)
    n_leaves = len(leaf_order)

    fig = plt.figure(figsize=(11.5, 9.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.04)
    ax_t = fig.add_subplot(gs[0])
    ax_m = fig.add_subplot(gs[1], sharey=ax_t)

    # Colors
    grp_colors = {
        "Carbapenemase": "#e34948",   # red
        "XDR": "#2a78d6",             # blue
        "ESBL_nonXDR": "#eda100",     # amber
        "Reference_CT18": "#52514e",  # dark grey
    }
    lin_colors = {
        "4.3.1.1": "#e34948",
        "4.3.1.1.P1": "#2a78d6",
        "4.3.1.2": "#1baf7a",
        "3.2.1": "#52514e",
    }

    # Draw tree branches
    def draw_node(u):
        ux, uy = coords[u]
        if not u.is_leaf():
            ys = [coords[c][1] for c in u.children]
            ax_t.plot([ux, ux], [min(ys), max(ys)], color=INK2, lw=0.8, zorder=2)
            for c in u.children:
                cx, cy = coords[c]
                ax_t.plot([ux, cx], [cy, cy], color=INK2, lw=0.8, zorder=2)
                draw_node(c)
            if u.bootstrap is not None and u.bootstrap >= 90 and ux > 0:
                ax_t.scatter([ux], [uy], s=10, color=INK, zorder=4)
        else:
            grp = meta.loc[u.name, "phylo_group"] if u.name in meta.index else "Other"
            ax_t.scatter([ux], [uy], s=22, color=grp_colors.get(grp, MUTED), zorder=5, edgecolors="white", linewidths=0.3)

    draw_node(tree)

    max_x = max(x for x, _ in coords.values())
    ax_t.set_xlim(-max_x * 0.03, max_x * 1.08)
    ax_t.set_ylim(-1.5, n_leaves + 0.5)
    ax_t.invert_yaxis()
    ax_t.grid(False)
    for sp in ("top", "right", "left", "bottom"):
        ax_t.spines[sp].set_visible(False)
    ax_t.set_xticks([])
    ax_t.set_yticks([])

    # Scale bar
    bar_len = 0.0005
    ax_t.plot([0, bar_len], [n_leaves - 0.5, n_leaves - 0.5], color=INK, lw=1.6)
    ax_t.text(bar_len / 2, n_leaves + 0.3, "0.0005 subst/site", ha="center", va="top", fontsize=8, color=INK2)
    ax_t.set_title("A. Core-genome ML phylogeny (n = 98; CT18-rooted)", loc="left", fontsize=10.5, fontweight="bold", pad=44)

    # Metadata & plasmid matrix panel
    cols = ["Group", "Lineage", "India", "Pakistan", "IncX3", "IncY", "IncFIB(K)", "IncQ1", "IncX1/X10"]
    n_cols = len(cols)
    ax_m.set_xlim(-0.5, n_cols - 0.5)
    ax_m.grid(False)
    for sp in ("top", "right", "left", "bottom"):
        ax_m.spines[sp].set_visible(False)
    ax_m.set_yticks([])
    ax_m.set_xticks(range(n_cols))
    ax_m.set_xticklabels(cols, rotation=45, ha="left", fontsize=8.5, color=INK)
    ax_m.xaxis.tick_top()
    ax_m.tick_params(axis="x", length=0, pad=2)

    for y, acc in enumerate(leaf_order):
        if acc not in meta.index:
            continue
        r = meta.loc[acc]
        grp = str(r["phylo_group"])
        lin = str(r["genotyphi"])
        cty = str(r["country"])
        reps = str(r["plasmid_replicons"])

        # Col 0: Resistance group
        ax_m.add_patch(mpatches.Rectangle((-0.44, y - 0.42), 0.88, 0.84, facecolor=grp_colors.get(grp, "#eee"), edgecolor="none"))
        # Col 1: GenoTyphi lineage
        ax_m.add_patch(mpatches.Rectangle((0.56, y - 0.42), 0.88, 0.84, facecolor=lin_colors.get(lin, "#ccc"), edgecolor="none"))
        # Binary presence tiles
        flags = [
            cty == "India",
            cty == "Pakistan",
            "IncX3" in reps,
            "IncY" in reps,
            "IncFIB(K)" in reps,
            "IncQ1" in reps,
            ("IncX1_" in reps or "IncX10" in reps),
        ]
        tile_colors = ["#6250d6", "#008300", "#e34948", "#2a78d6", "#eb6834", "#5c9ce6", "#1baf7a"]
        for j, (flag, tc) in enumerate(zip(flags, tile_colors), start=2):
            fc = tc if flag else "#f1f0eb"
            ax_m.add_patch(mpatches.Rectangle((j - 0.44, y - 0.42), 0.88, 0.84, facecolor=fc, edgecolor="none"))

    ax_m.set_title("B. Lineage, origin & plasmid replicons", loc="left", fontsize=10.5, fontweight="bold", pad=44)

    # Compact legend below figure
    leg_handles = [
        mpatches.Patch(color=grp_colors["Carbapenemase"], label="Carbapenemase (blaNDM, n=32) / IncX3 / 4.3.1.1"),
        mpatches.Patch(color=grp_colors["XDR"], label="XDR (n=50) / IncY / 4.3.1.1.P1"),
        mpatches.Patch(color=grp_colors["ESBL_nonXDR"], label="Non-XDR ESBL (n=15)"),
        mpatches.Patch(color=lin_colors["4.3.1.2"], label="Lineage 4.3.1.2 / IncX1/X10"),
        mpatches.Patch(color="#eb6834", label="IncFIB(K)"),
        mpatches.Patch(color="#6250d6", label="India"),
        mpatches.Patch(color="#008300", label="Pakistan"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=INK, markersize=5, label="UFBoot >= 90%"),
    ]
    fig.legend(handles=leg_handles, loc="lower center", ncol=3, frameon=False, fontsize=8.3, bbox_to_anchor=(0.5, -0.02))

    savefig(fig, FIG_DIR, "Fig10_phylo_ndm_xdr")
    shutil.copy2(os.path.join(FIG_DIR, "Fig10_phylo_ndm_xdr.pdf"), os.path.join(ARXIV_FIG, "Fig10_phylo_ndm_xdr.pdf"))
    print("Saved Fig10_phylo_ndm_xdr.pdf/.png and copied to manuscript/arxiv/figures/")


if __name__ == "__main__":
    main()
