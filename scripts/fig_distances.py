"""Normalised Robinson-Foulds distances between the six summary trees (lower triangle).

usage: python scripts/fig_distances.py      # after 10_compare_trees.R
output: figures/rf_distances.png
"""
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

from style import INK, plt, save

rf = pd.read_csv("results/rf_distances.tsv", sep="\t")
names = list(dict.fromkeys(list(rf.tree1) + list(rf.tree2)))
label = {n: n.replace("_", " ") for n in names}
colours = LinearSegmentedColormap.from_list("rf", ["#4DAC26", "#f2f0f4", "#9B62B8"])

fig, ax = plt.subplots(figsize=(8.5, 7))
for _, r in rf.iterrows():
    row, col = names.index(r.tree2), names.index(r.tree1)
    ax.add_patch(plt.Rectangle((col + 0.03, row + 0.03), 0.94, 0.94,
                               color=colours(r.rf_normalised / 0.3), lw=0))
    ax.text(col + 0.5, row + 0.5, f"{r.rf_normalised:.2f}", ha="center", va="center",
            fontsize=15, fontweight="bold", color=INK)

n = len(names)
ax.set_xlim(0, n - 1)
ax.set_ylim(n, 1)
ax.set_xticks([i + 0.5 for i in range(n - 1)], [label[x] for x in names[:-1]], rotation=35, ha="right")
ax.set_yticks([i + 0.5 for i in range(1, n)], [label[x] for x in names[1:]])
ax.tick_params(length=0)
ax.grid(False)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.set_title("Robinson-Foulds distance / 44   (0 = same tree, 1 = no shared split)",
             fontweight="normal")
save(fig, "figures/rf_distances.png")
