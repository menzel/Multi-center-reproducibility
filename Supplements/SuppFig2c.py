import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import numpy as np
import random
 
from matplotlib.lines import Line2D
from scipy.stats import ranksums
from itertools import combinations
 
meta = pd.read_excel("Manuskript/Supplementary_tables.xlsx",sheet_name='Supp. Table 2 Wet-lab')
qc = pd.read_csv("data/ICA_QC.csv", index_col=[0, 1])
qc = qc.reset_index()
 
qc['is_FFPE'] = qc.apply(lambda x: "FFPE" in x['level_0'], axis=1)
qc = qc.replace(replacement)
qc = qc.merge(meta, left_on='level_1', right_on='Standort', how='inner')
 
qc['unique mapped/total reads'] = ( qc['Number of unique & mapped reads (excl. duplicate marked reads)'] / qc['Total input reads'])
qc['coverage per million reads (CPMR)'] = ( qc['Average alignment coverage over genome'] / (qc['Total input reads'] / 1_000_000))


qc['Family size (Mapped reads/unique mapped reads)'] = ( qc['Mapped reads'] / (qc['Number of unique & mapped reads (excl. duplicate marked reads)']))
 
xs = [
    'unique mapped/total reads',
    'coverage per million reads (CPMR)',
    'Family size (Mapped reads/unique mapped reads)',
    'Uniformity of coverage (PCT > 0.4*mean) over genome',
    'Q30 bases',
]

    #'Estimated read length',
 
ys = ['Fragmentation', 'PCRfree', 'Library Manufacturer']
 
# ── Per-row color palettes (one distinctive palette per y-variable) ──────────
ROW_PALETTES = [
    sns.color_palette("Set2"),       # Fragmentation
    sns.color_palette("Set1"),       # PCRfree
    sns.color_palette("tab10"),      # Company
]
 
# ── Significance helper ───────────────────────────────────────────────────────
def wilcoxon_pvalue(data, groupcol, valuecol):
    """Return a dict of {(cat_a, cat_b): p_value} for all pairs."""
    cats = data[groupcol].dropna().unique()
    results = {}
    for a, b in combinations(cats, 2):
        g1 = data.loc[data[groupcol] == a, valuecol].dropna()
        g2 = data.loc[data[groupcol] == b, valuecol].dropna()
        if len(g1) >= 2 and len(g2) >= 2:
            _, p = ranksums(g1, g2)
            results[(a, b)] = p
    return results
 
 
def significance_label(p):
    if p < 0.001:
        return "***"
    elif p < 0.01:
        return "**"
    elif p < 0.05:
        return "*"
    return "ns"
 
 
def add_median_labels(ax, data, groupcol, valuecol, categories):
    """Print the median value above each median bar in the boxplot."""
    medians = data.groupby(groupcol)[valuecol].median()
    for tick_pos, cat in enumerate(categories):
        if cat in medians:
            med = medians[cat]
            ax.text(
                med, tick_pos,
                f"{med:.4f}".rstrip('0').rstrip('.'),
                ha='left', va='center',
                fontsize=7.5, fontweight='bold', color='#333333',
                bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.7),
            )
 
 
def add_pvalue_brackets(ax, data, groupcol, valuecol, categories, alpha=0.05):
    """
    Draw significance brackets to the right of the boxplots.
    Bracket positions are derived entirely from ax.get_xlim() *after* plotting,
    so they are always in the same coordinate space as the data.
    """
    pvals = wilcoxon_pvalue(data, groupcol, valuecol)
    all_pairs = list(pvals.items())
    if not all_pairs:
        return
    sig_pairs = all_pairs  # show all; significance controls styling
 
    cat_idx = {cat: i for i, cat in enumerate(categories)}
 
    # Use the current xlim as the anchor — this is already in data-x units
    xmin, xmax = ax.get_xlim()
    x_range = xmax - xmin
    step = x_range * 0.10          # spacing between successive brackets
 
    for k, (pair, p) in enumerate(sig_pairs):
        a, b = pair
        if a not in cat_idx or b not in cat_idx:
            continue
        y1, y2 = sorted([cat_idx[a], cat_idx[b]])
 
        # x position of this bracket: starts just beyond current xmax
        bx_inner = xmax + k * step          # short horizontal tick inward
        bx_outer = xmax + k * step + step * 0.5  # vertical bar position (not used; see below)
 
        # We draw a simple "]"-shaped bracket:
        #   two short horizontal lines at y1 and y2, connected by a vertical line
        tick_len = x_range * 0.03
        bx = xmax + step * 0.3 + k * step  # x of the vertical bar
 
        ax.plot([bx - tick_len, bx], [y1, y1], color='#444', lw=1.0, clip_on=False)
        ax.plot([bx - tick_len, bx], [y2, y2], color='#444', lw=1.0, clip_on=False)
        ax.plot([bx, bx], [y1, y2],            color='#444', lw=1.0, clip_on=False)
 
        mid_y = (y1 + y2) / 2
        label = significance_label(p)
        is_sig = p < alpha
        color = '#c0392b' if is_sig else '#aaa'
        ax.text(
            bx + x_range * 0.01, mid_y,
            f"{label}\np={p:.3f}",
            ha='left', va='center', fontsize=6.5, color=color,
            fontweight='bold' if is_sig else 'normal',
            clip_on=False,
        )
 
    # Expand x-axis enough to show all brackets and labels
    n = len(sig_pairs)
    ax.set_xlim(xmin, xmax + step * 0.3 + n * step + x_range * 0.18)
 
 
# ── Main figure ──────────────────────────────────────────────────────────────
fig, axs = plt.subplots(
    len(ys), len(xs),
    figsize=(len(xs) * 4.5, len(ys) * 3.2),
)
fig.patch.set_facecolor('#f8f8f8')
 
for i, (y, palette) in enumerate(zip(ys, ROW_PALETTES)):
    # Determine category order (sorted by median of first x for consistency)
    first_x = xs[0]
    cat_order = (
        qc.groupby(y)[first_x].median()
        .sort_values()
        .index.tolist()
    )
    n_cats = len(cat_order)
    cat_colors = palette[:n_cats]
 
    for j, x in enumerate(xs):
        ax = axs[i, j]
        ax.set_facecolor('#f8f8f8')
 
        # ── Boxplot (grey boxes, no outlier markers — swarm handles them) ──
        sns.boxplot(
            data=qc, y=y, x=x, order=cat_order,
            ax=ax,
            color='white',
            fliersize=0,
            linewidth=1.2,
            boxprops=dict(edgecolor='#555'),
            medianprops=dict(color='#222', linewidth=2),
            whiskerprops=dict(color='#666'),
            capprops=dict(color='#666'),
        )
 
        # ── Swarmplot with per-row palette ────────────────────────────────
        sns.swarmplot(
            data=qc, y=y, x=x, order=cat_order,
            ax=ax,
            palette=dict(zip(cat_order, cat_colors)),
            size=4, alpha=0.85,
        )
 
        # ── Median labels ─────────────────────────────────────────────────
        add_median_labels(ax, qc, y, x, cat_order)
 
        # ── Wilcoxon p-value brackets ─────────────────────────────────────
        add_pvalue_brackets(ax, qc, y, x, cat_order, alpha=0.05)
 
        # ── Axis cosmetics ────────────────────────────────────────────────
        ax.set_xlabel(x, fontsize=11, labelpad=4)
        if j == 0:
            ax.set_ylabel(y, fontsize=11, fontweight='bold', labelpad=6)
        else:
            ax.set_ylabel("")
            ax.tick_params(axis='y', which='both', left=False, labelleft=False)
 
        ax.tick_params(axis='both', labelsize=8)
        sns.despine(ax=ax, left=(j > 0))
 
        # Row title on leftmost column only
        if j == 0:
            ax.set_title(f"by {y}", fontsize=10, color='#555', pad=4)
 
    # ── Legend for swarm colours (right side of each row) ────────────────
    handles = [
        mpatches.Patch(color=cat_colors[k], label=cat)
        for k, cat in enumerate(cat_order)
    ]
    axs[i, -1].legend(
        handles=handles,
        title=y,
        bbox_to_anchor=(1.02, 0.5),
        loc='center left',
        fontsize=9,
        title_fontsize=9,
        frameon=False,
    )
 
fig.suptitle("WGS QC Panel Comparison", fontsize=14, fontweight='bold', y=1.01)
plt.tight_layout()
plt.savefig("box.pdf", bbox_inches='tight', dpi=150)
print("Saved box.pdf")

