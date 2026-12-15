import pandas as pd
import seaborn as sns
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from pseudo import *
 
dat = pd.read_excel("datenbanken.csv")
dat = dat.sort_values(by=['Standort'])
dat = dat[dat['DB'] != "N/A"]
 
known_dbs = list(set(sorted(
    'Varsome,ClinVar,OncoKB,JAX-CKB,OncoKDM,CGI,CancerHotspots,NCG,PhyloP,CADD,REVEL,'
    'AlphaMissense,GeneBe,USCS,Muripedia,cBioPortal,BRCA Exchange,dbSNP,COSMIC,gnomAD,'
    'OMIM,TP53DB,Alamut,Franklin,spliceAI,VICC,LOVD3,NCG,Cancer Gene Census,CIVIC,'
    'ClinPred,FATHMM,PolyPhen,QCII,HGMD,1000 Genome Project,ExAC,ClinPred,spliceAI,'
    'Decipher,CGI'.split(","),
    key=str.casefold)))
 
df = pd.DataFrame(0, index=dat['Standort'], columns=known_dbs)
annot_matrix = pd.DataFrame("", index=dat['Standort'], columns=known_dbs)
counts = []
for db in known_dbs:
    c = 0
    for i, center in dat.iterrows():
        if db in center['DB']:
            df.loc[center['Standort'], db] = 1
            annot_matrix.loc[center['Standort'], db] = "x"
            c += 1
    counts.append(c)
 
# ── Category definitions ───────────────────────────────────────────────────────
anno_data = [
    ("CADD",                 "In-silico prediction"),
    ("REVEL",                "In-silico prediction"),
    ("PolyPhen",             "In-silico prediction"),
    ("FATHMM",               "In-silico prediction"),
    ("ClinPred",             "In-silico prediction"),
    ("AlphaMissense",        "In-silico prediction"),
    ("GeneBe",               "In-silico prediction"),
    ("PhyloP",               "In-silico prediction"),
    ("spliceAI",             "In-silico prediction"),
    ("gnomAD",               "Population frequency"),
    ("ExAC",                 "Population frequency"),
    ("1000 Genome Project",  "Population frequency"),
    ("dbSNP",                "Population frequency"),
    ("ClinVar",              "Clinical variant database"),
    ("HGMD",                 "Clinical variant database"),
    ("LOVD3",                "Clinical variant database"),
    ("BRCA Exchange",        "Clinical variant database"),
    ("TP53DB",               "Clinical variant database"),
    ("OMIM",                 "Clinical variant database"),
    ("Decipher",             "Clinical variant database"),
    ("COSMIC",               "Somatic cancer database"),
    ("CancerHotspots",       "Somatic cancer database"),
    ("OncoKB",               "Somatic cancer database"),
    ("QCII",                 "Somatic cancer database"),
    ("CIVIC",                "Somatic cancer database"),
    ("CGI",                  "Somatic cancer database"),
    ("JAX-CKB",              "Somatic cancer database"),
    ("OncoKDM",              "Somatic cancer database"),
    ("VICC",                 "Somatic cancer database"),
    ("Cancer Gene Census",   "Cancer gene catalog"),
    ("NCG",                  "Cancer gene catalog"),
    ("Varsome",              "Interpretation platform"),
    ("Alamut",               "Interpretation platform"),
    ("Franklin",             "Interpretation platform"),
    ("Muripedia",            "Other"),
    ("cBioPortal",           "Other"),
    ("USCS",                 "Other"),
]

db_to_cat = dict(anno_data)
 
category_order = [
    "Interpretation platform",
    "Somatic cancer database",
    "Clinical variant database",
    "In-silico prediction",
    "Population frequency",
    "Cancer gene catalog",
    "Other",
]
 
# ── Prepare dataframes ────────────────────────────────────────────────────────
annot_matrix = annot_matrix.loc[(df != 0).any(axis=1)]
df = df.loc[(df != 0).any(axis=1)]
 
new_cols = [f"{db} ({int(df[db].sum())})" for db in df.columns]
df.columns = new_cols
annot_matrix.columns = new_cols
 
def sort_key(col_label):
    db_name = col_label.rsplit(" (", 1)[0]
    cat = db_to_cat.get(db_name, "Other")
    cat_idx = category_order.index(cat) if cat in category_order else len(category_order)
    return (cat_idx, db_name.casefold())
 
sorted_cols = sorted(df.columns, key=sort_key)
df = df[sorted_cols]
annot_matrix = annot_matrix[sorted_cols]
df.to_csv("tmp.csv")
 
# ── Compute category spans ────────────────────────────────────────────────────
def col_category(col_label):
    db_name = col_label.rsplit(" (", 1)[0]
    return db_to_cat.get(db_name, "Other")
 
col_cats = [col_category(c) for c in df.columns]
spans = []
cur_cat, start = col_cats[0], 0
for i, cat in enumerate(col_cats[1:], 1):
    if cat != cur_cat:
        spans.append((cur_cat, start, i - 1))
        cur_cat, start = cat, i
spans.append((cur_cat, start, len(col_cats) - 1))
 
# ── Distinct, visible category colors ────────────────────────────────────────
band_palette = [
    "#AED6F1",  # blue          – In-silico prediction
    "#A9DFBF",  # green         – Population frequency
    "#F9E79F",  # yellow        – Clinical variant database
    "#F1948A",  # red           – Somatic cancer database
    "#C39BD3",  # purple        – Somatic cancer knowledgebase
    "#F0B27A",  # orange        – Cancer gene catalog
    "#76D7C4",  # teal          – Cancer genomics portal
    "#85C1E9",  # light blue    – Integrated interpretation platform
    "#FAD7A0",  # peach         – Model organism database
    "#A3E4D7",  # mint          – Genome reference
]
cat_colors = {cat: band_palette[i % len(band_palette)]
              for i, cat in enumerate(category_order)}
 
short_labels = {
    "In-silico prediction":               "In-silico\nprediction",
    "Population frequency":               "Population\nfrequency",
    "Clinical variant database":          "Clinical\nvariants",
    "Somatic cancer database":            "Somatic\ncancer DB",
    "Somatic cancer knowledgebase":       "Somatic\nknowledgebase",
    "Cancer gene catalog":                "Cancer\ngenes",
    "Cancer genomics portal":             "Cancer\nportal",
    "Integrated interpretation platform": "Integrated\nplatform",
    "Model organism database":            "Model\norganism",
    "Genome reference":                   "Genome\nreference",
}
 
# ── Figure layout ─────────────────────────────────────────────────────────────
n_rows, n_cols = df.shape
fig_width  = max(18, n_cols * 0.6)
fig_height = max(8,  n_rows * 0.45 + 3)
 
fig, ax = plt.subplots(figsize=(fig_width, fig_height))
 
sns.heatmap(
    data=df,
    cmap=['white','black'],
    annot=annot_matrix,
    annot_kws={"color": "white", "weight": "bold", "size": 10},
    fmt='',
    cbar=False,
    linewidth=1.5,
    linecolor='white',
    ax=ax,
)
 
# ── Overlay category color bands ──────────────────────────────────────────────
# Draw AFTER heatmap with zorder=3 so patches sit above seaborn's pcolormesh.
for cat, col_start, col_end in spans:
    color = cat_colors.get(cat, "#cccccc")
    width = col_end - col_start + 1
 
    # Translucent tint over the data cells
    ax.add_patch(mpatches.Rectangle(
        (col_start, 0), width, n_rows,
        linewidth=0, facecolor=color, alpha=0.40,
        zorder=3, transform=ax.transData, clip_on=True,
    ))
 
    # Solid colored header strip above the cells
    ax.add_patch(mpatches.Rectangle(
        (col_start, n_rows), width, 0.6,
        linewidth=0, facecolor=color, alpha=0.90,
        zorder=3, transform=ax.transData, clip_on=False,
    ))
 
    # Category label in the header strip
    ax.text(
        col_start + width / 2, n_rows + 0.3,
        short_labels.get(cat, cat),
        ha='center', va='center',
        fontsize=12, fontweight='bold', color='#1a1a1a',
        zorder=4, transform=ax.transData, clip_on=False,
    )
 
# ── Axes formatting ───────────────────────────────────────────────────────────
ax.set_ylabel("Center", fontsize=12)
ax.set_xlabel("")
ax.xaxis.set_ticks_position('none')
ax.yaxis.set_ticks_position('none')
ax.tick_params(axis='x', labelsize=8, labelbottom=False, bottom=False,
               top=False, labeltop=True)
ax.tick_params(axis='y', labelsize=9)
ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='left', fontsize=12)
 
# ── Legend ────────────────────────────────────────────────────────────────────
present_cats = {c for c, _, _ in spans}
legend_patches = [
    mpatches.Patch(facecolor=cat_colors[cat], alpha=0.75,
                   edgecolor='#888888', linewidth=0.5, label=cat)
    for cat in category_order if cat in present_cats
]
ax.legend(
    handles=legend_patches,
    title="Category",
    loc='lower left',
    bbox_to_anchor=(1.01, 0),
    fontsize=12,
    title_fontsize=12,
    framealpha=0.95,
    edgecolor='#cccccc',
)
 
plt.tight_layout()
plt.savefig("dbs.pdf", bbox_inches='tight')
plt.savefig("dbs.png", bbox_inches='tight', dpi=150)
print("Saved dbs.pdf and dbs.png")
 
