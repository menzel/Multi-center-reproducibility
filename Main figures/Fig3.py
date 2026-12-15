import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import random
import seaborn as sns

import matplotlib.gridspec as gridspec

from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

import matplotlib.patches as patches

plt.rcParams["font.family"] = 'DejaVu Sans Mono'

def tr2(bewertung):

    if bewertung != bewertung: #is nan
        return ""

    if bewertung == ".":
        return ""

    bewertung = str(bewertung)

    bewertung = bewertung.replace("NA", "VUS")

    bewertung = bewertung.replace("likely", "vermutlich")
    bewertung = bewertung.replace("(Vermutlich)", "vermutlich")
    bewertung = bewertung.replace("Wahrsch", "vermutlich")
    bewertung = bewertung.replace("Uncertain_Significance", "VUS")
    bewertung = bewertung.replace("Likely Loss-of-function", "vermutlich deletär")
    bewertung = bewertung.replace("Likely Lossoffunction", "vermutlich deletär")

    bewertung = bewertung.replace("pathogenic", "pathogen")
    bewertung = bewertung.replace("PATHOGENIC", "pathogen")
    bewertung = bewertung.replace("Pathogen", "pathogen")

    bewertung = bewertung.replace("ONCOGENIC", "pathogen")
    bewertung = bewertung.replace("LIKELY_ONCOGENIC", "vermutlich pathogen")


    bewertung = bewertung.replace("Neutral", "Benigne")
    bewertung = bewertung.replace("neutral", "Benigne")
    bewertung = bewertung.replace("benigne", "Benigne")
    bewertung = bewertung.replace("benign", "Benigne")
    bewertung = bewertung.replace("Benign", "Benigne")
    bewertung = bewertung.replace("apathogen", "Benigne")
    bewertung = bewertung.replace("Gutartig", "Benigne")

    bewertung = bewertung.replace("Gain-of-function", "aktivierend")
    bewertung = bewertung.replace("Aktivierend", "aktivierend")

    bewertung = bewertung.replace("-", "")

    if "VUS" in bewertung or "UNCERTAIN" in bewertung:
        return "VUS"

    elif "eletär" in bewertung and "utlic" in bewertung:
        return "Deletär?"
    elif "eletär" in bewertung or "LOF" in bewertung or "loss" in bewertung:
        return "Deletär"
    elif "eletär" in bewertung and "vermutlich" in bewertung:
        return "Deletär?"
    elif "eletär" in bewertung:
        return "Deletär"
    elif "ktivierend" in bewertung and 'vermutlich' in bewertung:
        return "Aktivierend?" 
    elif "ktivierend" in bewertung:
        return "Aktivierend"
    elif "vermutlich" in bewertung and "pathogen" in bewertung:
        return "vermutlich Pathogen"
    elif "pathogen" in bewertung:
        return "Pathogen"
    elif "vermutlich" in bewertung and "Benigne" in bewertung:
        return "vermutlich Benigne"
    elif "Benigne" in bewertung:
        return "Benigne"
    else:
        if bewertung != "":
            print(bewertung)
        return ""


def tr(bewertung):

    mapping = {
        "" : 0,
        "VUS" : 1,
        "Deletär" : 2,
        "Deletär?" : 3,
        "Aktivierend" : 4,
        "Aktivierend?" : 5,
        "Pathogen" : 6,
        "vermutlich Pathogen" : 6,
        "Benigne" : 7,
        "vermutlich Benigne" : 8
    }


    bewertung2 = tr2(bewertung)
    #print(bewertung, mapping[bewertung2])

    return mapping[bewertung2]


#############################

vari= pd.read_csv("varianten_clean.csv")

from pseudo import *
vari = vari.replace(replacement)

vari['Position'] = vari.apply(lambda x: x['Sample']+":"+str(x['Gen'])+':'+str(x['Chr'])+':'+str(x['Start'])+':'+str(x['Alt'])+':'+str(x['Ref']),axis=1)


dat = {}

standorte = vari['Standort'].unique()
tmp = []

for var in vari['Position'].unique():
    v = vari[vari['Position'] == var]

    t = {}
    t['pos'] = var
    t['sample'] = var.split(":")[0]
    t['count'] = len(v['Standort'].unique())

    tmp.append(t)

tmp = pd.DataFrame(tmp)

vmax = 5

tp_vars = set(tmp[tmp['count'] >= vmax]['pos'])

dat = {}

for standort in standorte:

    fn = 0
    tp = 0
    fp = 0

    st_var = set(vari[vari['Standort'] == standort]['Position'])

    tp = len(st_var.intersection(tp_vars))
    fp = len(st_var.difference(tp_vars))
    fn = len(tp_vars.difference(st_var))

    v = vari[vari['Position'].isin(tp_vars.intersection(st_var))]
    v = v[v['Standort'] == standort]

    tmp = {}

    for true_var in tp_vars:
        if true_var in v['Position'].to_list():

            tmp[true_var] = tr(v[v['Position'] == true_var].iloc[0]['Bewertung'])

        else:
            tmp[true_var] = -1

    dat[standort] = tmp

dat = pd.DataFrame(dat)
dat.index = pd.MultiIndex.from_tuples(dat.index.str.split(':').tolist())
dat = dat.sort_index(level=1)
dat = dat.sort_index(level=0,kind='stable')
dat = dat[(dat > 1).any(axis=1)]
dat = dat[dat.apply(lambda row: row.between(2, 6).any(), axis=1)]
dat = dat[sorted(dat.columns)]
dat = dat.drop(columns=[10,14])

def get_aa_change(row):

    sample = row['level_0']
    gen= row['level_1']
    chrom = row['level_2']
    pos = row['level_3']

    aa = vari[(vari['Sample'] == sample)&(vari['Start'] == int(pos))]
    aa = aa[aa['Aminosaeure'] != 'p.R110L']
    aa = aa[aa['Aminosaeure'] != 'p.E2240*']
    aa = aa[aa['Aminosaeure'] != 'p.E2246*']
    aa = aa[aa['Aminosaeure'] != 'not specified']
    aa = aa[aa['Aminosaeure'] != 'p.T96S']
    aa = aa[aa['Aminosaeure'] != 'p.V157F']
    aa = aa[aa['Aminosaeure'] != 'p.T379S']
    aa = aa[aa['Aminosaeure'] != 'p.L430Ffs*4']

    aa = aa['Aminosaeure'].mode()[0]

    if "?" in aa or 'splice' in aa or "None" in aa:
        return "spl"

    return aa.replace("p.","")


def str_index(df):

    prev_sample = ""

    indices = []

    for i,row in df.iterrows():
        text = ""

        sample = row['level_0']
        gen = row['level_1']
        aa = row['aachange']

        if prev_sample != sample:
            prev_sample = sample

            if len(sample) == 4: 
                sample = sample + "  "
            text = sample
        else:
            text = "      "

        text += " "

        text += " "*(8-len(gen))
        text += gen 

        text += " "

        text += " "*(16-len(aa))
        text += aa



        indices.append(text)

    return indices



dat = dat.reset_index()

dat['aachange'] = dat.apply(lambda x:get_aa_change(x),axis=1)
dat['index'] = str_index(dat)


dat.to_csv("bewertungen.csv")

dat = dat.drop(columns=['level_0','level_1','aachange','level_2','level_3','level_4','level_5'])
dat = dat.set_index("index")


fig = plt.figure(figsize=(8, 12))
gs = gridspec.GridSpec(1, 2, width_ratios=[0.85, 0.15], wspace=0.05)


ax = fig.add_subplot(gs[0, 0])
ax_bar = fig.add_subplot(gs[0, 1], sharey=ax)


cmap_list = ['white','white','lightgrey','indianred','lightcoral',
             'darkgreen','mediumseagreen','indianred','lightblue','royalblue']

breakpoint()
print((dat == 0).sum(axis=1).sum())
print((dat != 0).sum(axis=1).sum())

dat = dat.iloc[::-1]
sns.heatmap(
    data=dat,
    ax=ax,
    cmap=cmap_list,
    cbar=False,
    linewidth=0.1,
    linecolor='white'
)

# === stacked bar data preparation ===
dat_bar = dat.copy()

# ignore -1
dat_bar = dat_bar.replace(-1, np.nan)

# collapse 4+5 and 7+8
#dat_bar = dat_bar.replace({5: 4, 8: 7})

# compute category proportions per row
proportions = (
    dat_bar.apply(lambda row: row.value_counts(normalize=True), axis=1)
    .fillna(0)
)

# keep only the categories that appear in your cmap mapping
categories = sorted(set([v for v in dat_bar.values.flatten() if pd.notna(v)]))

# color mapping consistent with heatmap
value_to_color = {
    0: "white", #richtig
    1: "lightgrey", #richtig
    2: cmap_list[3],
    3: cmap_list[4], #richtig
    4: cmap_list[5],
    5: cmap_list[6], 
    6: cmap_list[3],
    7: cmap_list[8], 
    8: cmap_list[9], 
    9: cmap_list[9] if len(cmap_list) > 9 else 'yellow'
}

# === draw stacked bars ===
y_positions = np.arange(len(proportions)) + 0.5
for i, (idx, row) in enumerate(proportions.iterrows()):
    left = 0
    row = row.iloc[::-1]
    for val, frac in row.items():

        if val == 2:
            frac += row.loc[6]
        if val == 6:
            continue


        if frac > 0 and val in value_to_color and value_to_color[val] != 'white':

            ax_bar.barh(
                y_positions[i],
                frac * 100,              # scaled to %
                left=left,
                color=value_to_color[val],
                height=0.8,
                edgecolor='none'
            )
            left += frac * 100

# clean up bar axis
ax_bar.set_xlim(0, 100)
ax_bar.invert_yaxis()
ax_bar.set_xticks([0, 50, 100])
ax_bar.set_xlabel("%", fontsize=9)

ax_bar.tick_params(axis='y', which='both', left=False, labelleft=False)
for spine in ax_bar.spines.values():
    spine.set_visible(False)


# Vertical grid lines
for val in [20, 40, 60, 80, 100]:
    ax_bar.axvline(val, color="whitesmoke", linestyle="--", linewidth=0.8, zorder=0)


for i, c in enumerate(dat.columns):
    for j, v in enumerate(dat[c]):
        symbol = ""
        if v == -1:
            symbol = 'nc'
            c = 'grey'
        if v == 1:
            symbol = 'VUS'
            c = 'black'
        if v == 2:
            symbol = 'x'
            c = 'white'
        if v == 3:
            symbol = 'x'
            c = 'white'
        if v == 4:
            symbol = '^'
            c = 'white'
        if v == 5:
            symbol = '^'
            c = 'white'
        if v == 6:
            symbol = '*'
            c = 'white'
        if v == 7:
            symbol = '✓'
            c = 'white'
        if v == 8:
            symbol = '✓'
            c = 'white'



        if symbol in ["VUS","-","✓",'nc']:
            ax.text(i + 0.5, j + 0.5, symbol, color=c, size=6, ha='center', va='center')
        elif symbol != "":
            ax.plot(i + 0.5, j + 0.5, symbol, color=c, markersize=4)

ax.set_ylabel("")
ax.set_xlabel("Site")

##
cancergenes = pd.read_csv("cancerGeneList.tsv",sep='\t')

TSP = cancergenes[cancergenes['Is Tumor Suppressor Gene'] == 'Yes']['Hugo Symbol'].to_list()
OG = cancergenes[cancergenes['Is Oncogene'] == 'Yes']['Hugo Symbol'].to_list()

for i,label in enumerate(ax.get_yticklabels()):
    gene = [x for x in label.get_text()[6:].split(" ") if x != ''][0]
    if gene in TSP:
        label.set_color('tab:blue')

for label in ax.get_yticklabels():
    gene = [x for x in label.get_text()[6:].split(" ") if x != ''][0]
    if gene in OG:
        label.set_color('firebrick')

##

ax.xaxis.set_ticks_position('none')
ax.yaxis.set_ticks_position('none')

ax.set_xlabel("Center")

fig.savefig("bewertungen.pdf",bbox_inches='tight')

