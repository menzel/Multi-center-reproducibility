import pandas as pd
import numpy as np

from sklearn.cluster import AgglomerativeClustering
from scipy.cluster.hierarchy import dendrogram
import matplotlib.pyplot as plt


def parse_allele(allele: str) -> tuple[int, ...]:
    nums = allele.split('*', 1)[1].split(':')
    return tuple(int(n) for n in nums)

def sort_hla_pair(a1: str, a2: str) -> tuple[str, str]:
    return tuple(sorted((a1, a2), key=parse_allele))


def sort_hla_row(row):
    for locus in ("A", "B", "C"):
        col1, col2 = f"{locus}1", f"{locus}2"
        row[col1], row[col2] = sort_hla_pair(row[col1].values[0], row[col2].values[0])
    return row

def compare(dat1,dat2,name1,name2):
    
    distance = 0

    if len(dat1) == 0 or len(dat2) == 0:
        return 0

    dat1 = sort_hla_row(dat1)
    dat2 = sort_hla_row(dat2)

    for col in dat1.columns[2:]:
        a = dat1.iloc[0][col]
        b = dat2.iloc[0][col]

        a1 = a.split(":")[0]
        b1 = b.split(":")[0]

        if a == b:
            continue
        elif a1 == b1:
            distance += 0.5
        else:
            distance =+ 1

    return distance

def plot_dendrogram(model, **kwargs):
    # Create linkage matrix and then plot the dendrogram

    # create the counts of samples under each node
    counts = np.zeros(model.children_.shape[0])
    n_samples = len(model.labels_)
    for i, merge in enumerate(model.children_):
        current_count = 0
        for child_idx in merge:
            if child_idx < n_samples:
                current_count += 1  # leaf node
            else:
                current_count += counts[child_idx - n_samples]
        counts[i] = current_count

    linkage_matrix = np.column_stack(
        [model.children_, model.distances_, counts]
    ).astype(float)

    # Plot the corresponding dendrogram
    dendrogram(linkage_matrix, **kwargs)

def fix_hla(allele):

    try:
        
        allele = allele.replace("N","")
        allele = allele.replace("Q","")
        parts = allele.split(":")

        if len(parts) > 2:
            return ":".join(parts[:2])
        else:
            return allele
    except:
        return allele

def fix_sample(row):

    return int(row['Sample'][0])


#####################

dat = pd.read_csv("data/hla.csv")
dat = dat.replace(replacement)
tools = pd.read_csv("data/tools.csv")
tools = tools.replace(replacement)
dat['Sample'] = dat.apply(fix_sample,axis=1)
dat = dat.drop_duplicates(subset=['Standort','Sample'])

print(dat['Sample'].unique())


dat = dat.applymap(fix_hla)

sources = dat['Standort'].unique()
samples = dat['Sample'].unique()

m = {}

for i,source1 in enumerate(sources):

    tmp = {}

    for j,source2 in enumerate(sources[i:]):

        if source1 == source2:
            tmp[source2] = 0
        else:

            t = []
            for sample in samples:

                dat1 = dat[(dat["Sample"] == sample) & (dat["Standort"] == source1)]
                dat2 = dat[(dat["Sample"] == sample) & (dat["Standort"] == source2)]

                distance = compare(dat1,dat2,str(source1)+str(sample),str(source2)+str(sample))

                t.append(distance)

            tmp[source2] = sum(t)/60
            print(source1,source2, sum(t)/60)

    m[source1] = tmp

dat = pd.DataFrame(m)

dat = dat.T
dat = dat.fillna(0)
dat = dat*100


names = list(dat.columns)

print("Overall mean", dat.replace(0, np.NaN).mean().mean())

dat = dat.to_numpy()
dat = dat + dat.T

clustering = AgglomerativeClustering(distance_threshold=0,n_clusters=None,linkage='average').fit(dat)

fig,ax =plt.subplots(1,1,figsize=(8,6))

plot_dendrogram(clustering, truncate_mode='level', p=8,labels=names)

plt.xticks(rotation=270,ha='right')

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['bottom'].set_visible(False)
ax.set_ylabel("Deviation (%)", rotation=270,labelpad=20)

tools = tools.set_index("Standort")

for i,t in enumerate(ax.get_xticklabels()):
    txt = t.get_text()
    p = t.get_position()

    c = 'white'

    if txt == "" or int(txt) not in tools.index or pd.isna(tools.loc[int(txt)]['HLA-Caller']):
        c = 'skyblue'
    elif "Optitype" in tools.loc[int(txt)]['HLA-Caller']:
        c='tab:green'
        tool = "Optitype"
    elif "DRAGEN" in tools.loc[int(txt)]['HLA-Caller']:
        c='tab:orange'
        tool = "DRAGEN"
    else:
        c='white'
        tool = tools.loc[int(txt)]['HLA-Caller']

    ax.text(p[0]-4.3,-5,tool,rotation=270,va='top',backgroundcolor=c)

plt.savefig("dendo.pdf",bbox_inches='tight')
