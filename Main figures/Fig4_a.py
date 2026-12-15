import pandas as pd
import glob

import seaborn as sns
from matplotlib.lines import Line2D
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

import matplotlib.cm as cm
import matplotlib.colors as mcolors

plt.rcParams["font.family"] = 'DejaVu Sans Mono'
dat = pd.read_csv("sv.csv")
dat = dat[['Standort','Sample','Start-Gen1','End-Gen2','Start-Position']]
fulldat = dat.copy()


print(dat['Standort'].unique())
print(dat[(dat['Standort'] == 'Freiburg_Patho')])
dat = dat[dat['Start-Gen1'] != dat['End-Gen2']]
print(dat['Standort'].unique())

genelist = pd.read_csv("data/Genliste_somatisch.csv",header=None)[0].values

dat['End-Gen2'] = dat['End-Gen2'].fillna("?").replace(".","?")

dat = dat[(dat['Start-Gen1'].isin(genelist))|(dat['End-Gen2'].isin(genelist))]

def name_fusion(x):

    name1 = str(x['Start-Gen1'])
    name2 = str(x['End-Gen2'])

    s = sorted([name1,name2])

    name1 = s[0]
    name2 = s[1]

    return str(x['Sample']) + ":" + str(name1) + ":" + str(name2).replace("nan","?")

dat['Translokation'] = dat.apply(name_fusion,axis=1)

fulldat['Translokation'] = fulldat.apply(name_fusion,axis=1)

tmp= []

sub = dat

s2 = sub.drop_duplicates(subset=['Translokation','Standort'])
s = s2['Translokation'].value_counts()
s = s[s >= 5]

expected = set(list(s.index))

def has_fusion(expected, center_list):

    if expected in center_list:
        return 1

    sub = [x for x in center_list if expected.split(":")[0] in x]

    gen1 = expected.split(":")[1]
    gen2 = expected.split(":")[2]

    if gen1 != "?" and any([gen1 in x for x in sub]):
        return .5

    if gen2 != "?" and any([gen2 in x for x in sub]):
        return .5

    return 0

for standort in dat['Standort'].unique():

    sub1 = sub[sub['Standort'] == standort]['Translokation'].to_list()
    meta = {"standort": standort}

    #fus = {e:e in sub1 for e in expected}
    fus = {e: has_fusion(e,sub1) for e in expected}
    tmp.append(meta|fus)

tmp.append({"standort" : "18"}| {e:0 for e in expected}) # sv submitted later, but none is matching the consensus

found = pd.DataFrame(tmp)
found.to_csv("fusion_matrix.csv")


found = found.replace(replacement)
print(found)
found = found.set_index("standort")

def sort_fusions(fusions):

    fus = pd.DataFrame([x.split(":") for x in fusions])
    fus[3] = fus.apply(lambda x: int(x[0][0]),axis=1)

    fus = fus.sort_values(by=[0],kind='stable',ascending=True)
    fus = fus.sort_values(by=[1],kind='stable',ascending=False)
    fus = fus.sort_values(by=[2],kind='stable',ascending=False)
    fus = fus.sort_values(by=[3],kind='stable')

    fus = fus.apply(lambda x: x[0]+":"+x[1]+":"+x[2],axis=1)

    return fus.to_list()


found = found.reindex(sorted(found.index))[::-1]
found = found[sort_fusions(found.columns)]


print(found.sum(axis=0))
print(found.sum(axis=1))
center_count = len(found)

print("All samples")
ffpe = found[[x for x in found.columns if "FFPE" in x]]
print("Found FFPE", ffpe.sum(axis=0).sum()," of ", len(ffpe.columns), " ; ", len(ffpe.columns)*center_count, 100/(len(ffpe.columns)*center_count-6)*ffpe.sum(axis=0).sum())

ff = found[[x for x in found.columns if not "FFPE" in x]]
print("Found FF", ff.sum(axis=0).sum()," of ", len(ff.columns), " ; ", len(ff.columns)*center_count,100/(len(ff.columns)*center_count)*ff.sum(axis=0).sum())

print("Found all", found.sum(axis=0).sum()," of ", len(found.columns), " ; ", len(found.columns)*center_count,100/(len(found.columns)*center_count)*found.sum(axis=0).sum())

print("Only 5,6,7")
ffpe = found[[x for x in found.columns if "FFPE" in x and not x[0] in "1234"]]
print("Found FFPE", ffpe.sum(axis=0).sum()," of ", len(ffpe.columns), " ; ", len(ffpe.columns)*center_count, 100/(len(ffpe.columns)*center_count-6)*ffpe.sum(axis=0).sum())

print("Found FF", found.sum(axis=0).sum()," of ", len(found.columns), " ; ", len(found.columns)*center_count,100/(len(found.columns)*center_count)*found.sum(axis=0).sum())

ff = found[[x for x in found.columns if not "FFPE" in x and not x[0] in "1234"]]

allf = found[[x for x in found.columns if not x[0] in "1234"]]
print("Found all", allf.sum(axis=0).sum()," of ", len(allf.columns), " ; ", len(allf.columns)*center_count,100/(len(allf.columns)*center_count)*allf.sum(axis=0).sum())

###########3

def offset(columns):

    newcols = []
    longest_n = np.max([len(x) for x in list(columns)])
    print(longest_n)


    for col in columns:
        offset = longest_n - len(col)
        offset += len(col.split(":")[0])-2
        offset = "".join([" "]*(offset+1))

        newcols.append(col.replace(":", offset,1).replace(":", "::" ,1).replace("_"," ").replace("FF ", "FF   "))


    return newcols



found.columns = offset(found.columns)


annot_matrix = found.applymap(lambda x: "✓" if x else "")

ffpe = [x for x in found.columns if "FFPE" in x]

missing_cells = []

#Münster:
missing_cells += [(10,x) for x in ffpe]

for row, col in missing_cells:
    annot_matrix.loc[row,col] = "X"

ax = sns.heatmap(data=found,cmap='Purples',annot=annot_matrix,annot_kws={"color": "lightgrey", "weight": "bold", "size": 14},fmt='',cbar=False,square=True)


ax.set_ylabel("Center")
ax.set_xlabel("")
ax.xaxis.set_ticks_position('none')
ax.yaxis.set_ticks_position('none')

#ax.text(-1,19,"Center:")
ax.text(-1,25,"Case:")
ax.text(-1,21,"Translokation:")
ax.text(len(found)+4.8,22,"Total calls:",fontsize=8)

found = found.replace(0.5,0)

center_dist = []
ff_dist = []
ffpe_dist = []

for i,fus in enumerate(found.sum(axis=0)):

    missed = 0

    x = found.columns[i]

    fusp = int(round(100/(center_count-missed)*fus,0))

    if "FFPE" in x:
        missed = 1
        ffpe_dist.append(fusp)
    else:
        ff_dist.append(fusp)
    off = "".join([" "]*(2-len(str(fus))))
    ax.text(i,-1,str(int(fus)) + off+"("+str(fusp)+"%)",fontsize=8)

for i,fus in enumerate(found.sum(axis=1)):

    if i == 9: # Münster FFPE
        fusp = int(round(100/(len(found.columns)-6)*fus,0))
    else:
        fusp = int(round(100/len(found.columns)*fus,0))
    center_dist.append(fusp)
    ax.text(len(found)+3.5,i+.5,str(int(fus)) + "\n"+str(fusp)+"%",fontsize=8)

sub = dat.replace(replacement)
sub = sub.drop_duplicates(subset=["Standort","Translokation"])
counts = sub.groupby("Standort")["Translokation"].count()

for i,st in enumerate(found.index):
    if st  == 18:
        ax.text(len(found)+4.8,i+.5,str(0),fontsize=8)
    else:
        ax.text(len(found)+4.8,i+.5,str(counts.loc[st]),fontsize=8)


for text in ax.texts:
    text.set_rotation(90)

# Create legend handles
legend_elements = [
    Line2D([0], [0], marker="$✓$", color="white", markerfacecolor="black",
           markeredgecolor="white", markersize=14, label="Translokation called"),
    Line2D([0], [0], marker="X", color="white", markerfacecolor="black",
           markeredgecolor="white", markersize=12, label="Not sequenced"),
]


# Add legend to the plot
ax.legend(handles=legend_elements, title="", loc="lower left", frameon=True,bbox_to_anchor=(0.5, -.8))
plt.savefig("fusion_cluster.pdf",bbox_inches='tight')

plt.clf()

fig,ax = plt.subplots(1,1,figsize=(3,3))
print(center_dist)
ax.set_ylabel("Center count")
ax.set_xlabel("Found (%)")
ax.hist(center_dist,bins=10,range=(0,100),color='tab:blue')
sns.despine()
plt.savefig("dist.pdf",bbox_inches='tight')
plt.clf()


fig,axs = plt.subplots(2,1,figsize=(3,3),sharex=True)
print(center_dist)
axs[0].set_ylabel("Case count")
axs[1].set_ylabel("Case count")
axs[1].set_xlabel("Found (%)")
axs[0].hist(ff_dist,bins=10,alpha=1,range=(0,100),color='tab:blue')
axs[1].hist(ffpe_dist,bins=10,alpha=1,range=(0,100),color='tab:purple')
sns.despine()
plt.savefig("sv.pdf",bbox_inches='tight')


