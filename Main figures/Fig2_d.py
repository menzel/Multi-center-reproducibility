import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import random
from scipy import stats

from sklearn.linear_model import LinearRegression

import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

vari = pd.read_csv("varianten_clean.csv")
vari = vari.replace(replacement)

qc = pd.read_csv("ICA_QC.csv")
qc = qc.replace(replacement)


#############################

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

tp_vars_gesamt = set(tmp[tmp['count'] >= vmax]['pos'])


t = []


vartype = {}
vartype['Missense'] = 0
vartype['missed'] = 0
vartype['InDel'] = 0
vartype['FF'] = 0
vartype['FFPE'] = 0
vartype['VAF'] = []

samples = vari['Sample'].unique()
vartype['samplewise'] = {sample : 0 for sample in samples}

vartype['DP'] = []

for standort in standorte:

    fn = 0
    tp = 0
    fp = 0

    if standort == 10:
        tp_vars = set(tmp[(tmp['count'] >= vmax)&~(tmp['sample'].str.                     contains("FFPE"))]['pos'])
        st_var = set(vari[vari['Standort'] == standort]['Position'])

        tp = len(st_var.intersection(tp_vars))
        fp = len(st_var.difference(tp_vars))
        fn = len(tp_vars.difference(st_var))
    if standort == 20:
        tp_vars = set(tmp[(tmp['count'] >= vmax)&~(tmp['sample'].str.                     contains("FFPE"))]['pos'])
        st_var = set(vari[vari['Standort'] == standort]['Position'])

        tp = len(st_var.intersection(tp_vars))
        fp = len(st_var.difference(tp_vars))
        fn = len(tp_vars.difference(st_var))


    elif standort == 25:

        tp_vars = set(tmp[(tmp['count'] >= vmax)&~(tmp['sample'].isin(["6_FF","6_FFPE"]))]['pos'])
        st_var = set(vari[vari['Standort'] == standort]['Position'])

        tp = len(st_var.intersection(tp_vars))
        fp = len(st_var.difference(tp_vars))
        fn = len(tp_vars.difference(st_var))

    else:

        tp_vars = set(tmp[tmp['count'] >= vmax]['pos'])
        st_var = set(vari[vari['Standort'] == standort]['Position'])

    tp = len(st_var.intersection(tp_vars))
    fp = len(st_var.difference(tp_vars))
    fn = len(tp_vars.difference(st_var))

    # v = verpasste varianten
    v = vari[vari['Position'].isin(tp_vars.difference(st_var))]
    v = v.drop_duplicates(subset='Position')

    vartype['missed'] += len(v)

    vartype['Missense'] += len(v[v['Type'] == 'Missense'])
    vartype['InDel'] += len(v[v['Type'] == 'InDel'])

    vartype['FF'] += len(v[v['Sample'].str.contains("_FF")])
    vartype['FFPE'] += len(v[v['Sample'].str.contains("_FFPE")])

    vafs = v['VAF'].to_list()
    vartype['VAF'].append(vafs)
    dict1 = v['Sample'].value_counts().to_dict()
    dict2 = vartype['samplewise']

    vartype['samplewise'] = {k: dict1.get(k, 0) + dict2.get(k, 0) for k in set(dict1) | set(dict2)}
    
    for sample in ['1_FF','2_FF','3_FF','4_FF','5_FF','5_FFPE','6_FF','6_FFPE']:

        #if sample in qc['Unnamed: 0'].values and standort in qc['Unnamed: 1'].values:
        try:
            dp = qc[(qc['Unnamed: 1'] == standort)&(qc['Unnamed: 0'] == sample)]['Average alignment coverage over genome'].values[0]
            #dp = qc[(qc['Standort'] == standort)&(qc['Sample'] == sample)]['MEDIAN_TARGET_COVERAGE'].values[0]

            expected = len(vari[(vari['Position'].isin(tp_vars))&(vari['Sample'] == sample)]['Position'].unique())

            missed_percent = 100/expected*len(v[v['Sample'] == sample])
            print(sample,standort,missed_percent, expected, len(v[v['Sample'] == sample]),dp)
            #missed_percent *= 100

            if not pd.isna(dp):
                vartype['DP'].append([dp,missed_percent])
        except:
            pass

print("Gesamt calls ", len(vari))

#v = alle konsens calls
v = vari[vari['Position'].isin(tp_vars_gesamt)]
print("5cc vars: ", len(tp_vars_gesamt)," 5cc calls expected: ", len(tp_vars_gesamt)*len(standorte))
print("Gesamt calls 5cc ", len(v))
print("Gesamt calls 5cc missed", vartype['missed'])
missense_gesamt = len(v[v['Type'] == 'Missense'])
indel_gesamt = len(v[v['Type'] == 'InDel'])
vafs = v['VAF'].to_list()

ff_gesamt = len(v[~v['Sample'].str.contains("FFPE")])
ffpe_gesamt = len(v[v['Sample'].str.contains("FFPE")])


print('Missense', missense_gesamt, vartype['Missense'],100/missense_gesamt*vartype['Missense'])
print("InDel", indel_gesamt, vartype['InDel'],100/indel_gesamt*vartype['InDel'])

print("VAF", np.median(vafs), np.std(vafs), np.median(sum(vartype['VAF'],[])), np.std(sum(vartype['VAF'],[])))

print("FF", ff_gesamt, vartype['FF'],100/ff_gesamt*vartype['FF'])
print("FFPE", ffpe_gesamt, vartype['FFPE'],100/ffpe_gesamt*vartype['FFPE'])

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import fisher_exact, ranksums


pair1 = [[missense_gesamt, vartype['Missense']], [indel_gesamt, indel_gesamt]]  # two bars, each with 2 stacked values
pair2 = [[ff_gesamt, vartype['FF']], [ffpe_gesamt, vartype['FFPE']]]


# Convert to percentages (within each bar)
def to_percentages(pair):
    return [[int(round(v / sum(bar) * 100,0)) for v in bar] for bar in pair]


pair1 = to_percentages(pair1)
pair2 = to_percentages(pair2)


pairs = [pair1, pair2]
colors = ["forestgreen", "tab:orange"]

distribA = vafs
distribB = sum(vartype['VAF'],[])


import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import fisher_exact, ranksums

# Example data (two stacked values per bar)
# Group1: [a1, b1] vs [a2, b2]
# Group2: [c1, d1] vs [c2, d2]

# Example distributions for rank-sum test (shared for both pairs)

fig, ax = plt.subplots(1, 5, figsize=(14, 2), sharey=False)

bar_positions = np.arange(2)
bottoms = np.zeros(2)

fontsize = 8

####
for i, color in enumerate(colors):
    vals = [bar[i] for bar in pair1]
    r = ax[0].bar(bar_positions, vals, bottom=bottoms, color=color, edgecolor="white")

    # annotate values inside bars
    for bar, val, bottom in zip(r, vals, bottoms):
        ax[0].text(
            bar.get_x() + bar.get_width()/2.,
            bottom + val/2.,
            str(val)+"%",
            ha='center', va='center', color='white', fontsize=fontsize, fontweight='bold')

    bottoms += vals

# Fisher exact test on contingency table
table = [pair1[0], pair1[1]]  # 2x2
odds, p_fisher = fisher_exact(table)

y_max = max([sum(x) for x in pair1])
ax[0].text(0.5, y_max + 3, f"p = {p_fisher:.3f}", ha='center', va='bottom', fontsize=fontsize)

x_offset = 2.5
width = 0.35

vio = ax[2].violinplot(distribA, positions=[x_offset], widths=width, showmeans=False, showmedians=True)
ax[2].violinplot(distribB, positions=[x_offset+1], widths=width, showmeans=False, showmedians=True)

for pc in vio['bodies']:
    pc.set_facecolor(colors[0])
    pc.set_edgecolor('black')


for partname in ('cbars','cmins','cmaxes','cmedians'):
    vp = vio[partname]
    vp.set_edgecolor(colors[0])
    vp.set_linewidth(1)



dp, missed_p = zip(*vartype['DP'])
#ax[3].scatter(dp,missed_p,color='tab:orange',alpha=.8,s=2)

df = pd.DataFrame(vartype['DP'])

bins = range(0,350,50)

df[2] = pd.cut(
    df[0],
    bins=bins,
    #labels=range(1,len(bins)),
    labels=["<"+str(x) for x in bins[1:]],
    right=False,      # left-inclusive, right-exclusive
    include_lowest=True
)

print(df)


sys.exit()
sns.boxplot(data=df,x=2,y=1,ax=ax[3],color='tab:orange',fliersize=0)
#ax[3].set_xlim(0,300)
ax[3].set_ylim(-1,59)

#reg = LinearRegression().fit(np.array(dp).reshape(-1,1),missed_p)
#ax[3].axline(xy1=(0, reg.intercept_), slope=reg.coef_[0],color='black')
res = stats.spearmanr(dp,missed_p)
ax[3].text(2,100,"p = "+str(round(res[1],4)),fontsize=fontsize)

stat, p_rank = ranksums(distribA, distribB)
max_val = max(max(distribA), max(distribB))
ax[2].text(x_offset+0.5, max_val + 1, f"p = {p_rank:.3f}", ha='center', va='bottom', fontsize=fontsize)

ax[0].set_xticks([0, 1])#, x_offset, x_offset+1])
ax[1].set_xticks([0, 1])#, x_offset, x_offset+1])
ax[2].set_xticks([x_offset, x_offset+1])#, x_offset, x_offset+1])


ax[0].set_xticklabels(["SNV", "InDel"])
ax[1].set_xticklabels(["FF", "FFPE"])
ax[2].set_xticklabels(["All", "Missed"])

####
for i, color in enumerate(colors):
    vals = [bar[i] for bar in pair2]
    r = ax[1].bar(bar_positions, vals, bottom=bottoms, color=color, edgecolor="white")

    # annotate values inside bars
    for bar, val, bottom in zip(r, vals, bottoms):
        ax[1].text(
            bar.get_x() + bar.get_width()/2.,
            bottom + val/2.,
            str(val)+"%",
            ha='center', va='center', color='white', fontsize=fontsize, fontweight='bold')

    bottoms += vals

# Fisher exact test on contingency table
table = [pair2[0], pair2[1]]  # 2x2
odds, p_fisher = fisher_exact(table)

ax[1].text(0.5, 200+ 3, f"p = {p_fisher:.3f}", ha='center', va='bottom', fontsize=fontsize)

ax[0].axes.get_yaxis().set_visible(False)
ax[1].axes.get_yaxis().set_visible(False)
ax[2].set_ylabel("VAF (%)")


ax[2].spines['top'].set_visible(False) # hide x-axis line
ax[2].spines['bottom'].set_visible(False) # hide x-axis line
ax[2].spines['right'].set_visible(False) # hide x-axis line
ax[2].tick_params(axis='x', which='both', length=0)  # hide tick marks, keep labels


samplewise = vartype['samplewise']
gesamt = vari[vari['Position'].isin(tp_vars_gesamt)].drop_duplicates(subset=['Position'])['Sample'].value_counts()
#samplewise = {k: 100/(gesamt.get(k, 0)*len(standorte)) * samplewise.get(k, 0) for k in ['1_FF','2_FF','3_FF','4_FF','5_FF','5_FFPE','6_FF','6_FFPE']}
samplewise = {k: samplewise.get(k, 0) for k in ['1_FF','2_FF','3_FF','4_FF','5_FF','5_FFPE','6_FF','6_FFPE']}



samplewise = sorted(samplewise.items(), key=lambda item: item[1],reverse=True)
keys, values = zip(*samplewise)
keys = list(keys)
values = list(values)


for replace in ("1_FF", "1"), ("2_FF", "2"), ("3_FF", "3"), ("4_FF", "4"), ("5_FF", "5 (FF)"), ("6_FF", "6 (FF)"), ("5_FFPE", "5 (FFPE)"), ("6_FFPE", "6 (FFPE)"):
    keys[keys.index(replace[0])] = replace[1]

keys.append("7 (FF)")
keys.append("7 (FFPE)")

values.append(0)
values.append(0)

import matplotlib
matplotlib.rcParams.update({'font.size': 9})
ax[4].bar(keys,values,color='tab:orange')

ax[4].tick_params(axis='x', rotation=90)

for i in [0,1,4]:

    ax[i].spines['left'].set_visible(False)   # hide y-axis line
    ax[i].spines['bottom'].set_visible(False) # hide x-axis line
    ax[i].spines['top'].set_visible(False) # hide x-axis line
    ax[i].spines['right'].set_visible(False) # hide x-axis line
    ax[i].tick_params(axis='x', which='both', length=0)  # hide tick marks, keep labels

ax[4].spines['left'].set_visible(True) # hide x-axis line
ax[4].set_ylabel("Missed calls")

ax[3].spines['right'].set_visible(False) # hide x-axis line
ax[3].spines['top'].set_visible(False) # hide x-axis line
ax[3].set_ylabel("Missed calls (%)")
ax[3].set_xlabel("Coverage")

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

patch1 = mpatches.Patch(color='tab:orange', label='Missed variant calls')
patch2 = mpatches.Patch(color='tab:blue', label='Found calls')
#ax[0].legend(bbox_to_anchor=(1.5, 0),handles=[patch1,patch2])

plt.tight_layout()

plt.savefig("missing_type.pdf")

