import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import random
from scipy import stats
import seaborn as sns

import matplotlib
matplotlib.rcParams.update({'font.size': fontsize})

from sklearn.linear_model import LinearRegression

from scipy.stats import fisher_exact

from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

vari = pd.read_csv("varianten_clean.csv")
vari = vari.replace(replacement)

mane = pd.read_csv("MANE.GRCh38.v1.4.summary.txt",sep='\t')
mane['RefSeq_nuc'] = mane.apply(lambda x: x['RefSeq_nuc'].split(".")[0],axis=1)
mane_refseq = list(mane['RefSeq_nuc'])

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

svars = set(tmp[tmp['count'] == 1]['pos'])

print(len(svars))

def is_deviant_transcript(row):
    other_muts = vari[vari['Gen'] == row['Gen']]

    try:
        main_transcript = other_muts['NM-Nummer'].value_counts().index[0]
        return row['NM-Nummer'] != main_transcript
    except:
        return False

vari['VAF'] += 0.001
vari['supporting_reads'] = vari.apply(lambda x: x['Coverage']/(100/x['VAF']),axis=1)


vari['NM-Nummer'] = vari.apply(lambda x: str(x['NM-Nummer']).split('.')[0],axis=1)
vari['isMANE'] = vari.apply(lambda x: x['NM-Nummer'] in mane_refseq,axis=1)
vari['gene_has_MANE'] = vari.apply(lambda x: x['Gen'] in mane['symbol'].to_list(),axis=1)
vari['is_deviant_transcript'] = vari.apply(is_deviant_transcript,axis=1)

print(vari)

single_vari= vari[vari['Position'].isin(svars)]
single_vari.to_csv("variants_deviant_transcripts.csv")
print(single_vari['Standort'].value_counts())

t = []


vartype = {}
vartype['Missense'] = 0
vartype['missed'] = 0
vartype['InDel'] = 0
vartype['FF'] = 0
vartype['FFPE'] = 0
vartype['VAF'] = []

vartype['deviant_transcript'] = 0
vartype['main_transcript'] = 0

vartype['MANE'] = 0
vartype['not_MANE'] = 0

samples = vari['Sample'].unique()
vartype['samplewise'] = {sample : 0 for sample in samples}

for svar in svars:

    v = vari[vari['Position'] == svar]

    vartype['Missense'] += len(v[v['Type'] == 'Missense'])
    vartype['InDel'] += len(v[v['Type'] == 'InDel'])

    vartype['FF'] += len(v[v['Sample'].str.contains("_FF")])
    vartype['FFPE'] += len(v[v['Sample'].str.contains("_FFPE")])

    vafs = v['VAF'].to_list()
    vartype['VAF'].append(vafs[0])
    dict1 = v['Sample'].value_counts().to_dict()
    dict2 = vartype['samplewise']

    if v['gene_has_MANE'].iloc[0] and not v['isMANE'].iloc[0]:
        vartype['not_MANE'] += 1
    else:
        vartype['MANE'] += 1

    if v['is_deviant_transcript'].iloc[0]:
        vartype['deviant_transcript'] += 1
    else:
        vartype['main_transcript'] += 1

    vartype['samplewise'] = {k: dict1.get(k, 0) + dict2.get(k, 0) for k in set(dict1) | set(dict2)}
    
print(len(svars))
print(vartype['Missense'], vartype['InDel'])
print(vartype['FFPE'], vartype['FF'])
print('mean VAF',np.mean(vartype['VAF']))
print(vartype['samplewise'])

print(vartype['deviant_transcript'])
print(vartype['main_transcript'])

print(vartype['not_MANE'])
print(vartype['MANE'])

vari = vari[~(vari['Position'].isin(svars))]


other_is_deviant = len(vari[vari['is_deviant_transcript']])
other_not_deviant = len(vari[~(vari['is_deviant_transcript'])])

print(other_is_deviant)
print(other_not_deviant)



fig, ax = plt.subplots(1, 3, figsize=(5, 1), sharey=False)

bar_positions = np.arange(2)
bottoms = np.zeros(2)

fontsize = 0.8


x_offset = 2.5
width = 0.35

#############3

distribA = single_vari['supporting_reads']
print("mean supporting reads", distribA.median())
vio = ax[0].violinplot(distribA, positions=[x_offset], widths=width, showmeans=False, showmedians=True)#,color='sandybrown')

color = 'gold'

for pc in vio['bodies']:
    pc.set_facecolor('gold')
    pc.set_edgecolor('black')


for partname in ('cbars','cmins','cmaxes','cmedians'):
    vp = vio[partname]
    vp.set_edgecolor('goldenrod')
    vp.set_linewidth(1)


ax[0].set_xticks([x_offset, x_offset+1])#, x_offset, x_offset+1])
ax[0].set_xticklabels(["", ""])
ax[0].set_ylabel("Supporting reads")
ax[0].spines['top'].set_visible(False) # hide x-axis line
ax[0].spines['bottom'].set_visible(False) # hide x-axis line
ax[0].spines['right'].set_visible(False) # hide x-axis line
ax[0].tick_params(axis='x', which='both', length=0)  # hide tick marks, keep labels

ax[0].set_ylim([0,30])




#############
distribA = vartype['VAF']
vio = ax[1].violinplot(distribA, positions=[x_offset], widths=width, showmeans=False, showmedians=True)#,color='sandybrown')

color = 'gold'

for pc in vio['bodies']:
    pc.set_facecolor('gold')
    pc.set_edgecolor('black')


for partname in ('cbars','cmins','cmaxes','cmedians'):
    vp = vio[partname]
    vp.set_edgecolor('goldenrod')
    vp.set_linewidth(1)


ax[1].set_xticks([x_offset, x_offset+1])#, x_offset, x_offset+1])
ax[1].set_xticklabels(["", ""])
ax[1].set_ylabel("VAF (%)")
ax[1].spines['top'].set_visible(False) # hide x-axis line
ax[1].spines['bottom'].set_visible(False) # hide x-axis line
ax[1].spines['right'].set_visible(False) # hide x-axis line
ax[1].tick_params(axis='x', which='both', length=0)  # hide tick marks, keep labels


samplewise = vartype['samplewise']
samplewise = {k: samplewise.get(k, 0) for k in ['1_FF','2_FF','3_FF','4_FF','5_FF','5_FFPE','6_FF','6_FFPE','7_FF','7_FFPE']}
print(samplewise)

samplewise = sorted(samplewise.items(), key=lambda item: item[1],reverse=True)
keys, values = zip(*samplewise)
keys = list(keys)
values = list(values)

print(keys)

for replace in ("1_FF", "1"), ("2_FF", "2"), ("3_FF", "3"), ("4_FF", "4"), ("5_FF", "5 (FF)"), ("6_FF", "6 (FF)"), ("5_FFPE", "5 (FFPE)"), ("6_FFPE", "6 (FFPE)"), ("7_FFPE", "7 (FFPE)"), ("7_FF", "7 (FF)"):
    keys[keys.index(replace[0])] = replace[1]

ax[2].bar(keys,values,color=color)
ax[2].tick_params(axis='x', rotation=90)

for i in [0,1,2]:

    ax[i].spines['left'].set_visible(False)   # hide y-axis line
    ax[i].spines['bottom'].set_visible(False) # hide x-axis line
    ax[i].spines['top'].set_visible(False) # hide x-axis line
    ax[i].spines['right'].set_visible(False) # hide x-axis line
    ax[i].tick_params(axis='x', which='both', length=0)  # hide tick marks, keep labels

ax[0].spines['left'].set_visible(True) # hide x-axis line
ax[1].spines['left'].set_visible(True) # hide x-axis line
ax[2].spines['left'].set_visible(True) # hide x-axis line
ax[2].set_ylabel("Missed calls (%)")

plt.savefig("single_center_type.pdf",bbox_inches='tight')

