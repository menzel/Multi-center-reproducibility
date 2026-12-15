import matplotlib
matplotlib.use('tkagg')
import matplotlib.pyplot as plt
import sys
import pandas as pd 
import numpy as np
import matplotlib.cm as cm
import matplotlib as mpl
from pybedtools import BedTool
import pybedtools 

genes_bed = BedTool("genes.bed")
genes_bed38 = BedTool("genes_hg38.bed")

oncokb = pd.read_csv("oncokb_biomarker_drug_associations.tsv",sep='\t')
oncokb = oncokb[oncokb["Alterations"].isin(["Amplification"])]
oncokb= oncokb.drop_duplicates(subset=['Gene'])

cnv = pd.read_csv("data/cnv.csv",sep=',')
cnv['CN_A'] = 0
cnv['CN_B'] = 0
cnv = cnv[cnv['Ende'] != '#REF!']
cnv = cnv[cnv['Start'] != '#REF!']

cnv["CN"] = cnv["CN"].replace("_", "",regex=True)

cnv = cnv.dropna(subset=['CN','Start'])
cnv = cnv.astype({'CN': 'float','CN_A': 'float','CN_B': 'float','Ende': 'int','Start': 'int'})

cnv['CN_A'] = cnv.apply(lambda x: int(round(x['CN_A'],0)),axis=1)
cnv['CN_B'] = cnv.apply(lambda x: int(round(x['CN_B'],0)),axis=1)
cnv['CN'] = cnv.apply(lambda x: int(round(x['CN'],0)),axis=1)

cnv.columns = ["source","sample","chr","start","end","total", "A_cn","B_cn"]

cnv['source'] = cnv['source'].replace(replacement)

cnv = cnv.astype({'source': 'str'})


def overall(data):
    tmp = {}

    if len(data) == 0:
        return 0

    covered_region_size = sum([row['end'] - row['start'] for i,row in data.iterrows()])

    missed_region = 2688566417-covered_region_size

    for total in data['total'].unique():
            tmp[total] = sum([row['end'] - row['start'] for i,row in data[data['total'] == total].iterrows()])

    if missed_region > 0:
        tmp[2] = missed_region + tmp.get(2,0)

    return max(tmp, key=tmp.get)

content = pd.DataFrame()
centers = list(cnv["source"].unique())
save_overall = {}
cn_nums = {}
save = {}

l = set(oncokb['Gene'])

for e,expected in enumerate(l):
    print(expected, e, len(l))

    if expected in oncokb['Gene']:
        alt = oncokb[oncokb['Gene'] == expected]["Alterations"].values[0]
    else:
        alt = "unknown"

    for sample in cnv["sample"].unique():

        tmp = {"sample": sample, "gene": expected,'alt': alt}

        for i,source in enumerate(centers):

            if str(sample)+"_"+source in save:
                res = save[str(sample)+"_"+source]
                overall_cn = cn_nums[str(sample)+"_"+source]
            else:

                dat = cnv[(cnv["sample"] == sample) & (cnv["source"] == source)]
                dat = dat[["chr","start","end","total"]]

                if len(dat) > 0:
                    overall_cn = overall(dat)
                    cn_nums[str(sample)+"_"+source] = overall_cn

                    dat['total'] = dat['total'] - overall_cn

                    r1 = pybedtools.BedTool.from_dataframe(dat)

                    if int(source) in [14,17,21,22,3,19,25]: #hg38 centers
                        res = r1.intersect(genes_bed38,wao=True).to_dataframe()
                    else:
                        res = r1.intersect(genes_bed,wao=True).to_dataframe()

                    if len(res) > 0:
                        res = res.astype({'name': 'int32'})
                        res = res.groupby(['thickEnd','name']).size().reset_index().rename(columns={0:'count'})

                    save[str(sample)+"_"+source] = res

            if len(res) > 0 and len(res[res['thickEnd'] == expected]) > 0:


                if res[res['thickEnd'] == expected]['name'].values[0] > 2:
                    tmp[source] = res[res['thickEnd'] == expected]['name'].values[0] + overall_cn

                elif res[res['thickEnd'] == expected]['name'].values[0] > 0:
                    tmp[source] = -1*(res[res['thickEnd'] == expected]['name'].values[0] + overall_cn)

                    continue

        content = content.append(tmp,ignore_index=True)

content = content.sort_values(by=['sample','gene'],ascending=False)
content = content.set_index(['sample','gene','alt'])
content = content[content.any(axis=1)]

print(content)
#content = content[content.isnull().sum(axis=1) <= 5]
content = content[content.isnull().sum(axis=1) < len(content.columns)-5]
print(content)

print("Gesamt ",len(content)*len(content.columns))
print("isnull ",content.isnull().sum().sum())


content = content[sorted(content.columns,key=lambda x: int(x))]

############################
############################
############################


import matplotlib.patches as patches

def draw_square(x,y,v,col,ax):

    if v < 0:
        col='lightcoral'

    rect = patches.Rectangle((y*.37,x*2.7), .3, 2.3, linewidth=0.1, edgecolor=col, facecolor=col, alpha=1)
    ax.add_patch(rect)

    text = str(int(round(abs(v),0)))


    if len(text) == 1:
        text = " "+ text
    plt.text(0.05+y*.37,x*2.7+0.6,text,fontsize = 4,color='white')

fig, ax = plt.subplots(1,1,figsize=(3,8))

n = 0

for i,row in content.iterrows():

    for j,center in enumerate(row.index):
        if row[center] == row[center]:
            col= 'firebrick'
            draw_square(n,j,row[center],col,ax)
    n+=1

center_count = len(content.columns)

for i,amp in enumerate(center_count-content.isnull().sum(axis=1)):

    ampp = int(round(100/center_count*amp,0))
    off = "".join([" "]*(2-len(str(ampp))))
    ax.text((center_count)*.37,0.5+i*2.7, str(amp) + off+" ("+str(ampp)+"%)",fontsize=4)

    print(ampp)


ax.set_xlim(0,8)
ax.set_ylim(0,200)

ax.set_yticks([],[]);
ax.set_xticks([],[]);


content = content.reset_index()
content = content.sort_values(by=['sample','gene'],ascending=True)
content = content.set_index(['sample','gene','alt'])

samples = content.index.get_level_values('sample')

lasts = ""
for i,gene in enumerate(content.index.get_level_values('gene')):
    sample = str(samples[i])

    if lasts == sample:
        text =  "               " + gene
    else:
        if len(sample) == 4:
            text = sample + "        " + gene
        else:
            text = sample + "    " + gene
        lasts = sample

    plt.text(-2.0,len(content.index.get_level_values('gene'))*2.7-i*2.7-2.3,text,fontsize=4)

for i,c in enumerate(content.columns):
    plt.text(i*.37,n*2.7,c,rotation=0,fontsize=4)

metric_list = list(content.index.get_level_values('gene'))

plt.text(-1.9,n*2.7,'Case',fontsize=4,rotation=0)
plt.text(-1.1,n*2.7,'Gene',fontsize=4,rotation=0)

############################
############################
############################

ax.spines['left'].set_visible(False)
ax.spines['top'].set_visible(False)
ax.spines['bottom'].set_visible(False)
ax.spines['right'].set_visible(False)

ax.xaxis.tick_top()
ax.tick_params(left=False)
ax.tick_params(top=False)

plt.savefig("cnv_clinical_oncokb_amp.pdf",bbox_inches='tight')

