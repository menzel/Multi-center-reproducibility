#!/usr/bin/env python3

import matplotlib
matplotlib.use('tkagg')
import pandas as pd
import math
import sys
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.gridspec import GridSpec
import pybedtools


import warnings
warnings.filterwarnings('ignore')

## join adjacent intervals with same CN 
def join(dat, sizelimit):

    if len(dat) == 0:
        return dat
        
    new = []

    chrom = ""
    cna = -1
    cnb = -1
    start = -1 
    end = -1

    for i,s in dat.iterrows():
        if s["chr"] == chrom and s["B_cn"] == cnb and s["A_cn"] == cna:
            end = s["end"]
        else:
            if start > max(0,sizelimit):
                new.append([chrom, start,end, (cna+cnb), cna, cnb])
            chrom  = s["chr"] 
            cnb = s["B_cn"]
            cna = s["A_cn"]
            start = s["start"]
            end = s["end"]

    if start > max(0,sizelimit):
        new.append([chrom, start,end, (cna+cnb), cna, cnb])

    df = pd.DataFrame(new)

    if len(df) == 0:
        return df

    df.columns = ["chr", "start", "end", "total", "A_cn", "B_cn"]
    df['sample'] = dat['sample'].values[0]
    df = df[["sample","chr", "start", "end", "total", "A_cn", "B_cn"]]

    return df




def eval_cnvs(dat1,dat2):

    if len(dat1.iloc[:,1:]) == 0 or len(dat2.iloc[:,1:]) == 0:
        return -1

    dat1 = dat1.drop(['sample'],errors='ignore',axis=1)
    dat2 = dat2.drop(['sample'],errors='ignore',axis=1)

    dat1 = dat1.dropna(subset=["total"])
    dat2 = dat2.dropna(subset=["total"])

    bed_a = pybedtools.BedTool.from_dataframe(dat1)
    bed_b = pybedtools.BedTool.from_dataframe(dat2)

    isec = bed_a.intersect(bed_b,wb=True).to_dataframe(disable_auto_names=True, header=None)



    if len(isec) == 0:
        return {}

    isec.columns = ["Chromosome", "start","end","total_cn_a","A_cn_a","B_cn_a","Chromosome_b","Start_b","End_b", "total_cn_b","A_cn_b","B_cn_b"]

    tmp = {n:0 for n in set(np.abs(isec['total_cn_a'] - isec['total_cn_b'])) }

    for i,row in isec.iterrows():
        delta = np.abs(row['total_cn_a'] - row['total_cn_b'])
        length = row['end'] - row['start'] 

        tmp[delta] += length

    return tmp


def calc_ploidy(dat):
    lengths = {}

    for cn in sorted(dat["total"].unique()):
        if cn > 0:
            sub = dat[dat["total"] == cn] 
            lengths[cn] = sum(sub["end"] - sub["start"])

    
    if len(lengths) == 0:
        return -1
    return max(lengths, key=lengths.get)


##############################

cnv = pd.read_csv("data/cnv.csv",sep=',')
cnv.columns = ["source","sample","chr","start","end","total","A_cn","B_cn"]


def fix_chr(row):

    if 'chr' != row['chr'][:3]:
        return "chr"+row['chr']
    return row['chr']


cnv['chr'] = cnv.apply(fix_chr,axis=1)

cnv = cnv.replace("-","_",regex=True)
cnv['total'] = cnv['total'].replace("_","",regex=True)
cnv['total'] = cnv['total'].replace("-","",regex=True)
cnv['total'] = cnv['total'].replace("NA",np.nan,regex=True)


#rm hg38 data 
cnv = cnv[cnv['source'] != 'Bonn_Pathologie']
cnv = cnv[cnv['source'] != 'UKSH']
cnv = cnv[cnv['source'] != 'Berlin']
cnv = cnv[cnv['source'] != 'Dresden']
cnv = cnv[cnv['source'] != 'Tuebingen']
cnv = cnv[cnv['source'] != 'Lund']

sources = cnv["source"].unique()
print(sources)

cnv = cnv.replace(r'^\s*$', np.nan, regex=True)
cnv = cnv.dropna(subset=['total'])

#cnv['A_cn'] = 1#cnv.apply(lambda x: int(round(x['A_cn'],0)),axis=1) 
#cnv['B_cn'] = 1#cnv.apply(lambda x: int(round(x['B_cn'],0)),axis=1) 
#cnv['total'] = cnv.apply(lambda x: int(round(float(x['total']),0)),axis=1) 

cnv = cnv.astype({'total': 'float','A_cn': 'float','B_cn': 'float','end' : 'int', 'start' : 'int'})

print(cnv)
print(cnv.dtypes)

sources = cnv["source"].unique()

stat = []

match_sum = 0
dup_sum = 0
div_sum = 0

print(sources)


def direct_similarity(diffs,delta_p):


    dat = []
    for d in diffs.keys():
        dat.append([delta_p,d,diffs[d]])

    dat = pd.DataFrame(dat)
    if len(dat)  == 0:
        return ""

    dat.columns = ['delta_genome','delta_interval','length']

    tmp = np.zeros((5,12))

    for g in range(0,5):
        for c in range(0,12):

            sub = dat[(dat['delta_genome'] == g)&(dat['delta_interval'] == c)]
            tmp[g,c] = round(sum(sub['length'])/1000000,0)

    total = np.sum(tmp)
    
    m = round(100*sum(tmp[:,0])/total,0)
    dup = round(100*(np.trace(tmp) - tmp[0,0])/total,2)
    #div = round(100*(total - (np.trace(tmp) - tmp[0,0] + sum(tmp[:,0])))/total,2)
    up = round(100*(np.triu(tmp).sum() - np.trace(tmp))/total,2)
    low = round(100*(np.tril(tmp).sum() - (np.trace(tmp)-tmp[0,0]) - sum(tmp[:,0]))/total,2)


    d = 100-m+dup
    
    return str(m) + "\t" + str(dup) + "\t" + str(d)



for sample in cnv["sample"].unique():
    print(sample)
    dat = []

    cnv = cnv.sort_values(by=["chr","start"])

    save = {}

    for i,source1 in enumerate(sources):
        if str(sample)+":"+str(source1) in save:
            dat1 = save[str(sample)+":"+source1]
        else:
            dat1 = cnv[(cnv["sample"] == sample) & (cnv["source"] == source1)]
            dat1 = dat1[["sample","chr","start","end","total","A_cn","B_cn"]]
            save[str(sample)+":"+str(source1)] = dat1

        if len(dat1) == 0:
            continue

        ploidy1 = calc_ploidy(dat1)

        for j,source2 in enumerate(sources[i+1:]):

            if source1 == source2:
                continue

            if str(sample)+":"+source2 in save:
                dat2 = save[str(sample)+":"+source2]
            else:
                dat2 = cnv[(cnv["sample"] == sample) & (cnv["source"] == source2)]
                dat2 = dat2[["sample","chr","start","end","total","A_cn","B_cn"]]
                save[str(sample)+":"+source2] = dat2

            ploidy2 = calc_ploidy(dat2)

            if ploidy1 == -1 or ploidy2 == -1:
                continue

            delta_p = abs(ploidy1 - ploidy2) 
            diffs = eval_cnvs(dat1,dat2)
            print(sample,source1,source2,direct_similarity(diffs,delta_p),sep='\t')

            for d in diffs.keys():
                dat.append([delta_p,d,diffs[d]])

    dat = pd.DataFrame(dat)

    if len(dat) == 0:
        print("Nothing to compare " + sample, source1, source2)
        continue

    dat.columns = ['delta_genome','delta_interval','length']

    tmp = np.zeros((5,12))

    for g in range(0,5):
        for c in range(0,12):

            sub = dat[(dat['delta_genome'] == g)&(dat['delta_interval'] == c)]
            tmp[g,c] = round(sum(sub['length'])/1000000,0)

    total = np.sum(tmp)
    
    m = round(100*sum(tmp[:,0])/total,0)
    dup = round(100*(np.trace(tmp) - tmp[0,0])/total,2)
    #div = round(100*(total - (np.trace(tmp) - tmp[0,0] + sum(tmp[:,0])))/total,2)
    up = round(100*(np.triu(tmp).sum() - np.trace(tmp))/total,2)
    low = round(100*(np.tril(tmp).sum() - (np.trace(tmp)-tmp[0,0]) - sum(tmp[:,0]))/total,2)

    match_sum += sum(tmp[:,0])
    dup_sum +=  (np.trace(tmp) - tmp[0,0])
    div_sum += (np.triu(tmp).sum() - np.trace(tmp)) + (np.tril(tmp).sum() - (np.trace(tmp)-tmp[0,0]) - sum(tmp[:,0]))

    s = 100/(m+dup+up+low)
    m = m*s
    dup = dup*s
    up = up*s
    low = low*s

    stat.append([sample, m, dup,up+low])


stat = pd.DataFrame(stat)
stat.columns = ["sample","Match", "Duplication Match", "Divergent"]
stat= stat.set_index("sample")
stat = stat.sort_values(by=['Match'])

stat['tmp'] = stat['Match'] + stat['Duplication Match']

stat = stat.sort_values(by=['tmp'])
stat = stat.drop(['tmp'],axis=1)

stat.to_csv("stat.csv")

s = match_sum+ dup_sum+ div_sum

print(match_sum, 100/s*match_sum)
print(dup_sum, 100/s*dup_sum)
print(div_sum, 100/s*div_sum)

stat = stat.reset_index()

stat = stat.replace("1_FF", "1")
stat = stat.replace("2_FF", "2")
stat = stat.replace("3_FF", "3")
stat = stat.replace("4_FF", "4")
stat = stat.replace("5_FF", "5 (FF)")
stat = stat.replace("6_FF", "6 (FF)")
stat = stat.replace("7_FF", "7 (FF)")
stat = stat.replace("5_FFPE", "5 (FFPE)")
stat = stat.replace("6_FFPE", "6 (FFPE)")
stat = stat.replace("7_FFPE", "7 (FFPE)")

print(stat)
stat = stat.set_index("sample")


plot = stat.plot.barh(stacked=True,color={"Match": "green", "Duplication Match" : "tab:purple", "Divergent" : "tab:red"},width=.8,alpha=.6)


plot.legend(["Match ("+ str(int(round(100/s*match_sum))) +"%)", "Duplication Match ("+            str(int(round(100/s*dup_sum))) +"%)" , "Divergent (" + str(int(round(100/s*div_sum,0))) + "%)"])


sns.despine()

plt.xlabel("Basepairs (%)")
plt.ylabel("Case")

plt.savefig("reason_by_case.pdf",bbox_inches='tight')

