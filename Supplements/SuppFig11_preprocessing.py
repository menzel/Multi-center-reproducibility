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

    print(dat1)
    print(dat1)

    dat1 = dat1.astype({'total': 'int','A_cn': 'int','B_cn': 'int','end' : 'int', 'start' : 'int'})
    dat2 = dat2.astype({'total': 'int','A_cn': 'int','B_cn': 'int','end' : 'int', 'start' : 'int'})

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


base = pybedtools.BedTool('base211.bed')

def fix_211(dat,sample):
    dat = join(dat,1)

    if len(dat) == 0:
        isec = base.to_dataframe(disable_auto_names=True, header=None)
    else:
        bed_a = pybedtools.BedTool.from_dataframe(dat.iloc[:,1:])
        #print(bed_a)
        #print(base)
        isec = base.subtract(bed_a).to_dataframe(disable_auto_names=True, header=None)

    isec.columns = ["chr","start","end"]

    if len(isec) == 0:
        return dat

    isec['sample'] = sample
    isec['total'] = 2
    isec['A_cn'] = 1
    isec['B_cn'] = 1

    dat = pd.concat([dat,isec])
    dat.sort_values(by=['chr','start'])
    return dat

##############################

cnv_wgs = pd.read_csv("data/cnv.csv",sep=',')
cnv_wgs.columns = ["source","sample","chr","start","end","total","A_cn","B_cn"]

def fix_chr(row):

    if 'chr' != row['chr'][:3]:
        return "chr"+row['chr']
    return row['chr']


cnv_wgs['chr'] = cnv_wgs.apply(fix_chr,axis=1)

cnv_wgs = cnv_wgs.replace("-","_",regex=True)
cnv_wgs['total'] = cnv_wgs['total'].replace("_","",regex=True)
cnv_wgs['total'] = cnv_wgs['total'].replace("-","",regex=True)
cnv_wgs['total'] = cnv_wgs['total'].replace("NA",np.nan,regex=True)


#rm hg38 data
cnv_wgs = cnv_wgs[cnv_wgs['source'] != 3]
cnv_wgs = cnv_wgs[cnv_wgs['source'] != 19]

sources = cnv_wgs["source"].unique()

cnv_wgs = cnv_wgs.replace(r'^\s*$', np.nan, regex=True)
cnv_wgs = cnv_wgs.dropna(subset=['total'])

cnv_wgs['A_cn'] = 1
cnv_wgs['B_cn'] = 1
cnv_wgs['total'] = cnv_wgs.apply(lambda x: int(round(float(x['total']),0)),axis=1) 

cnv_wgs = cnv_wgs.astype({'total': 'float','A_cn': 'float','B_cn': 'float','end' : 'int', 'start' : 'int'})

cnv_wgs = cnv_wgs[cnv_wgs['sample'].isin(["1_FF","2_FF","3_FF","4_FF"])]


##

cnv_wes = pd.read_csv("data/cnv_WES.csv",sep=',')
cnv_wes.columns = ["source","sample","chr","start","end","total","A_cn","B_cn"]


cnv_wes = cnv_wes.replace(r'^\s*$', np.nan, regex=True)
cnv_wes = cnv_wes.dropna()
cnv_wes = cnv_wes.astype({'total': 'float','A_cn': 'float','B_cn': 'float'})


cnv_wes['A_cn'] = cnv_wes.apply(lambda x: int(round(x['A_cn'],0)),axis=1)
cnv_wes['B_cn'] = cnv_wes.apply(lambda x: int(round(x['B_cn'],0)),axis=1)
cnv_wes['total'] = cnv_wes.apply(lambda x: int(round(x['total'],0)),axis=1)

cnv_wes = cnv_wes.astype({'total': 'int','A_cn': 'int','B_cn': 'int'})
cnv_wes = cnv_wes[cnv_wes['sample'].isin([17,18,19,20])]

def tr_sample(row):

    s = row['sample']

    if s == 17:
        return "1_FF"

    if s == 18:
        return "2_FF"

    if s == 19:
        return "3_FF"

    if s == 20:
        return "4_FF"

    else:
        print(s)

cnv_wes['sample'] = cnv_wes.apply(tr_sample,axis=1)


##############################


cnv_wgs_ica = pd.read_csv("data/ICA_cnvs.csv",sep=',')
cnv_wgs_ica.columns = ["chr","start","end","total","A_cn","B_cn","source","sample"]

cnv_wgs_ica = cnv_wgs_ica[cnv_wgs_ica['sample'].isin(["1_FF","2_FF","3_FF","4_FF"])]

#cnv_wgs_ica = cnv_wgs_ica.replace(r'^\s*$', np.nan, regex=True)
#cnv_wgs_ica = cnv_wgs_ica.dropna()
cnv_wgs_ica = cnv_wgs_ica.astype({'total': 'float','A_cn': 'float','B_cn': 'float'})

if True:
    cnv_wgs_ica['A_cn'] = cnv_wgs_ica.apply(lambda x: int(round(x['A_cn'],0)),axis=1)
    cnv_wgs_ica['B_cn'] = cnv_wgs_ica.apply(lambda x: int(round(x['B_cn'],0)),axis=1)
    cnv_wgs_ica['total'] = cnv_wgs_ica.apply(lambda x: int(round(x['total'],0)),axis=1)

cnv_wgs_ica = cnv_wgs_ica.astype({'total': 'int','A_cn': 'int','B_cn': 'int'})


##############################

cnv_wes_central = pd.read_csv("data/cnv.csv",sep='\t')
cnv_wes_central.columns = ["source","sample","chr","start","end","total","A_cn","B_cn",'ploidy']
cnv_wes_central = cnv_wes_central[["source","sample","chr","start","end","total","A_cn","B_cn"]]

cnv_wes_central = cnv_wes_central.replace(r'^\s*$', np.nan, regex=True)
cnv_wes_central = cnv_wes_central.dropna()
cnv_wes_central = cnv_wes_central.astype({'total': 'float','A_cn': 'float','B_cn': 'float','end': 'int'})

if True:
    cnv_wes_central['A_cn'] = cnv_wes_central.apply(lambda x: int(round(x['A_cn'],0)),axis=1)
    cnv_wes_central['B_cn'] = cnv_wes_central.apply(lambda x: int(round(x['B_cn'],0)),axis=1)
    cnv_wes_central['total'] = cnv_wes_central.apply(lambda x: int(round(x['total'],0)),axis=1)

cnv_wes_central = cnv_wes_central.astype({'total': 'int','A_cn': 'int','B_cn': 'int'})

print(cnv_wes_central)
print(cnv_wes_central.dtypes)

cnv_wes_central = cnv_wes_central[~((cnv_wes_central['A_cn'] == 1)&(cnv_wes_central['B_cn'] == 1))]

cnv_wes_central['sample'] = cnv_wes_central.apply(tr_sample,axis=1)


print(cnv_wgs)
print(cnv_wes)

stats = []
panels = ['WES local', "WGS local", "WGS central", "WES central"]

for i,cnv in enumerate([cnv_wes, cnv_wgs,cnv_wgs_ica, cnv_wes_central]):

    panel = panels[i]


    sources = cnv["source"].unique()

    stat = []

    match_sum = 0
    dup_sum = 0
    div_sum = 0

    print(sources)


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
                dat1 = fix_211(dat1,sample)
                dat1 = dat1[["sample","chr","start","end","total","A_cn","B_cn"]]
                save[str(sample)+":"+str(source1)] = dat1

            if len(dat1) == 0:
                continue

            ploidy1 = calc_ploidy(dat1)

            for j,source2 in enumerate(sources[i+1:]):

                if str(sample)+":"+source2 in save:
                    dat2 = save[str(sample)+":"+source2]
                else:
                    dat2 = cnv[(cnv["sample"] == sample) & (cnv["source"] == source2)]
                    dat2 = fix_211(dat2,sample)
                    dat2 = dat2[["sample","chr","start","end","total","A_cn","B_cn"]]
                    save[str(sample)+":"+source2] = dat2

                ploidy2 = calc_ploidy(dat2)

                if ploidy1 == -1 or ploidy2 == -1:
                    continue

                delta_p = abs(ploidy1 - ploidy2) 
                diffs = eval_cnvs(dat1,dat2)

                for d in diffs.keys():
                    dat.append([delta_p,d,diffs[d]])

        dat = pd.DataFrame(dat)
        if len(dat) == 0:
            print("Nothing to compare " + str(sample), str(source1), str(source2))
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

    stat['panel'] = panel


    stat['tmp'] = stat['Match'] + stat['Duplication Match']

    stat = stat.sort_values(by=['tmp'])
    stat = stat.drop(['tmp'],axis=1)

    stat.to_csv("stat.csv")

    s = match_sum+ dup_sum+ div_sum

    print(match_sum, 100/s*match_sum)
    print(dup_sum, 100/s*dup_sum)
    print(div_sum, 100/s*div_sum)


    stats.append(stat)

stats = pd.concat(stats)

stats.to_csv("dat_wes_vs_wgs.csv")
