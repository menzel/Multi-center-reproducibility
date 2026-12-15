import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import xlsxwriter as xl
import numpy as np
import random
import seaborn as sns

from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

vari= pd.read_csv("varianten_clean.csv")
reverse = {v:k.replace("DNPM_","") for k,v in replacement.items()}

#vari = vari[vari['Sample'] == '6_FFPE']


vari = vari.replace(replacement)

#############################

vari_ica = pd.read_csv("ICA_variants.csv")
vari_ica = vari_ica.replace(replacement)


gruende = ['Andere Alteration', 'Fehlerhaft gefiltert (z.b. falscher Schwellenwert)', 'Filter Calling (VAF/DP/AD/Quality/nicht PASS)', 'Filter Position (Intron/Genliste/Transkript)', 'Artefaktfilter', 'Populationsfrequenz', 'Keimbahn', 'Manuell gefiltert', 'Sonstiges (bitte beschreiben)']


print(len(" ".join(gruende)))

reasons = [
    "Other alteration",
    "Incorrectly filtered (e.g. wrong threshold)",
    "Filter calling (VAF / DP / AD / Quality / not PASS)",
    "Filter position (Intronic/genelist/Transcript)",
    "Artifact filter",
    "Population frequency",
    "Germline",
    "Manually filtered",
    "Other (please describe)"
]

cols = "ABCDEFGHIJKLMNOPQ"

bardata = []

def get_ica(df,standort):
    tmp = []

    for i, row in df.iterrows():

        ica = vari_ica[(vari_ica['sample'] == row['Sample'])&(vari_ica['site'] == standort)&(vari_ica['pos'] == float(row['Start']))]

        tmp.append(len(ica) > 0)
            
    return tmp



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
print(len(tp_vars))
len_all_tp_vars = len(tp_vars)

t = {}

for standort in standorte:

    if standort == 10:
        tp_vars = set(tmp[(tmp['count'] >= vmax)&~(tmp['sample'].str.contains("FFPE"))]['pos'])
        st_var = set(vari[vari['Standort'] == standort]['Position'])

        tp = len(st_var.intersection(tp_vars))
        fp = len(st_var.difference(tp_vars))
        fn = len(tp_vars.difference(st_var))

    elif standort == 20:
        tp_vars = set(tmp[(tmp['count'] >= vmax)&~(tmp['sample'].str.contains("FFPE"))]['pos'])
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

    elif standort == 5:

        tp_vars = set(tmp[(tmp['count'] >= vmax)&~(tmp['sample'].isin(["6_FF","5_FFPE"]))]['pos'])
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

    fn = 0
    tp = 0
    fp = 0

    st_var = set(vari[vari['Standort'] == standort]['Position'])

    tp = len(st_var.intersection(tp_vars))
    fp = len(st_var.difference(tp_vars))
    fn = len(tp_vars.difference(st_var))

    v = vari[vari['Position'].isin(tp_vars.difference(st_var))]
    median_vaf = v.groupby('Position')['VAF'].mean()
    v = v.drop_duplicates(subset='Position')

    v['Found with ICA'] = get_ica(v, standort)
    v = v['Sample,Chr,Start,Ende,Ref,Alt,Gen,Aminosaeure,cDNA,Position,Found with ICA'.split(',')]
    v = v.merge(median_vaf,left_on="Position",right_index=True,how='left')
    v = v['Sample,Chr,Start,Ende,Ref,Alt,Gen,Aminosaeure,cDNA,VAF,Found with ICA'.split(',')]
    v.columns = 'Sample,Chr,Start,Ende,Ref,Alt,Gen,Aminosaeure,cDNA,Mean VAF,Found with ICA'.split(',')
    v['Fehlgrund'] = ""
    v['Standort'] = standort
    v = v['Standort,Sample,Chr,Start,Ende,Ref,Alt,Gen,Aminosaeure,cDNA,Mean VAF,Found with ICA,Fehlgrund'.split(',')]


    workbook = xl.Workbook("missing/fehlende_varianten_"+reverse[standort]+"_"+str(standort)+".xlsx")
    sheet = workbook.add_worksheet("Somatische Varianten")
    #sheet_sv = workbook.add_worksheet("Strukturelle Varianten")

    k = 0
    j = 1
    for col in v.columns.tolist():
        sheet.write(cols[k]+str(j),str(col))
        k += 1

    sheet.write(cols[k]+"1", "Anmerkungen")

    j = 2
    for i, row in v.iterrows():
        k = 0
        for col in v.columns.tolist():
            sheet.write(cols[k]+str(j),str(row[col]))
            k += 1

        if standort == 17:
            val = {"validate": "list", "source" : reasons}
        else:
            val = {"validate": "list", "source" : gruende}
        sheet.data_validation("M"+str(j), val)

        j += 1

    w = [5,10,10,10,10,20,10,15,15,15,15,15,20,15]
    for i,col in enumerate(range(len(w))):
        sheet.set_column(col, col, w[i])


    workbook.close()

    #v.to_excel("missing/"+str(standort)+".xlsx",sheet_name="Missing")

    bardata.append({"Center" : standort, "Reported": tp, "Missing": len(v)-v['Found with ICA'].sum(), "Found with ICA": v['Found with ICA'].sum(),"Not analyzed": len_all_tp_vars-sum([tp,len(v)])})



bardata = pd.DataFrame(bardata)
print(bardata['Missing'].sum())
print(bardata['Found with ICA'].sum())
bardata= bardata.replace(replacement)
print(bardata)
bardata.to_csv("bardata.csv")

bardata['tmp'] = bardata['Reported'] +bardata['Not analyzed']

bardata = bardata.sort_values(by=['tmp'])
bardata = bardata.drop(columns=['tmp'])

fig, ax = plt.subplots(1,1,figsize=(8,2))

bar = bardata.plot(x="Center", y=["Reported", "Found with ICA" ,"Missing", "Not analyzed"], kind="bar", rot=0, stacked=True,ax=ax,color=['tab:green',       'teal','tab:orange','lightgrey'])

sns.despine()

bar.get_legend().remove()

ax.set_ylabel("Variant count")
plt.savefig("found_bars.pdf",bbox_inches='tight')


