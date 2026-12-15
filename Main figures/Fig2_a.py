import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import math
import random
import seaborn as sns
import matplotlib

from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

vari= pd.read_csv("varianten_clean.csv")

#############################

dat = {}

standorte = vari['Standort'].unique()
print(len(standorte))
lens = []

endpoint = 19

for n in range(0,endpoint):


    tmp = []

    for var in vari['Position'].unique():
        v = vari[vari['Position'] == var]

        t = {}
        t['pos'] = var
        t['sample'] = var.split(":")[0]
        t['count'] = len(v['Standort'].unique())

        tmp.append(t)

    tmp = pd.DataFrame(tmp)
    vmax = 23-n

    tp_vars = set(tmp[tmp['count'] >= vmax]['pos'])

    lens.append(len(tp_vars))

    print(n,len(tp_vars))
    tmp[tmp['count'] >= vmax].to_csv("tmp_cons5.csv")

    t = {}
    for standort in standorte:

        fn = 0
        tp = 0
        fp = 0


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

        if tp+fn > 0:
            tpr  = tp/(tp+fn)
            t[standort] = tpr

    dat[n] = t

dat = pd.DataFrame(dat).T

fig,ax = plt.subplots(1,1,figsize=(5,5))

endpoint -= 1


cov = pd.read_csv("data/median_coverages.csv",index_col=0)

colors = ['grey','tab:red', 'darkorange', 'limegreen', 'darkgreen','darkgreen']

for site in dat.columns:
    y = dat[site]

    if site in cov.index:
        color = colors[math.floor((cov.loc[site].values[0]/50))]
        ax.plot(dat.index, y, color=color)
    else:
        ax.plot(dat.index, y, color='dimgrey')
        print("Missing DP for Center "+ str(site))


plt.legend([],[], frameon=False)

dat = dat.T
dat = dat.sort_values(by=[endpoint])
dat = dat.T

print(dat.loc[endpoint,])
print(dat.loc[endpoint,].mean())

prev = -10
offset = 0

for standort in dat.columns[::-1]:
    y = dat.loc[endpoint,standort]-0.01

    y = y#-offset

    if prev-y > 0.02:
        offset = 0 # max(0, offset - abs(prev-y))
    else:
        offset += 0.009

    plt.plot([endpoint+.2,endpoint+2], [dat.loc[endpoint,standort], 0.01+y-offset],color='grey',linestyle='--')

    ax.text(endpoint+2,y-offset,standort,fontsize=8)

    prev = y-offset

ax.text(1,1.09, "Reference variant counts:",fontsize=8)

for i,l in enumerate(lens):
    ax.text(i+1,1.05,str(l),fontsize=6)

ax.set_xticks(range(1,20),range(5,24)[::-1])

ax.set_ylabel("Positive percentage agreement")
ax.set_xlabel("Found by (of 23 centers)")

sns.despine()

from matplotlib.lines import Line2D

custom_lines = [Line2D([0], [0], color=colors[0], lw=4),
                Line2D([0], [0], color=colors[1], lw=4),
                Line2D([0], [0], color=colors[2], lw=4),
                Line2D([0], [0], color=colors[3], lw=4),
                Line2D([0], [0], color=colors[4], lw=4)]

ax.legend(custom_lines, ['unknown', '50-99x', '100-149x','150-199x', '>200x'])
ax.get_legend().set_title("Median coverage:")
plt.savefig("tpr.pdf",bbox_inches='tight')
plt.clf()
lens = pd.Series(lens)
fig, ax = plt.subplots(1,1,figsize=(4,1))
lens.plot.bar(ax=ax)
sns.despine()
plt.savefig("ref_bars.pdf",bbox_inches='tight')


