import pandas as pd
import matplotlib.pyplot as plt
import math
import seaborn as sns
import numpy as np
import random
import seaborn as sns
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.legend_handler import HandlerBase
from matplotlib.patches import Rectangle
from matplotlib.collections import PatchCollection

class HandlerColormap(HandlerBase):
    def __init__(self, cmap, num_stripes=8, **kw):
        HandlerBase.__init__(self, **kw)
        self.cmap = cmap
        self.num_stripes = num_stripes
    def create_artists(self, legend, orig_handle,
                       xdescent, ydescent, width, height, fontsize, trans):
        stripes = []
        for i in range(self.num_stripes):
            #s = Rectangle([xdescent + i * width / self.num_stripes, ydescent], width /      self.num_stripes, height, fc=self.cmap((2 * i + 1) / (2 * self.num_stripes)),                transform=trans)

            height = 80

            s = Rectangle(
                [xdescent, ydescent + i * height / self.num_stripes],
                width, height / self.num_stripes,
                fc=self.cmap((2 * i + 1) / (2 * self.num_stripes)),
                transform=trans
            )

            stripes.append(s)
        return stripes



#############

vari= pd.read_csv("data/varianten_clean.csv")

 
vari= vari.replace(replacement)

#############################

dat = {}

standorte = vari['Standort'].unique()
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
    #tn_vars = set(tmp[tmp['count'] < n]['pos'])


    lens.append(len(tp_vars))
    print(n,len(tp_vars))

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


        ppv = tp/(tp+fp)
        t[standort] = ppv

    dat[n] = t

endpoint -=1

dat = pd.DataFrame(dat).T

dat.to_csv("ppv_export.csv")

fig,ax = plt.subplots(1,1,figsize=(5,5))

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



#for i, val in cov.iterrows():
#    if i in dat.columns:
#        #color = colors(norm(1+val['MEDIAN_TARGET_COVERAGE']))
#
#        print(i,val)
#
#        color = colors[math.floor((val['Coverage']-50)/50)]
#        y = dat[i]
#
#        print(color)
#        ax.plot(dat.index, y, color=color, label=f"Value {val}")

#sns.lineplot(data=dat, ax=ax,palette='mako',dashes=False)
plt.legend([],[], frameon=False)

dat = dat.T
dat = dat.sort_values(by=[endpoint])
dat = dat.T


print(dat.loc[endpoint,].min())
print(dat.loc[endpoint,].max())
print(dat.loc[endpoint,].mean())

prev = 100
offset = 0

for standort in dat.columns[::-1]:
    y = dat.loc[endpoint,standort]-0.01

    if prev-y > 0.02:
        offset = 0
    elif prev-(y-offset) > 0.02:
        pass
    else:
        offset += 0.017

    plt.plot([endpoint+.2,endpoint+2], [dat.loc[endpoint,standort], 0.01+y-offset],color='grey',linestyle='--')

    ax.text(endpoint+2,y-offset,standort,fontsize=8)
    prev = y-offset

ax.text(1,1.09, "Reference variant counts:",fontsize=8)
for i,l in enumerate(lens):
    ax.text(i+1,1.05,str(l),fontsize=6)

#ax.set_xticks(range(1,endpoint+1),range(0,endpoint))
ax.set_xticks(range(1,20),range(5,24)[::-1])
ax.set_ylabel("Positive predictive value")
ax.set_xlabel("Found by (of 23 centers)")

sns.despine()

from matplotlib.lines import Line2D

#custom_lines = [Line2D([0], [0], color=colors[0], lw=4),
#                Line2D([0], [0], color=colors[1], lw=4),
#                Line2D([0], [0], color=colors[2], lw=4),
#                Line2D([0], [0], color=colors[3], lw=4)]
#
#ax.legend(custom_lines, ['<50x', '50-99x', '100-150x','>150x'])
#ax.get_legend().set_title("Median coverage:")


#ax.set_xlabel("Allowed missed calls")
plt.savefig("ppv.pdf",bbox_inches='tight')

