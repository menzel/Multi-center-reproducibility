import pandas as pd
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


dat = pd.read_csv("dat_wes_vs_wgs.csv")

dat['name'] = dat.apply(lambda x: x['sample'] + " " + x['panel'],axis=1)
print(dat)

dat = dat.set_index('name')

dat = dat.sort_values(by=['panel'])
dat = dat.sort_values(by=['sample'])


fig, ax = plt.subplots(1,1,figsize=(10,4))
ax = dat.plot.bar(stacked=True,color={"Match": "green", "Duplication Match" : "tab:purple", "Divergent" : "tab:red"},width=.8, alpha=.6,ax=ax)

sns.despine()

plt.xlabel("")
plt.ylabel("Match (%)")



labels = [item.get_text() for item in ax.get_xticklabels()]

for i,label in enumerate(labels):

    panel = label.split(" ")[-1]
    origin = label.split(" ")[-2]
    sample = label.split("_")[0]

    new = sample + "\n" + panel  + "\n" + origin

    labels[i] = new

ax.set_xticklabels(labels)

ax.tick_params(axis='x', labelrotation=0)

plt.savefig("wes_vs_wgs.pdf",bbox_inches='tight')
