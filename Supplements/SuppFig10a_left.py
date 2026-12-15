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

dat38 = pd.read_csv("CNV_hg38.csv",index_col=0)
dat19 = pd.read_csv("CNV_hg19.csv",index_col=0)

print(dat38)
print(dat19)

#14 zu 6

for i,row in dat19.iterrows():
    for j,col in enumerate(dat19.columns):
        val = row[col]
        other = dat38.loc[i,col]

        newval = np.mean([val]*14 + [other]*6)
        
        print(val,other,newval)

        dat38.loc[i,col] = newval


stat = dat38

stat = stat.sort_values(by="Divergent",ascending=False)
fig,ax = plt.subplots(1,1,figsize=(8,4))

plot = stat.plot.barh(stacked=True,color={"Match": "green", "Duplication Match" : "tab:purple", "Divergent" : "tab:red"},width=.8,alpha=.6,ax=ax)

match_sum = stat['Match'].mean()
dup_sum = stat['Duplication Match'].mean()
div_sum = stat['Divergent'].mean()

#plot.legend(["Match ("+ str(int(round(100/s*match_sum))) +"%)", "Duplication Match ("+            str(int(round(100/s*dup_sum))) +"%)" , "Divergent (" + str(int(round(100/s*div_sum,0))) + "%)"])
plot.legend(["Match ("+ str(int(round(match_sum))) +"%)", "Duplication Match ("+            str(int(round(dup_sum))) +"%)" , "Divergent (" + str(int(round(div_sum,0))) + "%)"])


sns.despine()

plt.xlabel("Basepairs (%)")
plt.ylabel("Case")

plt.savefig("bars_by_match.pdf",bbox_inches='tight')

