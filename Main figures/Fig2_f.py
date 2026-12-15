import glob
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl
import math
import numpy as np
import pandas as pd

variants = pd.read_csv("data/center_replies.csv",sep=',', encoding='latin-1')

tr = pd.read_csv("translate.csv",header=None,sep='\t')
tr1 = tr[0].tolist()
tr2 = tr[1].tolist()


translate = {key: value for key,value in zip(tr1,tr2)}
print(translate)
variants = variants.replace(translate)

d = variants['Fehlgrund'].value_counts()

print(d)

#### Copied:

sonstiges = sum(d[d < 5])
sonstige = d[d < 5].index
d = d.drop(sonstige)

d['Other reason'] = sonstiges + d.get('Other reason',0)

d = d.reset_index()

labels = d['index']
fig, ax = plt.subplots(1,1,figsize=(4,4))
ex = None #[.03]*len(d) # None

cmap = mpl.colormaps['Oranges']
colors = cmap(np.linspace(0.3,0.8,len(d['Fehlgrund'].unique())))

print(d)

wedges = ax.pie(data=d,x='Fehlgrund',labels=labels,autopct='%1.1f%%', explode=ex,pctdistance=0.8,startangle=50,colors=colors,wedgeprops={"edgecolor":"white",'linewidth': 1, 'antialiased': True})[0]


hole = plt.Circle((0, 0), 0.45, facecolor='white',edgecolor='white')
plt.gcf().gca().add_artist(hole)

plt.savefig("pie.pdf",bbox_inches='tight')
