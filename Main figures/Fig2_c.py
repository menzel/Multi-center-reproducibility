import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import random
from scipy import stats
import seaborn as sns

from sklearn.linear_model import LinearRegression

import matplotlib.pyplot as plt
import seaborn as sns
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

single = tmp[tmp['count'] == 1]
consensus= vari[vari['Position'].isin(tmp[tmp['count'] >= 5]['pos'])]
inter = vari[vari['Position'].isin(tmp[(tmp['count'] > 1)&(tmp['count'] <5)]['pos'])]


print("Single center", len(single))
print("intermediate", len(inter))
print("5 Cons", len(consensus))

print("Total",len(single)+len(inter)+len(consensus))

