import matplotlib
matplotlib.use('tkagg')

import matplotlib.patches as mpatches
import matplotlib.lines as mlines

import matplotlib.patches as patches
from matplotlib.legend_handler import HandlerBase
from matplotlib.patches import Polygon

from matplotlib.patches import Rectangle
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.patches as patches
import sys
from matplotlib.legend_handler import HandlerTuple
import seaborn as sns
from sklearn.linear_model import LinearRegression
from scipy.stats import pearsonr
import matplotlib.pyplot as plt
from sklearn import linear_model
import scipy.stats as stats
from matplotlib.gridspec import GridSpec
import random
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib import colors
from matplotlib.patches import Ellipse

def tool_count(x,ref):

    counts = tools[ref].value_counts()
    n =counts[x]

    return x+" ("+str(n)+")"
def fix_tzg(row):
    if row['TZG'] < 1:
        return round(row['TZG']*100,0)
    else:
        return round(row['TZG'],0)

def get_references(param):

    if param == "HRD":
        return 8*[np.nan] + [58,33]
    if param == "TMB Missense":
        return 6*[np.nan] + [7,13] + 2*[np.nan]
    if param == "TZG":
        return 6*[np.nan] + 4*[66]
    if param == "MSI % Unstable":
        return 3*[np.nan] + 3*[1] + 4*[np.nan]
    return 10*[np.nan]


def get_sorting(param):

    tools = pd.read_csv("data/tools.csv",sep='\t')
    tools = tools.replace(replacement)
    #print(tools)
    sys.exit()

    if param == "HRD":
        tools = tools.sort_values(by=['HRD Segmentation'])
        order = list(tools['Standort'])
        return tools['HRD Segmentation'], order + ['Seracare'] 

    if param == "MSI % Unstable":
        tools = tools.sort_values(by=['MSI Tool','MSI Cutoff','Standort'])
        order = list(tools['Standort'])
        tools = tools.fillna("?")
        tools["MSI Tool"] = tools.apply(lambda x: x['MSI Tool'] + "(" + str(x['MSI Cutoff']) +"%)",axis=1)
        return tools['MSI Tool'], order + ['Seracare']

    else:
        return [], replacement.values()
        #return None, ['Standort-'+str(x) for x in range(1,19)] + ['Seracare']


replacement_r = {v:k for k,v in  replacement.items()}

def get_tool(row,param):

    if param == "HRD":
        t = tools[tools['Standort'] == row['Standort']]
        if len(t) > 0:
            return t.iloc[0]['HRD Segmentation']
        else:
            print("Missing Tool HRD for ", row['Standort'],replacement_r[row['Standort']])
            #print(tools)
            return "?"
    elif param == "MSI % Unstable":
        t = tools[tools['Standort'] == row['Standort']]

        if len(t) > 0:

            if not t.iloc[0]['MSI Cutoff'] in [0.1, 10, "10 %", np.nan,'0.1']:
                print("Abberant MSI Cutoff", row['Standort'], t.iloc[0]['MSI Cutoff'])

            return t.iloc[0]['MSI Tool']
        else:
            print("Missing Tool " + param+ " for ", row['Standort'],replacement_r[row['Standort']])
            return "?"
    elif param == "TMB Missense":
        foo = biomarker[(biomarker['Standort'] == row['Standort'])&(biomarker['Sample'] == row['Sample'])].iloc[0]

        return 0
    else:
        return ""


def is_missing_cutoff(value, param):

    return False

    try:
        standort = v[v[param] == int(value)].iloc[0]['Standort']
        print(standort)
        t = tools[tools['Standort'] == standort]
        
        if len(t) == 1:
            t = t.iloc[0]
        else:
            print("Missing cutoff for " + param + " site: " + str(standort))
            return False #unknown value
        
        if param == "HRD":
            if t['HRD Cutoff'] != "42":
                print("Missing cutoff")
                return True
            else:
                print("Has cutoff")
                return False
    except:
        return False


    

def rmff(label):
    if label[0] in "1234":
        return label[0]
    else:
        return label

####################################
####################################
####################################
####################################


biomarker = pd.read_csv("data/biomarker.csv",sep='\t')

biomarker = biomarker.rename(columns=dict({"TMB Missense":"TMB only missense","TMB missense+InDel":"TMB Missense"}))


biomarker = biomarker.replace(replacement)
biomarker = biomarker.replace("n.d.",np.nan)

biomarker['TZG'] = biomarker['TZG'].astype(float)

pipelines = biomarker['Standort'].unique()
biomarker['MSI % Unstable'] = biomarker['MSI']
biomarker['TZG'] = biomarker.apply(fix_tzg,axis=1)

tools = pd.read_csv("data/tools.csv",sep='\t')

tools = tools.replace(replacement)
tools = tools.replace({"MSIsensor-pro": "MSIsensor(-pro)" , "MSIsensor": "MSIsensor(-pro)"})


for s in pipelines:

    if max(biomarker[biomarker['Standort'] == s]['MSI % Unstable']) < 1:
        biomarker.loc[biomarker['Standort'] == s,'MSI % Unstable'] *= 100

def set_reference(ax,y,col):
    col = col-0.43
    colr = col+0.1
    ax.plot(col,y,marker='>',markerfacecolor='none',mec='tab:blue',linestyle='-',linewidth=1,markersize=11,zorder=9)

def set_median(ax,y,col):
    col = col-0.45
    colr = col+0.1
    ax.plot(col,y,marker='>',color='black',markersize=9,zorder=10)
    ax.text(col-0.06,y-y/50,str(int(round(y,0))),color='white',fontsize=6,zorder=10)
    

    
adjusted = {}
for standort in  biomarker['Standort'].unique():
    sub = biomarker[biomarker['Standort'] == standort]
    a = sub['Regionsgroesse [Mb]'].to_numpy()
    adjusted[standort] = not (a[0] == a).all()

qc = pd.read_csv("data/qc.csv")
qc = qc[~qc['Sample'].str.contains("N")]
qc = qc.replace(replacement)
cov = qc[['Standort','MEDIAN_TARGET_COVERAGE','Sample']]

biomarker = biomarker.merge(cov,left_on=['Standort','Sample'],right_on=['Standort','Sample'],how='left')

biomarker['isAdjusted'] = biomarker.apply(lambda x: adjusted[x['Standort']],axis=1)

####################################
####################################

fig, ax = plt.subplots(1,1,figsize=(5,5))

v = biomarker[['Sample','Standort','MSI % Unstable','MSI Anzahl sites','MSI Anzahl instabile sites']]
v = v.sort_values(by=["Sample"])
v["Tool"] = v.apply(lambda x: get_tool(x,'MSI % Unstable'),axis=1)

means = {}
for sample in v['Sample'].unique():
    sub = v[v['Sample'] == sample]
    mean = sub['MSI % Unstable'].median()
    means[sample] = mean

v['Deviation'] = v.apply(lambda x: -means[x['Sample']] + x['MSI % Unstable'],axis=1)
v = v.dropna()

reg = LinearRegression().fit(np.array(v['Deviation']).reshape(-1,1),v['MSI Anzahl sites'])

res = stats.spearmanr(v['Deviation'],v['MSI Anzahl sites'])
ax.text(7,600,"Spearmanr p = "+str(res[1]),fontsize=8)

ax.set(yscale='log')
sns.scatterplot(data=v,x='Deviation',y='MSI Anzahl sites',hue='Tool',ax=ax)

ax.set_ylabel("MSI sites (total)")
ax.set_xlabel("Deviation (sample vs. median)")

plt.savefig("msi_deviation.pdf",bbox_inches='tight')


