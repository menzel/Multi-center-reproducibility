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
        #return 3*["ND"] + 3*[1] + 4*[np.nan]
    return 10*[np.nan]


def get_sorting(param):

    #tools = pd.read_excel("../Daten/tools.xlsx",sheet_name='tools')
    tools = pd.read_csv("../Daten/tools.csv")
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
        #return tools['MSI Tool'], [replacement[s] for s in order] + ['Seracare']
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
            sys.exit()
    elif param == "MSI % Unstable":
        t = tools[tools['Standort'] == row['Standort']]

        if len(t) > 0:

            if not t.iloc[0]['MSI Cutoff'] in [0.1, 10, "10 %", np.nan]:
                print("Abberant MSI Cutoff", row['Standort'], t.iloc[0]['MSI Cutoff'])

            return t.iloc[0]['MSI Tool']
        else:
            print("Missing Tool " + param+ " for ", row['Standort'],replacement_r[row['Standort']])
            return "?"
    elif param == "TMB Missense":
        return biomarker[biomarker['Standort'] == row['Standort']].iloc[0]['isAdjusted']
    else:
        return ""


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


biomarker = biomarker.replace(replacement)
biomarker = biomarker.replace("n.d.",np.nan)

biomarker['TZG'] = biomarker['TZG'].astype(float)

pipelines = biomarker['Standort'].unique()
biomarker['MSI % Unstable'] = biomarker['MSI']
biomarker['TZG'] = biomarker.apply(fix_tzg,axis=1)

tools = pd.read_csv("data/tools.csv")

tools = tools.replace(replacement)


for s in pipelines:

    if max(biomarker[biomarker['Standort'] == s]['MSI % Unstable']) < 1:
        biomarker.loc[biomarker['Standort'] == s,'MSI % Unstable'] *= 100

def set_reference(ax,y,col):
    col = col-0.45
    colr = col+0.1
    #ax.axhline(y=y,xmin=col,xmax=colr,linewidth=2,color='r')

    ax.plot(col,y,marker='>',color='black',markersize=8)
    
adjusted = {}
for standort in  biomarker['Standort'].unique():
    sub = biomarker[biomarker['Standort'] == standort]
    a = sub['Regionsgroesse [Mb]'].to_numpy()
    adjusted[standort] = not (a[0] == a).all()

biomarker['isAdjusted'] = biomarker.apply(lambda x: adjusted[x['Standort']],axis=1)


####################################


qc = pd.read_csv("data/ICA_QC.csv",index_col=[0,1])

qc = qc.reset_index()
qc['Sample'] = qc['level_0']  
qc['Standort'] = qc['level_1']  
qc['MEDIAN_TARGET_COVERAGE'] = qc['Average alignment coverage over genome']  

qc = qc[~qc['Sample'].str.contains("N")]
qc = qc.replace(replacement)
cov = qc[['Standort','MEDIAN_TARGET_COVERAGE','Sample']]


####################################

fig, axs = plt.subplots(8,1,figsize=(5,25))


dat = biomarker.merge(cov,left_on=['Standort','Sample'],right_on=['Standort','Sample'],how='left')

dat = dat[dat['Sample'] != '7_FF']
dat = dat[dat['Sample'] != '7_FFPE']

#dat['TMB Missense'] = dat.apply(lambda x: min(80,x['TMB Missense']),axis=1)

#print(dat[dat['isAdjusted']]['MEDIAN_TARGET_COVERAGE'].mean())
#print(dat[~dat['isAdjusted']]['MEDIAN_TARGET_COVERAGE'].mean())

for i,sample in enumerate(dat['Sample'].unique()):

    ax = axs[i]
    ax.axhline(10,color='black')
    sub = dat[dat['Sample'] == sample]

    ax.set_title(sample)


    sub = sub.dropna()
    reg = LinearRegression().fit(np.array(sub['MEDIAN_TARGET_COVERAGE']).reshape(-1,1),sub['TMB Missense'])
    ax.axline(xy1=(0, reg.intercept_), slope=reg.coef_[0],color='black')

    sns.scatterplot(data=sub,y='TMB Missense', x='MEDIAN_TARGET_COVERAGE',hue='isAdjusted',ax=ax)
    
    res = stats.spearmanr(sub['TMB Missense'],sub['MEDIAN_TARGET_COVERAGE'])
    ax.text(50,45,"p = "+str(round(res[1],4)),fontsize=12)

    #ax.set_xlim(0,400)
    #ax.set_ylim(0,80)

    print(sample,str(round(res[1],4)))

sns.despine()
plt.savefig('tmb_vs_cov.pdf',bbox_inches='tight')


