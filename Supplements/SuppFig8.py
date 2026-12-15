import matplotlib
matplotlib.use('tkagg')

from scipy.stats import wilcoxon
from scipy.stats import mannwhitneyu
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

def set_reference(ax,y):

    ax.plot(-.4,y,marker='>',color='black',markersize=8)
    pass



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

def tr_sample(row):

    s = row['Sample']

    if s == 17:
        return "1_FF"

    if s == 18:
        return "2_FF"

    if s == 19:
        return "3_FF"

    if s == 20:
        return "4_FF"

    return ""

####################################
####################################


biomarker = pd.read_csv("data/biomarker.csv",sep='\t')

biomarker = biomarker.replace("n.d.",np.nan)

biomarker['TZG'] = biomarker['TZG'].astype(float)

pipelines = biomarker['Standort'].unique()
biomarker['MSI % Unstable'] = biomarker['MSI']
biomarker['TZG'] = biomarker.apply(fix_tzg,axis=1)


for s in pipelines:

    if max(biomarker[biomarker['Standort'] == s]['MSI % Unstable']) < 1:
        biomarker.loc[biomarker['Standort'] == s,'MSI % Unstable'] *= 100

####################################
####################################

biomarker_WES = pd.read_csv("data/biomarker.csv")

biomarker_WES['Sample'] = biomarker_WES.apply(tr_sample,axis=1)

sns.despine()

samples = "1_FF,2_FF,3_FF,4_FF".split(",")

fig, axs = plt.subplots(3,8,figsize=(15,9))


sns.set_palette("RdYlGn_r",n_colors=2)

for row,param in enumerate([('HRD',"HRD"),('TMB Missense',"TMB Missense"),('MSI % Unstable','MSI')]):

    var_local_av = []
    var_ica_av = []

    for i,sample in enumerate(samples):

        ax1= axs[row,i*2]
        ax2= axs[row,i*2+1]

        tmp1 = biomarker[biomarker['Sample'] == sample]
        tmp2 = biomarker_WES[biomarker_WES['Sample'] == sample]

        tmp1 = tmp1.dropna(subset=[param[0]])
        tmp2 = tmp2.dropna(subset=[param[1]])

        text = ""

        var_local = round(tmp1[param[0]].std(),1)
        var_ica = round(tmp2[param[1]].std(),1)

        var_local_av.append(var_local)
        var_ica_av.append(var_ica)

        stat, p_value = mannwhitneyu(tmp1[param[0]], tmp2[param[1]])

        sns.boxplot(data=tmp1,y=param[0],ax=ax1,color='lightgrey')
        sns.swarmplot(data=tmp1,y=param[0],ax=ax1,color='tab:purple')

        sns.boxplot(data=tmp2,y=param[1],ax=ax2,color='lightgrey')
        sns.swarmplot(data=tmp2,y=param[1],ax=ax2,color='tab:green')

        text = str(var_local) + "   "+str(var_ica) + "\n" + "p = "+str(round(p_value,3))

        try:
            ax1.get_legend().set_visible(False)
            ax2.get_legend().set_visible(False)
        except:
            pass

        ax1.set_title(sample+" WGS")
        ax2.set_title(sample+" WES")

        if i == 0:
            ax1.set_ylabel(param[0])
            ax2.set_ylabel("")
            ax2.set_yticklabels([])
        else:
            ax1.set_ylabel("")
            ax2.set_ylabel("")
            ax1.set_yticklabels([])
            ax2.set_yticklabels([])

        ax1.set_xlabel("")
        ax1.set_xticklabels([])

        ax2.set_xlabel("")
        ax2.set_xticklabels([])

        sns.despine()

        textx= -.3

        if row == 0: # HRD
            ax1.set_ylim(0,85)
            ax1.text(textx,70, text)
            ax1.axhline(42,color='dimgrey',linewidth=2)

            ax2.set_ylim(0,85)
            ax2.axhline(42,color='dimgrey',linewidth=2)

            if sample == '3_FF':
                set_reference(ax1, 58)
                set_reference(ax2, 58)
            if sample == '4_FF':
                set_reference(ax1, 33)
                set_reference(ax2, 33)

        if row == 1: # TMB
            ax1.set_ylim(0,30)
            ax1.text(textx,25, text)
            ax1.axhline(10,color='dimgrey',linewidth=2)

            ax2.set_ylim(0,30)
            ax2.axhline(10,color='dimgrey',linewidth=2)

            if sample == '1_FF':
                set_reference(ax1, 7)
                set_reference(ax1, 7)
            if sample == '2_FF':
                set_reference(ax2, 13)
                set_reference(ax2, 13)

        if row == 2: # TMB
            ax1.set_ylim(0,20)
            ax1.text(textx,15, text)
            ax1.axhline(10,color='dimgrey',linewidth=2)

            ax2.set_ylim(0,20)
            ax2.axhline(10,color='dimgrey',linewidth=2)


    print("WGS", param[0], np.median(var_local_av))
    print("WES", param[0], np.median(var_ica_av))

fig.tight_layout()

plt.savefig("biomarker_WES.pdf",bbox_inches='tight')

