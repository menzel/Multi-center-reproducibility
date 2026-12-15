import matplotlib
matplotlib.use('tkagg')


from scipy.stats import wilcoxon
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

    ax.plot(-.4,y,marker='>',color='black',markersize=8,zorder=10)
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

####################################
####################################


biomarker = pd.read_csv("data/biomarker.csv",sep='\t')

umis = {...hidden...}


has_umis = {replacement[x] for x in umis.keys() if umis[x]}

biomarker = biomarker.replace(replacement)
biomarker = biomarker.replace("n.d.",np.nan)

biomarker.loc[biomarker['Standort'] == 10,"MSI"] = np.nan

biomarker['TZG'] = biomarker['TZG'].astype(float)

pipelines = biomarker['Standort'].unique()
biomarker['MSI % Unstable'] = biomarker['MSI']
biomarker['TZG'] = biomarker.apply(fix_tzg,axis=1)

for s in pipelines:

    if max(biomarker[biomarker['Standort'] == s]['MSI % Unstable']) < 1:
        biomarker.loc[biomarker['Standort'] == s,'MSI % Unstable'] *= 100

    
adjusted = {}
for standort in  biomarker['Standort'].unique():
    sub = biomarker[biomarker['Standort'] == standort]
    a = sub['Regionsgroesse [Mb]'].to_numpy()
    adjusted[standort] = not (a[0] == a).all()

biomarker['isAdjusted'] = biomarker.apply(lambda x: adjusted[x['Standort']],axis=1)


####################################
####################################



biomarker_ICA = pd.read_csv("data/ICA_Biomarker.csv")
biomarker_ICA= biomarker_ICA.add_suffix("_ICA")
biomarker_ICA = biomarker_ICA.replace(replacement)

sns.set_style("whitegrid")
sns.despine()

samples = biomarker['Sample'].unique()

biomarker = biomarker.merge(biomarker_ICA,left_on=['Sample',"Standort"],right_on=['Sample_ICA',"Site_ICA"],how='inner').drop_duplicates()

fig, axs = plt.subplots(3,10,figsize=(17,9))


sns.set_palette("RdYlGn_r",n_colors=1)

thresholds = {
    "HRD" : 42,
    "TMB Missense" : 10,
    "MSI % Unstable" : 10}

box_height = {
    "HRD" : 90,
    "TMB Missense" : 80,
    "MSI % Unstable" : 25}


a_var_local_av = []
a_var_ica_av = []

for row,param in enumerate([('HRD',"HRD_Score_ICA"),('TMB Missense',"TMB_ICA"),('MSI % Unstable','MSI_ICA')]):

    var_local_av = []
    var_ica_av = []

    for i,sample in enumerate(samples):

        ax= axs[row,i]

        tmp = biomarker[biomarker['Sample'] == sample]
        tmp = tmp[['Sample','Standort',param[0],param[1]]]
        df = tmp[['Sample','Standort',param[0],param[1]]]

        text = ""

        if len(tmp)> 0:

            for _,pair in tmp.iterrows():
                ax.plot((0,1),(pair[param[0]],pair[param[1]]),linestyle='-',color='grey',alpha=.6)

            var_local = round(tmp[param[0]].std(),1)
            var_ica = round(tmp[param[1]].std(),1)

            var_local_av.append(var_local)
            a_var_local_av.append(var_local)
            var_ica_av.append(var_ica)
            a_var_ica_av.append(var_ica)

            stat, p_value = stats.levene(tmp[param[0]].dropna(axis='rows'), tmp[param[1]].dropna(axis='rows'))

            tmp1 = pd.melt(tmp, id_vars=['Sample',"Standort"], value_vars=[param[0],param[1]])
            sns.boxplot(data=tmp1,y='value',x='variable',ax=ax,color='grey',fliersize=0)
            sns.swarmplot(data=tmp1,y='value',x='variable',ax=ax,hue='variable')

            text = str(var_local) + "   "+str(var_ica) + "\n" + "p = "+str(round(p_value,3))

            try:
                ax.get_legend().set_visible(False)
            except:
                pass

            df = df.dropna(subset=[param[0]])
            df = df.dropna(subset=[param[1]])

            percent_above_local = 100/len(df)*len(df[df[param[0]] > thresholds[param[0]]])
            percent_above_ica = 100/len(df)*len(df[df[param[1]] > thresholds[param[0]]])

            percent_below_local= 100-percent_above_local
            percent_below_ica = 100-percent_above_ica

            t = axs[row,i].text(.2, box_height[param[0]] , f'{percent_above_local:.0f}%', color='black', ha='center', va='bottom', fontsize=8)
            t.set_bbox(dict(facecolor='tab:red', alpha=0.3, edgecolor='red'))

            t = axs[row,i].text(1.5, box_height[param[0]] , f'{percent_above_ica:.0f}%', color='black', ha='center', va='bottom', fontsize=8)
            t.set_bbox(dict(facecolor='teal', alpha=0.3, edgecolor='purple'))
   

            t = axs[row,i].text(.2, 5 , f'{percent_below_local:.0f}%', color='black', ha='center', va='bottom', fontsize=8)
            t.set_bbox(dict(facecolor='tab:red', alpha=0.3, edgecolor='red'))

            t = axs[row,i].text(1.5, 5 , f'{percent_below_ica:.0f}%', color='black', ha='center', va='bottom', fontsize=8)
            t.set_bbox(dict(facecolor='teal', alpha=0.3, edgecolor='purple'))
 
  


        if row == 0:
            ax.set_title(sample)

        if i == 0:
            ax.set_ylabel(param[0])
        else:
            ax.set_ylabel("")
            ax.set_yticklabels([])

        ax.set_xlabel("")
        ax.set_xticklabels([])

        sns.despine()

        textx= -.3

        if row == 0: # HRD
            ax.set_ylim(0,100)
            ax.text(textx,70, text)
            ax.axhline(42,color='dimgrey',linewidth=2)

            if sample == '3_FF':
                set_reference(ax, 58)
            if sample == '4_FF':
                set_reference(ax, 33)

        if row == 1: # TMB
            ax.set_ylim(0,100)
            ax.text(textx,40, text)
            ax.axhline(10,color='dimgrey',linewidth=2)

            if sample == '1_FF':
                set_reference(ax, 7)
            if sample == '2_FF':
                set_reference(ax, 13)


        if row == 2:
            ax.set_ylim(-1,30)
            ax.text(textx,18, text)
            ax.axhline(10,color='dimgrey',linewidth=2)

    print("Local", param[0], np.median(var_local_av))
    print("ICA", param[0], np.median(var_ica_av))

    #print("levene p-value ", p)



    for i in range(0, 4, 2):  # Every other category
        axs[row,i].axvspan(-0.5, 2.5, color="gray", alpha=0.1)  # Light gray background


    axs[row,4].axvspan(-0.5, 2.5, color="gray", alpha=0.1)  # Light gray background
    axs[row,5].axvspan(-0.5, 2.5, color="gray", alpha=0.1)  # Light gray background

    axs[row,8].axvspan(-0.5, 2.5, color="gray", alpha=0.1)  # Light gray background
    axs[row,9].axvspan(-0.5, 2.5, color="gray", alpha=0.1)  # Light gray background


print("Local", np.median(a_var_local_av))
print("ICA", np.median(a_var_ica_av))

fig.tight_layout()

plt.savefig("biomarker_ICA.pdf",bbox_inches='tight')

