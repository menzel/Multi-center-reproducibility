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
        #return 3*["ND"] + 3*[1] + 4*[np.nan]
    return 10*[np.nan]


def get_sorting(param):

    tools = pd.read_csv("tools.csv",sep='\t')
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


biomarker = pd.read_csv("biomarker.csv",sep='\t')

biomarker = biomarker.rename(columns=dict({"TMB Missense":"TMB only missense","TMB missense+InDel":"TMB Missense"}))


biomarker = biomarker.replace(replacement)
biomarker = biomarker.replace("n.d.",np.nan)

biomarker['TZG'] = biomarker['TZG'].astype(float)

pipelines = biomarker['Standort'].unique()
biomarker['MSI % Unstable'] = biomarker['MSI']
biomarker['TZG'] = biomarker.apply(fix_tzg,axis=1)

tools = pd.read_csv("tools.csv",sep='\t')

tools = tools.replace(replacement)
tools = tools.replace({"MSIsensor-pro": "MSIsensor(-pro)" , "MSIsensor": "MSIsensor(-pro)"})


for s in pipelines:

    if max(biomarker[biomarker['Standort'] == s]['MSI % Unstable']) < 1:
        biomarker.loc[biomarker['Standort'] == s,'MSI % Unstable'] *= 100

def set_reference(ax,y,col,letter=""):
    col = col-0.43
    colr = col+0.1
    ax.plot(col,y,marker='>',markerfacecolor='none',mec='tab:blue',linestyle='-',linewidth=1,markersize=11,zorder=9)

    ax.text(col-0.06,y-y/50,s=letter,zorder=9,fontweight='bold')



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


#biomarker['HRD'] = biomarker.apply(lambda x: x['HRD']+x['Standort']/10000,axis=1)
biomarker.to_csv("biom.tmp.csv")

####################################
####################################

fig, ax = plt.subplots(5,1,figsize=(15,15))


sns.set_style("white")
sns.despine()

thresholds = [42,10,10,None,None]
toplim = [90,44,18,None,None]

for row,param in enumerate(['HRD','TMB Missense','MSI % Unstable',"Ploidie","TZG"]):

    v = biomarker[['Sample','Standort',param]]
    v = v.sort_values(by=["Sample"])


    v["Tool"] = v.apply(lambda x: get_tool(x,param),axis=1)

    vio = sns.violinplot(data=v,y=param,x='Sample',hue='Tool',ax=ax[row],fliersize=0,color='grey',cut=0)

    median = v.groupby("Sample")[param].median()

    col = 0
    for _,m in median.iteritems():
        set_median(ax[row],m,col)
        col += 1


    if thresholds[row] != None:
        print(param,thresholds[row])
        ax[row].axhline(thresholds[row],color='dimgrey',linewidth=2)


    if param == "HRD":
        set_reference(ax[row], 58, 2)
        set_reference(ax[row], 33, 3)

    if param == "TMB Missense":

        set_reference(ax[row], 13, 1)
        set_reference(ax[row], 7, 0)

    if param == "MSI % Unstable":
        v[param] = np.minimum(v[param],20) # set max value for MSI

    if param == "TZG":
        #Zelllinen:
        set_reference(ax[row], 66, 0)
        set_reference(ax[row], 66, 1)
        set_reference(ax[row], 66, 2)
        set_reference(ax[row], 66, 3)

        #Pathologe:
        set_reference(ax[row], 80, 5,"P")
        set_reference(ax[row], 60, 7,"P")
        set_reference(ax[row], 60, 9,"P")

        #PathAI FFPE
        set_reference(ax[row], 48, 5,"AI")
        set_reference(ax[row], 23, 7,"AI")
        set_reference(ax[row], 38, 9,"AI")

        #PathAI FF
        set_reference(ax[row], 70, 4,"AI")
        set_reference(ax[row], 52, 6,"AI")
        set_reference(ax[row], 72, 8,"AI")


    if param in ['TMB Missense']:
        ## Add "^" markers for points originally above 10
        #for i, r in v[v[param] > 41].iterrows():
        #    x_pos = list(v[param].unique()).index(r[param])  # Get x-position
        #    #x_pos += 0.2 if r['Tool'] == "Y" else -0.2  # Adjust for hue dodge effect
        #    ax[row].scatter(x_pos/10, 41, marker="^", color="black", s=80, zorder=3)  # Plot the "^"

        v[param] = np.minimum(v[param],42) # set max value for TMB 
        swarm = sns.stripplot(data=v,y=param,x='Sample',hue='Tool',ax=ax[row],dodge=True,edgecolor='w',linewidth=0.5,size=8,jitter=1)#,palette='tab10_r')


    elif param in ['Ploidie', 'TZG']:
        swarm = sns.stripplot(data=v,y=param,x='Sample',hue='Tool',ax=ax[row],dodge=True,edgecolor='w',linewidth=0.5,size=8,jitter=1)#,palette='tab10_r')

    else:
        swarm = sns.stripplot(data=v,y=param,x='Sample',hue='Tool',ax=ax[row],dodge=True,edgecolor='w',linewidth=0.5,size=8,jitter=1)


    if param in ['Ploidie']:

        ax[row].axhline(2,color='lightgrey',linewidth=2,linestyle='--')
        ax[row].axhline(4,color='lightgrey',linewidth=2,linestyle='--')

    # Add background shading for every other category
    #for i in range(0, len(v[param].unique()), 2):  # Every other category
    #    ax[row].axvspan(i - 0.5, i + 0.5, color="gray", alpha=0.1)  # Light gray background

    # Add background shading for every other category
    for i in range(0, 4, 2):  # Every other category
        ax[row].axvspan(i - 0.5, i + 0.5, color="gray", alpha=0.1)  # Light gray background

    ax[row].axvspan(4 - 0.5, 5 + 0.5, color="gray", alpha=0.1)  # Light gray background
    ax[row].axvspan(8 - 0.5, 9 + 0.5, color="gray", alpha=0.1)  # Light gray background


    handles, labels = ax[row].get_legend_handles_labels()
    unique_labels = dict(zip(labels, handles))  # Remove duplicates while preserving order

    triangle_marker = mlines.Line2D([], [], color="white", marker=">", linestyle="-", markersize=8, label="Reference",markeredgecolor='tab:blue')
    triangle_marker_right = mlines.Line2D([], [], color="black", marker=">", linestyle="None", markersize=8, label="Median")



    if param == 'TMB Missense':

        origins = v['Standort'].unique()
        palette = sns.color_palette("husl", n_colors=len(origins))
        color_map = dict(zip(origins, palette))


        handles = list(unique_labels.values())
        labels = list(unique_labels.keys())

        first_color = plt.get_cmap("tab10")(0)
        dot = mlines.Line2D([], [], color=first_color, marker="o", linestyle="None", markersize=8, label="Reference")
        #dot2 = mlines.Line2D([], [], color='tab:orange', marker="o", linestyle="None", markersize=8, label="Reference")
        up = mlines.Line2D([], [], color="tab:blue", marker="^", linestyle="None", markersize=8, label="Reference",markerfacecolor='tab:blue')
        handles = [dot, up, triangle_marker, triangle_marker_right]
        labels = ["TMB", "TMB > 40", "Reference", "Median"]

        ax[row].set_ylim(-1,44)

        yticks = ax[row].get_yticks()
        ytick_labels = [">40" if tick == 40 else str(int(tick)) for tick in yticks]
        ax[row].set_yticklabels(ytick_labels)

        for standort, g in v.groupby("Standort"):
                ax[row].plot(
                g["Sample"],
                g[param],
                color=color_map[standort],
                alpha=0.5,
                linewidth=2,
                zorder=0
            )


    elif param in ['HRD', 'TMB Missense', 'TZG']:
        handles = list(unique_labels.values()) + [triangle_marker, triangle_marker_right]
        labels_renamed = [tool_count(x,'HRD Segmentation') for x in list(unique_labels.keys())]
        labels =  labels_renamed + ["Reference","Median"]
    elif param in ['MSI % Unstable']:

        up = mlines.Line2D([], [], color="black", marker="^", linestyle="None", markersize=8, label="Reference",markerfacecolor='None')
        handles = list(unique_labels.values()) + [up]
        labels_renamed = [tool_count(x,"MSI Tool") for x in list(unique_labels.keys())]
        labels = labels_renamed + ["MSI > 20"]

        ax[row].set_ylim(-1,20)
        yticks = ax[row].get_yticks()
        ytick_labels = [">20" if tick == 20 else str(int(tick)) for tick in yticks]
        ax[row].set_yticklabels(ytick_labels)
        ax[row].set_ylabel("Microsatellite instable sites (%)")


        sub = v[v['Tool'] == 'MANTIS']
        samples =v['Sample'].unique().tolist()

        for i,sample in enumerate(sub['Sample']):

            sub1 = sub[sub['Sample'] == sample]
            if not pd.isna(sub1.iloc[0]['MSI % Unstable']):

                circle = Ellipse((samples.index(sample)-.1, sub1.iloc[0]['MSI % Unstable']),.23,3, color='tab:orange', fill=False,linewidth=1.5)

                ax[row].add_patch(circle)

    if param == "HRD":
        ax[row].set_ylabel("HRD score")

        for i, collection in enumerate(swarm.collections):

            coords = collection.get_offsets()

            for coord in coords:

                if coord[0] != 0:
                    if is_missing_cutoff(coord[1],"HRD"):
                        ax[row].plot(coord[0], coord[1], 'o', markerfacecolor='white', markeredgecolor='black', markersize=3, markeredgewidth=0,zorder=10)


    if param == "TMB Missense":
        ax[row].set_ylabel("TMB (Mut/MB)")
    if param == "TZG":
        ax[row].set_ylabel("Tumor purity (%)")

    if param == "TZG":
        ax[row].set_ylim(0,105)
    if param == "Ploidie":
        ax[row].set_ylim(1,6)

    if not thresholds[row] is None:

        samples = v['Sample'].unique().tolist()

        for case in range(10):

            subset = v[v['Sample'] == samples[case]]
            subset = subset.dropna(subset=[param])

            above = subset[subset[param] >= thresholds[row]]
            below = subset[subset[param] < thresholds[row]]

            percent_above = 100 * len(above) / len(subset)
            percent_below = 100 - percent_above

            #if percent_above > 0:
            t = ax[row].text(case, toplim[row], f'{percent_above:.0f}%', color='black', ha='center', va='bottom', fontsize=8)
            t.set_bbox(dict(facecolor='gold', alpha=0.3, edgecolor='goldenrod'))

    ax[row].legend(handles, labels, title="",bbox_to_anchor=(1.05, 1))

    ax[row].set_xlabel("")
    #ax[row].set_title(param.replace("MSI % Unstable", "MSI").replace("Missense","").replace("TZG", "Tumor purity"),fontweight='bold')
    
    ax[row].spines[['bottom']].set_visible(False)


    xticks = ax[row].get_xticklabels()
    xticks = [x.get_text().split("_")[0] + " (" + x.get_text().split("_")[1] + ")"  for x in xticks]
    xticks = [rmff(x) for x in xticks]

    ax[row].set_xticklabels(xticks)
    ax[row].tick_params(bottom=False)
    ax[row].set_xlim(-.5,9.5)


#fig.tight_layout()

plt.savefig("barplots_all.pdf",bbox_inches='tight')



for row,param in enumerate(['HRD','TMB Missense','MSI % Unstable',"Ploidie","TZG"]):

    v = biomarker[['Sample','Standort',param]]

    for sample in v['Sample'].unique():
        sub = v[v['Sample'] == sample]
        print(param,sample,sub[param].median())
        print(param,sample,sub[param].std())






