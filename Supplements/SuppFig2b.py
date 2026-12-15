import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import wilcoxon
import numpy as np 
import random
from matplotlib.lines import Line2D
sns.set_style("ticks",{'axes.grid' : True})

qc = pd.read_csv("data/ICA_QC.csv",index_col=[0,1])
qc['unique mapped/total reads'] = qc['Number of unique & mapped reads (excl. duplicate marked reads)'] / qc['Total input reads']
print(qc[['unique mapped/total reads','Number of unique & mapped reads (excl. duplicate marked reads)', 'Total input reads']])
qc['coverage/total reads'] = qc['Average alignment coverage over genome'] / (qc['Total input reads']/1000000)

qc_values = ['Average alignment coverage over genome','Insert length: median','Q30 bases','Mapped reads','Uniformity of coverage (PCT > 0.4*mean) over genome','PCT of genome with coverage [  50x: inf)','PCT of genome with coverage [ 100x: inf)','Supplementary (chimeric) alignments','Properly paired reads','Not properly paired reads (discordant)','unique mapped/total reads', 'coverage/total reads']
text = ['Coverage', "Insert length", "Q30 bases (%)",'Mapped reads','Uniformity (0.4*mean)','Covered > 50x',' Covered > 100x','Chimeric alignments','Properly paired reads','Discordant reads','unique mapped/\ntotal reads', 'coverage per \nmillion reads (CPMR)']

fig, axs = plt.subplots(len(qc_values),1,figsize=(8,len(qc_values)*2.2))

for i,value in enumerate(qc_values):

    ax = axs[i]
    df = qc[value] 
    df = df.reset_index()
    df.columns = ['Sample','Standort',value]
    df = df[df["Sample"] != "4_FF-MSI"]
    df['is_FFPE'] = df.apply(lambda x: "FFPE" in x['Sample'],axis=1)
    df = df.drop_duplicates(subset=["Sample","Standort"])
    df = df.replace(replacement)
    dropouts = df[(df['Standort']  == 5)&(df['Sample'].isin(['5_FFPE','6_FFPE','7_FFPE']))]
    df = df[~((df['Standort']  == 5)&(df['Sample'].isin(['5_FFPE','6_FFPE','7_FFPE'])))]
    df = df[~((df['Standort']  == 25)&(df['Sample'].isin(['6_FFPE'])))]

    if value == 'Average alignment coverage over genome':
        m = df.groupby("Sample")[value].median()
        m = m.sort_values()
        sorter = list(sorted(m.index))

    sns.boxplot(data=df,x="Sample",y=value,order=sorter,fliersize=0,color='lightgrey',ax=ax)
    sns.swarmplot(data=df,x="Sample",y=value,order=sorter,hue='is_FFPE',ax=ax)

    legend = ax.get_legend()
    custom_x_marker = Line2D([], [], color='black', marker='x', linestyle='None', label='X Marker')
    ax.get_legend().remove()
    legend.set_title(value)
    sns.despine()
    ax.set_ylabel(text[i])
    offset = -.2

    for i,sample in enumerate(sorted(df['Sample'].unique())):
        sub = df[df['Sample'] == sample]

        median = sub[value].median()

        print(sample,sub[value].max())

        if median < 1:
            median_text = round(median,2)
        elif median > 1000:
            median_text = str(int(round(median/100000,0)))+"e5"
        else:
            median_text = str(int(round(median,3)))

        ylim = ax.get_ylim()[1]
        ax.text(i-.1,median,median_text,fontweight='bold',color='black')


        if "FFPE" in sample:
            sub1 = df[df['Sample'] == sample]
            sub2 = df[df['Sample'] == sample.replace("FFPE","FF")]

            sub1 = sub1[~sub1['Standort'].isin([5,25,10,20])]
            sub2 = sub2[~sub2['Standort'].isin([5,25,10,20])]

            if sample == '5_FFPE':
                sub1 = sub1[~sub1['Standort'].isin([19])]
                sub2 = sub2[~sub2['Standort'].isin([19])]

            torm = sub1[sub1[value].isna()]["Standort"].to_list()
            torm += sub2[sub2[value].isna()]["Standort"].to_list()

            if len(torm) > 0:
                sub1 = sub1[~sub1["Standort"].isin(torm)]
                sub2 = sub2[~sub2["Standort"].isin(torm)]

            res = wilcoxon(sub1[value], sub2[value])

            pval = res[1]

            ax.text(i-1, ax.get_ylim()[0]*1.1, "P="+str(round(pval,4)))

plt.xticks(rotation=0, ha='center')
plt.savefig("qc_sample.pdf",bbox_inches='tight')
