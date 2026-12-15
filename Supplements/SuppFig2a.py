import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np 
import random

from matplotlib.lines import Line2D

sns.set_style("ticks",{'axes.grid' : True})

qc = pd.read_csv("data/ICA_QC.csv",index_col=[0,1])

qc['coverage/total reads'] = qc['Average alignment coverage over genome'] / (qc['Total input reads']/1000000)
qc['unique mapped/total reads'] = qc['Number of unique & mapped reads (excl. duplicate marked reads)'] / qc['Total input reads']

qc_values = ['Average alignment coverage over genome','Insert length: median','Q30 bases','Mapped reads','Uniformity of coverage (PCT > 0.4*mean) over genome','PCT of genome with coverage [  50x: inf)','PCT of genome with coverage [ 100x: inf)','Supplementary (chimeric) alignments','Properly paired reads','coverage/total reads', 'unique mapped/total reads']

text = ['Coverage', "Insert length", "Q30 bases (%)",'Mapped reads','Uniformity (0.4*mean)','Covered > 50x','Covered > 100x','Chimeric alignments','Properly paired reads', 'coverage per \nmillion reads (CPMR)','unique mapped/\ntotal reads']

fig, axs = plt.subplots(len(qc_values),1,figsize=(8,len(qc_values)*2.2))

qc = qc.loc[~qc.index.duplicated(keep='first'), :]


for i,value in enumerate(qc_values):


    ax = axs[i]

    df = qc[value] 
    df = df.reset_index()

    df.columns = ['Sample','Standort',value]

    df['is_FFPE'] = df.apply(lambda x: "FFPE" in x['Sample'],axis=1)

    print(value,df[value].median())

    dropouts = df[(df['Standort']  == 5)&(df['Sample'].isin(['5_FFPE','6_FFPE','7_FFPE']))]

    df = df[~((df['Standort']  == 5)&(df['Sample'].isin(['5_FFPE','6_FFPE','7_FFPE'])))]
    df = df[~((df['Standort']  == 25)&(df['Sample'].isin(['6_FFPE'])))]

    if value == 'Average alignment coverage over genome':
        m = df.groupby("Standort")[value].median()
        m = m.sort_values()
        sorter = list(m.index)

    if value == 'PCT of genome with coverage [ 100x: inf)':
        print(df)
        print(len(df[df[value]< 75]))
        print(len(df[df[value]>=75]))

    sns.boxplot(data=df,x="Standort",y=value,order=sorter,fliersize=0,color='lightgrey',ax=ax)
    sns.swarmplot(data=df,x="Standort",y=value,order=sorter,hue='is_FFPE',ax=ax)
    
    legend = ax.get_legend()

    custom_x_marker = Line2D([], [], color='black', marker='x', linestyle='None', label='X Marker')

    ax.get_legend().remove()


    legend.set_title(value)
    sns.despine()

    ax.set_ylabel(text[i])
    ax.set_xlabel("Center")

    offset = -.2

plt.xticks(rotation=0, ha='center')
plt.savefig("qc.pdf",bbox_inches='tight')
