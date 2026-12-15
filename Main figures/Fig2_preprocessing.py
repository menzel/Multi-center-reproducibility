import matplotlib
matplotlib.use('tkagg')
import numpy as np
import matplotlib.pyplot as plt
from pyliftover import LiftOver

from matplotlib.collections import PatchCollection

import matplotlib.pyplot as plt
import matplotlib.colors

import sys
import pandas as pd
import seaborn as sns 

import random
import re

from pybedtools import BedTool
from intervaltree import Interval, IntervalTree
from collections import defaultdict


synonymous_pattern = re.compile(
    r"p\.(?:([A-Z])(\d+)\1|([A-Z][a-z]{2})(\d+)\3)"
)

def filter_synonymous(dat):

    for i,row in dat.iterrows():

        if '=' in row['Aminosaeure']:
            dat.at[i,'Chr'] = "RM"
        elif synonymous_pattern.fullmatch(row['Aminosaeure']):
            dat.at[i,'Chr'] = "RM"
        elif "%3D" in row['Aminosaeure']: #equals sign
            dat.at[i,'Chr'] = "RM"

    dat = dat[dat['Chr'] != "RM"]

    return dat

def filter_intron(dat):

    positions = dat.apply(lambda x: x['Chr']+":"+str(x['Start']),axis=1)


    for i,pos in positions.iteritems():
        chrom = pos.split(":")[0]
        start = int(pos.split(":")[1])

        sub = dat[(dat['Chr'] == chrom)&(dat['Start'] == start)]
        #print(sub)
        count = len(sub)
        #print(sub['Aminosaeure'])
        sub = sub[sub['Aminosaeure'] != "p.?"]
        sub = sub[~(sub['Aminosaeure'].str.contains("splice"))]
        sub = sub[sub['Aminosaeure'].str.contains("p.")]

        if len(sub) == 0:
            #print("Removed likely intronic pos", pos,count)
            dat.loc[(dat['Chr'] == chrom)&(dat['Start'] == start),'Chr'] = 'RM'

    dat = dat[dat['Chr'] != "RM"]
    return dat


def filter_by_bed(dat):

    bed = pd.read_csv("DNPM_WGS.bed", sep="\t", header=None, names=["chrom", "start", "end",'gen','exon'])

    bed_trees = defaultdict(IntervalTree)

    for _, row in bed.iterrows():
        bed_trees[row.chrom].addi(row.start, row.end)

    for i,variant in dat.iterrows():
        chrom = variant['Chr']
        pos = variant['Start'] - 1  # BED is 0-based

        if not bed_trees[chrom].overlaps(pos):
            dat.at[i,'Chr'] = "RM"

    dat = dat[dat['Chr'] != "RM"]
    return dat


def get_majority(dat,start1,start2,sample,chrom):

    s1 = len(dat[(dat['Start'] == start1)&(dat['Sample'] == sample)&(dat['Chr'] == chrom)])
    s2 = len(dat[(dat['Start'] == start2)&(dat['Sample'] == sample)&(dat['Chr'] == chrom)])

    if s1 > s2:
        return start1 

    if s1 < s2:
        return start2

    else:
        return start2

def fix_close_pos(data):
    
    data = data.sort_values(by=["Sample","Chr","Start"])
    last_start = -1
    lastid = -1
    last_alt = ''

    for i,var in data.iterrows():
        if (var['Start'] >= last_start-2 and var['Start'] <= last_start+2) and var['Start'] != last_start:

            if var['Alt'] == last_alt:
                new_start = get_majority(data,var['Start'],last_start,var['Sample'],var['Chr'])

                #print("fix: ", var['Sample'], var['Start'], var['Gen'],var['Standort'])
                #print("to: ", new_start)
                data.loc[i,'Start'] =  new_start
            else:
                last_start = var['Start']
                lastid = var.name
                last_alt = var['Alt']
    
        else:
            last_start = var['Start']
            lastid = var.name
            last_alt = var['Alt']

    return data

def fix_genes(row):
    if "TRAP1" in row['Gen']:
        return "HSP90B2P"
    if "FAM175A" in row['Gen']:
        return "ABRAXAS1"
    if "C11orf65" in row['Gen']:
        return "ATM"
    if "MRE11A" in row['Gen']:
        return "MRE11"
    elif ";" in row['Gen']:
        return row['Gen'].split(";")[0]
    else:
        return row['Gen']


def find_insertion_left_aligned(seq1, seq2):
    """
    Find the inserted substring in the longer sequence relative to the shorter sequence.
    Returns:
        inserted (str): the inserted substring
        position (int): 0-based index in the shorter sequence where the insertion occurs (left-aligned)
    """
    # Ensure seq1 is the shorter sequence
    if len(seq1) > len(seq2):
        seq1, seq2 = seq2, seq1

    # If sequences are equal
    if seq1 == seq2:
        return '', len(seq1)

    # Try each possible position for insertion
    for pos in range(len(seq1)+1):
        # Assume an insertion occurs at pos
        # The rest of seq1 after pos should match seq2 after pos+len_insert
        len_insert = len(seq2) - len(seq1)
        if seq1[pos:] == seq2[pos+len_insert:]:
            inserted = seq2[pos:pos+len_insert]
            return inserted, pos

    # Fallback (should not happen)
    return seq2, 0



def fix_indel_center5(row):
    if row['Standort'] != "Center5":
        return row
    if len(row['Ref'])  == len(row['Alt']):
        return row

    change, pos = find_insertion_left_aligned(row['Alt'],row['Ref'])

    if len(row['Alt']) > len(row['Ref']): # is insertion
        row['Alt'] = change
        row['Ref'] = '-'
        row['Start'] += pos
    else:
        row['Ref'] = change
        row['Alt'] = '-'
        row['Start'] += pos
    return row


def fix_indel(row):
    if row['Alt'] in row['Ref']:
        row['Ref'] = row['Ref'].replace(row['Alt'], "",1)
        row['Alt'] = '-'
        row['Start'] += 1

    if row['Ref'] in row['Alt']:
        row['Alt'] = row['Alt'].replace(row['Ref'], "",1)
        row['Ref'] = '-'

    return row

def named_pos(row):

    alt = row['Alt']

    if len(alt) > 5:
        alt = alt[:5]+ "..."

    return row['Sample']+":"+row['Chr']+":"+str(row['Start'])+":"+alt


def fix_vaf(row):

    if row['VAF'] == '':
        return 0

    if float(row['VAF']) < 1:
        return round(float(row['VAF'])*100,0)
    return round(float(row['VAF']),0)


def fix_chr(row):
    if "chr" in row['Chr']:
        return row['Chr']
    else:
        return "chr"+row['Chr']


def fix_start(row):
    return int(row['Start'])
def fix_end(row):

    try:
        return int(row['Ende'])
    except:
        return int(row['Start'])+ len(row['Alt'])


def fix_indel(row):
    if row['Alt'] in row['Ref']:
        row['Ref'] = row['Ref'].replace(row['Alt'], "",1)
        row['Alt'] = '-'
        row['Start'] += 1

    if row['Ref'] in row['Alt']:
        row['Alt'] = row['Alt'].replace(row['Ref'], "",1)
        row['Ref'] = '-'

    return row


def fix_sub(vari):

    exp = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]

    for i, row in vari.iterrows():

        if len(row['Ref']) == 1 and len(row['Alt']) == 1 and not '-' in row['Alt'] and not '-' in row['Ref']:
            change = row['Ref'] +">"+row['Alt']

            if change == 'A>C':
                vari.at[i,"Ref"] = "T"
                vari.at[i,"Alt"] = "G"

            if change == 'A>G':
                vari.at[i,"Ref"] = "T"
                vari.at[i,"Alt"] = "C"

            if change == 'A>T':
                vari.at[i,"Ref"] = "T"
                vari.at[i,"Alt"] = "A"

            if change == 'G>A':
                vari.at[i,"Ref"] = "C"
                vari.at[i,"Alt"] = "T"

            if change == 'G>C':
                vari.at[i,"Ref"] = "C"
                vari.at[i,"Alt"] = "G"

            if change == 'G>T':
                vari.at[i,"Ref"] = "C"
                vari.at[i,"Alt"] = "A"

    return vari


full_data = pd.read_csv("data/varianten.csv",sep=',')
full_data = full_data.dropna(subset=["Chr","Start"])
full_data = full_data.fillna("")
full_data = fix_sub(full_data)
full_data['Start'] = full_data.apply(fix_start,axis=1)
full_data = full_data.apply(fix_indel,axis=1)
full_data = full_data.apply(fix_indel_center5,axis=1)
full_data['Ende'] = full_data.apply(fix_end,axis=1)
full_data['Chr'] = full_data.apply(fix_chr,axis=1)
full_data['VAF'] = full_data.apply(fix_vaf,axis=1)
full_data['Gen'] = full_data.apply(fix_genes,axis=1)
full_data['Sample'] = full_data.apply(lambda x: x['Sample'].replace("-","_"),axis=1)
full_data = filter_by_bed(full_data)
full_data = filter_synonymous(full_data)
full_data = fix_close_pos(full_data)
full_data = filter_intron(full_data)
full_data['Position'] = full_data.apply(named_pos,axis=1)

def get_type(row):

    if len(row['Ref']) > 1 or len(row['Alt']) > 1 or row['Alt'] == '-' or row['Ref'] == '-':
        return "InDel"
    return "Missense"

full_data['Type'] = full_data.apply(get_type,axis=1)
full_data = full_data.drop_duplicates(subset=['Standort','Position'])


dat = full_data
sites = full_data['Standort'].unique()

dat.to_csv("varianten_clean.csv")

###################
###################
###################

vc = dat['Position'].value_counts()
print("All variants [var]", len(vc))
print("All variants [calls]", sum(vc))

vc = dat['Position'].value_counts()
vc = vc[vc >= 5]
con5_var = len(vc)
print("5 Consensus variants [var]", len(vc))
print("5 Consensus variants [calls]", sum(vc))
missing = len(vc)*len(full_data['Standort'].unique())-sum(vc) - 112 #minus variants in samples that were not called by some centers
print("5 Consensus missing [calls]", missing)
print("Unexplained missing", len(vc)*len(sites)-(sum(vc)+missing))

vc = dat['Position'].value_counts()
vc = vc[vc >= 12]
con5_var = len(vc)
print("12 Consensus variants [var]", len(vc))
print("12 Consensus variants [calls]", sum(vc))
missing = len(vc)*len(full_data['Standort'].unique())-sum(vc) - 94 #minus variants in samples that were not called by some centers
print("12 Consensus missing [calls]", missing)
print("Unexplained missing", len(vc)*len(sites)-(sum(vc)+missing))

dat[dat['Position'].isin(vc.index)].to_csv("5_center_consensus.csv")

vc = dat['Position'].value_counts()
vc = vc[(vc < 5)&(vc > 1)]
print("Intermediate variants [var]", len(vc))
print("Intermediate variants [calls]", sum(vc))


vc = dat['Position'].value_counts()
vc = vc[vc == 1]
print("Single center variants [var]", len(vc))
print("Single center variants [calls]", sum(vc))


print("---------")


###################
###################


def rename_to_ica(name):

    mapping = {
        ### HIDDEN 
    }
    
    if "DNPM_"+name in ica['site'].unique().tolist():
        return "DNPM_"+name
    else:

        if name in mapping.keys():
            return mapping[name]
        else:
            return "?"
            #print("Missing ica mapping ", name)


ica = pd.read_csv("ICA_variants.csv")
ica['pos'] = ica.apply(lambda x: x['sample']+":"+x['chrom']+":"+str(x['pos'])[:-2]+":"+x['alt'],axis=1)

vc = dat['Position'].value_counts()
vc = vc[vc >= 5]
ica_count = 0
missing_from_5con = 0

bardata = []

for standort in full_data['Standort'].unique():
    sub = dat[dat['Standort'] == standort]
    j = 0 #ica found count
    i = 0 #Missing count

    for pos, var in vc.iteritems():

        if pos in sub['Position'].to_list():
            continue
        else: # if var in missing for this center
            #print("Missing", standort, pos)
            i += 1

            ica_sub = ica[ica['site'] == rename_to_ica(standort)]

            if len(ica_sub) > 0:
                if pos in ica_sub['pos'].to_list():
                    j += 1
                    #print("Found in ICA", standort,pos) 
               
    print(standort,"found in ica", j, " of missing ", i,sep='\t')
    ica_count += j
    missing_from_5con += i

    found = con5_var - i
    tmp = {"Center" : standort, "Reported": found , "Missing": i-j, "Found with ICA": j}

    bardata.append(tmp)

bardata = pd.DataFrame(bardata)
bardata= bardata.replace(replacement)

bardata = bardata.sort_values(by=['Reported'])

fig, ax = plt.subplots(1,1,figsize=(8,2))

bar = bardata.plot(x="Center", y=["Reported", "Found with ICA" ,"Missing"], kind="bar", rot=0, stacked=True,ax=ax,color=['tab:green','teal','tab:orange'])

sns.despine()

ax.set_ylabel("Variant count")
plt.savefig("found_bars.pdf",bbox_inches='tight')


print("")
print("Overall missing [calls] from 5 center consens", missing_from_5con,sep='\t')
print("Overall ICA re-found [calls]", ica_count, 100/missing_from_5con*ica_count,sep='\t')
