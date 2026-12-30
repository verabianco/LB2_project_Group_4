#!/home/um43/python3

'''This script create a graph in order to show the most important features for the creation of the SVM model. 
The script contains a copy of two already seen function for the features extraction: scales_aaindex and feature_extraction. 
The functions are modified in order to create a features table that contains as colnames the names of the features. 
the function gini_importance runs the random forest and select the top 10 important features, plotting them with percentage
 '''

import sys
from sys import argv
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import os
import statistics as st
from contextlib import redirect_stdout, redirect_stderr
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import ProtParamData
from collections import Counter
from sklearn.ensemble import RandomForestClassifier



def scales_aaindex(filepath, protscale_transmembrane = {
        'A' : 0.380, 'L' : 1.820, 'R' : -2.570, 'K' : -3.460, 'N' : -1.620, 'M' : 1.400, 'D' : -3.270,
        'F' : 1.980, 'C' : -0.300, 'P' : -1.440, 'Q' : -1.840, 'S' : -0.530, 'E' : -2.900, 'T' : -0.320,
        'G' : -0.19, 'W' : 1.530, 'H' : -1.440, 'Y' : 0.490, 'I' : 1.970, 'V' : 1.460
        } , protscale_recognition = {
        'A' : 78.000, 'L' : 84.000, 'R' : 95.000, 'K' : 87.000, 'N' : 94.000, 'M' : 80.000,
        'D' : 81.000, 'F' : 81.000, 'C' : 89.000, 'P' : 91.000, 'Q' : 87.000, 'S' : 107.000,
        'E' : 78.000, 'T' : 93.000, 'G' : 84.000, 'W' : 104.000, 'H' : 84.000, 'Y' : 84.000,
        'I' : 88.000, 'V' : 89.000
        }, protscale_ratioHeteroEnd = {
        'A' : 0.000, 'L' : 0.000, 'R' : 0.650, 'K' : 0.330, 'N' : 1.330,
        'M' : 0.000, 'D' : 1.380, 'F' : 0.000, 'C' : 2.750, 'P' : 0.390,
        'Q' : 0.890, 'S' : 1.420, 'E' : 0.920, 'T' : 0.710, 'G' : 0.740,
        'W' : 0.130, 'H' : 0.580, 'Y' : 0.200, 'I' : 0.000, 'V' : 0.000
        },  kd =  ProtParamData.kd): 
    lista_scale = []
    lista_windows= [9,9,9,19,5,5,5,9,5,5,5,9,5,5,9,9,15,9,15,9]
    #lista di ID delle features prescelte su aaindex
    id_list = [
        "DAYM780101", "GRAR740102", "KLEP840101", "ZIMJ680102", 
        "CHOP780201", "LIFS790102", "LIFS790103", "PALJ810114", 
        "FASG760101", "VINM940101", "MCMT640101", "MEEJ800101", 
        "JANJ780102", "JANJ780103", "ROSG850101", "CHAM830101"
    ]

    #Prima si aggiungono i dizionari fatti manualmente (non presenti su aaindex)
    #Volendo si può fare alla fine
    lista_scale.append(kd)
    lista_scale.append(protscale_ratioHeteroEnd)
    lista_scale.append(protscale_recognition)
    lista_scale.append(protscale_transmembrane)

    with open(filepath, 'r') as file:

        lines = file.readlines()
        aa = "ARNDCQEGHILKMFPSTWYV"
        for id_ in id_list:
            record = False
            scale = {}
            for i,line in enumerate(lines):
                if line.startswith("H") and id_ in line:
                    record = True
                if record and line.startswith("I "):
                   

                    val_1 = lines[i+1].strip().split()
                    val_2 = lines[i+2].strip().split()
                    vals = val_1 + val_2 
                    values = [float(v) if v != 'NA' else 0.0 for v in vals]

                    scale = dict(zip(aa, values))
                    lista_scale.append(scale)
                    
                if record and line.startswith("//"):
                    break
            
        return lista_scale, lista_windows


### propensity scale
def feature_extraction(df, filepath, n, median):

    feature_names = [ 'kd', 'prot_ratioHeteroEnd',
        'prot_recognition','prot_transmembrane',
        "Amino acid composition",
        "Polarity",
        "Net_charge",
        "Polarity_index",
        "alpha-helix",
        "parallel_beta-strands",
        "antiparallel_beta-strands",
        "beta-strands",
        "Molecular_weight",
        "Norm_flex_parameter",
        "Refractivity",
        "Retention_coefficient_HPLC",
        "Perc_buried_residues",
        "Perc_exposed_residues",
        "Mean_area_buried",
        "Chou-Fasman_parameter"
        ]

    #create list of scale
    lista_scale, lista_windows = scales_aaindex(filepath)
    
    #feature extraction for propensity scales
    df = df.dropna(subset=['Sequence'])
    df = df.dropna(subset=['SP'])

    lista_seq = df['Sequence']
    lista_ids = df['Ids']

    print("propensity scale extraction...\n")

    if len(lista_seq) != len(lista_ids):
        raise ValueError("list of sequences and list of ids are of different length")

    lista_newseq=[]
    for seq in lista_seq:
        seq=seq[:n]
        lista_newseq.append(seq)

    df_output_ps = pd.DataFrame({})
    df_output_ps['Ids']=lista_ids
    for scale, w, name in zip(lista_scale, lista_windows, feature_names):
        
        lista_avg = []
        lista_max = []
        lista_min = []

        for seq in lista_newseq:
            with open(os.devnull, "w") as null:
                with redirect_stdout(null), redirect_stderr(null):
                    bio_profile = ProteinAnalysis(seq).protein_scale(scale, w)
            #bio_profile = ProteinAnalysis(seq).protein_scale(scale, w)
            avg = st.mean(bio_profile)
            mx = max(bio_profile)
            mn = min(bio_profile)
            lista_avg.append(avg)
            lista_max.append(mx)
            lista_min.append(mn)
            
        df_output_ps[name+'_avg'] = lista_avg
        df_output_ps[name+'_max'] = lista_max
        df_output_ps[name+'_min'] = lista_min

    #feature extraction for aa composition
    print("aa composition extraction...\n")

    standard_aas = 'AVLIMFPGSWTNQCDEKRHY'
    list_aas=[[] for x in standard_aas]

    for seq in lista_seq:
        n_term_seq = seq[:median]
        if len(n_term_seq) == 0:
            return [0.0] * 20
                
        counts = Counter(n_term_seq)
        composition = [round(counts.get(aa, 0) / len(n_term_seq), 2) for aa in standard_aas]
        
        for i in range(0,20):
            list_aas[i].append(composition[i])

    dict_a={'Ids': lista_ids}
    for i in range(0,20):
        dict_a[standard_aas[i]]=list_aas[i]

    df_output_aa=pd.DataFrame(dict_a)

    ####
    ##marge toghether the two df

    df_output=pd.concat([df_output_ps,df_output_aa], axis=1)

    print('features DataFrame head:')
    print(df_output.head())

    return df_output

def gini_importance(tsv, filepath):
    sns.set_theme()
    sns.set_theme(
        context='paper',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )
    #open the tsv
    df_train = pd.read_csv(tsv, sep='\t', header = 0)
    df_train = df_train.dropna(subset=['Ids', 'Sequence', 'NP'])
    df_train =  df_train[df_train["NP"].isin([0, 1, "0", "1"])].copy()
    labels = [int(float(x)) for x in df_train["NP"]]

    #call the f extraction function

    features=feature_extraction(df_train, filepath, n=40, median=22)
    features = features.set_index("Ids")
    features.index = features.index.map(lambda x: x[0] if isinstance(x, tuple) else x)
    
    #do the random forest and select the top 10 important features
    rf = RandomForestClassifier(n_estimators=500, random_state=0).fit(features, labels)
    indicies = np.argsort(rf.feature_importances_)[::-1][:10]    
    importances = rf.feature_importances_[indicies]*100
    label_map = {
        'kd_max': 'Kyte-Doolittle Hydrophobicity (max)',
        'kd_avg': 'Kyte-Doolittle Hydrophobicity (avg)',
        'prot_transmembrane_max': 'Transmembrane propensity (max)',
        'prot_transmembrane_avg': 'Transmembrane propensity (avg)',
        'Perc_buried_residues_max': 'Buried residues % (max)',
        'Perc_exposed_residues_min': 'Exposed residues % (min)',
        'Polarity_min': 'Polarity (min)',
        'Polarity_avg': 'Polarity (avg)',
        'Polarity_index_max': 'Polarity index (max)',
        'Norm_flex_parameter_min': 'Normalized flexibility (min)',
        'L': 'Leucine frequency (L)',
        'Chou-Fasman_parameter_min': 'Chou-Fasman parameter (min)',
        'prot_ratioHeteroEnd_min': 'Ratio hetero/end (min)'
    }
    ind_names=[]
    print('Top 10 important features:')
    for i in indicies:
        col_name = features.columns.to_list()[i]
        print(col_name)
        ind_names.append(label_map.get(col_name, col_name))

    #plot 
    dictionary={'names': ind_names, 'importances': importances}
    sns.barplot(data=dictionary, x='importances', y='names')
    plt.title(f'Features Gini Importance')
    plt.xlabel('Importance (%)')
    plt.ylabel('Features')
    plt.tight_layout()
    plt.savefig('./gini_importance.png', dpi=300, format='png', bbox_inches ='tight')
    plt.clf()


if __name__=='__main__':
    train=argv[1]
    aaindex=argv[2]
    gini_importance(train, aaindex)

