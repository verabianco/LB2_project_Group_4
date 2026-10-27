#!/home/um43/python3

'''
This script contains 4 function that will be used for the feature extraction for the SVM method training and testing.
 '''

import numpy as np
import matplotlib.pyplot as plt
from sys import argv
import pandas as pd
import statistics as st
from collections import Counter
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import ProtParamData
from sklearn.feature_selection import (VarianceThreshold, chi2, mutual_info_classif,
                                       RFE, RFECV, SequentialFeatureSelector, SelectKBest)
import os
from contextlib import redirect_stdout, redirect_stderr

 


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
    '''crate list of scales'''
    lista_scale, lista_windows = scales_aaindex(filepath)

    '''feature extraction for propensity scales'''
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
    count=0
    for scale, w in zip(lista_scale, lista_windows):
        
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
            
        count+=1
        df_output_ps[count] = lista_avg
        count+=1
        df_output_ps[count] = lista_max
        count+=1
        df_output_ps[count] = lista_min

    ############
    '''feature extraction for aa composition '''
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
    count+=1
    for i in range(0,20):
        dict_a[count+i]=list_aas[i]

    df_output_aa=pd.DataFrame(dict_a)

    ####
    ##marge toghether the two df

    df_output=pd.concat([df_output_ps,df_output_aa], axis=1)

    print(df_output.head())

    return df_output

def correlation_filter(df_output, corr_threshold=0.90):
   corr = df_output.corr().abs()
   upper = corr.where(np.triu(np.ones(corr.shape), k=1).astype(bool))
   #trova le colonne da eliminare
   to_drop = [col for col in upper.columns if any(upper[col] > corr_threshold)]
   #mantiene quelle non correlate 
   kept_features = [col for col in df_output.columns if col not in to_drop]
   print(f"Correlation filter (threshold={corr_threshold}): dropped {len(to_drop)} feature {to_drop or 'nothing'}.")
   return df_output[kept_features], kept_features

def variance_filter(df_output, var_threshold=0.0):
    vt = VarianceThreshold(threshold=var_threshold)
    vt.fit(df_output)
    # prende i nomi delle colonne che superano
    kept_features = df_output.columns[vt.get_support()].tolist()
    dropped_count = len(df_output.columns) - len(kept_features)
    print(f"Variance filter (threshold={var_threshold}): dropped {dropped_count or '0'} features.")
    return df_output[kept_features], kept_features


def cm_names(list_pred, list_act, names):
    dizio={}
    tn,tp,fp,fn=[],[],[],[]
    for x in range(len(list_act)):
        if list_pred[x]==0 and list_act[x]==0:
            tn.append(names[x])
        if list_pred[x]==1 and list_act[x]==1:
            tp.append(names[x])
        if list_pred[x]==1 and list_act[x]==0:
            fp.append(names[x])
        if list_pred[x]==0 and list_act[x]==1:
            fn.append(names[x])
    dizio['tn']=tn
    dizio['tp']=tp
    dizio['fp']=fp
    dizio['fn']=fn
    dizio = pd.DataFrame.from_dict(dizio, orient='index').T

    
    return dizio
