#!/home/um43/python3


'''in this file you can find the functions to test the VH model'''
from sys import argv
import pandas as pd
from sklearn.metrics import precision_recall_curve, roc_curve, roc_auc_score
import numpy as np
import math
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_theme()
sns.set_theme(
    context='talk',
    style='darkgrid',
    palette='Paired',
    font='sans-serif',
    font_scale=1,
    color_codes=True,
    rc={'axes.facecolor': '.9', 'grid.color':'.8'}
)


#region FUNCTIONS
#endregion




#region get CS function
def get_cleavage_sites(df_positives, seq_column, cleavage_column):

        CS_list = []
        for index, row in df_positives.iterrows():
            protein = row[seq_column]
            cleavage_site = int(row[cleavage_column])

            start_index = cleavage_site - 13
            end_index = cleavage_site + 2

        # Verifica che i bordi della finestra rientrino nella lunghezza della sequenza
            if start_index >= 0 and end_index <= len(protein):
                fragment = protein[start_index:end_index]
                CS_list.append(fragment)

        num_valid_sequences = len(CS_list)

        return CS_list, num_valid_sequences
#endregion
#region Window function
def window(val_df, model_matrix, window=15):
        val_seqs=[]
        unkown=[]
        for seq in list(val_df.Sequence):
            if isinstance(seq, str):
                if len(seq)<=90:
                    val_seqs.append(seq)
                    
                else:
                    val_seqs.append(seq[:90])
            else:
                val_seqs.append('sequenza_non_trovata')

                unkown.append(seq)
        scores=[]
        for seq in val_seqs:#in totale il costo computazionale dovrebbe essere n*k*k
            if seq!='sequenza_non_trovata':
                final=-1000
                for i in range(0,len(seq)-window): #costo computazionale max 76
                    kmer_n=seq[i:window+i]
                    tot=0
                    for aa, x in zip(kmer_n,range(0,window)): #costo computazionale di 15
                        if aa!='U' and aa!='X':
                            value=model_matrix.loc[aa,str(x)]
                            tot+=value
                        else:
                            tot+=0
                    final=max(final, tot)
                scores.append(final)
            else: scores.append('-')

        val_df['Scores']=scores
        print(f'val set length with all scores: {len(scores)}')
        val_df=val_df[val_df.Scores != '-']
        print(f'val set length without - (just valid scores): {len(list(val_df.Scores))}')

        return val_df

#endregion
#region function calc pssm
def calc_pssm(CS_list, num_valid_sequences):
    swissprot_bg = {
    'A': 0.0826, 'R': 0.0553, 'N': 0.0406, 'D': 0.0546, 'C': 0.0139,
    'Q': 0.0393, 'E': 0.0671, 'G': 0.0707, 'H': 0.0228, 'I': 0.0590,
    'L': 0.0965, 'K': 0.0579, 'M': 0.0241, 'F': 0.0387, 'P': 0.0475,
    'S': 0.0667, 'T': 0.0537, 'W': 0.0111, 'Y': 0.0293, 'V': 0.0685}
    aminoacids = list(swissprot_bg.keys())
    #riempire tabella pandas con i valori di W (row sono gli amminoacidi, column le posizioni da 0 a 14)
    counts = pd.DataFrame(1.0, index=aminoacids, columns=[str(i) for i in range(15)])
    for seq in CS_list:
            for pos, aa in enumerate(seq):
                if aa in aminoacids:
                    counts.loc[aa, str(pos)] += 1
    model_matrix=pd.DataFrame(index=aminoacids, columns=[str(i) for i in range(15)])
    for aa in aminoacids:
            for pos in range(15):
                M= counts.loc[aa, str(pos)] / (num_valid_sequences + 20)
                b= swissprot_bg[aa]
                W= math.log2(M / b)
                model_matrix.loc[aa, str(pos)] = W
    print(model_matrix)
    return model_matrix

#endregion

def heatmap(model_matrix, path, i):
    plt.figure(figsize=(10, 8))
    sns.heatmap(model_matrix.astype(float), cmap="coolwarm", annot=True, annot_kws={'size': 8})
    plt.title(f"Heatmap {i}")

    plt.savefig(path+'heat_map_'+str(i)+'.png')
    plt.close()

training1,training2,training3, training4, validation=argv[1], argv[2], argv[3], argv[4], argv[5]
#test_set=argv[6]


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