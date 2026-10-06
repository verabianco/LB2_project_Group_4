
#python model_training2.py /Users/simonaramella/Desktop/Unibo_projects/lab2/data_managment/cv_fold/CV_1.tsv /Users/simonaramella/Desktop/Unibo_projects/lab2/data_managment/cv_fold/CV_2.tsv /Users/simonaramella/Desktop/Unibo_projects/lab2/data_managment/cv_fold/CV_2.tsv /Users/simonaramella/Desktop/Unibo_projects/lab2/data_managment/cv_fold/CV_3.tsv /Users/simonaramella/Desktop/Unibo_projects/lab2/data_managment/cv_fold/CV_4.tsv /Users/simonaramella/Desktop/Unibo_projects/lab2/data_managment/cv_fold/CV_5.tsv
'''
ho commentato lo script per riempirlo pian piano. Qua spiegazione di cosa va fatto.

il nostro training set è diviso in 5 fold. la procedura viene ripetuta 5 volte, ogni volta il validation set cambia
per prima cosa raggruppiamo i 4 fold e calcoliamo il modello.
il modello non è altro che un sequence profile sulla sequenza di cleavege (quella di 13+2 aa)
per ogni posizione per ogni amminoacido viene calcolato W. W=log (M/b). 
M= al conteggio di quell'aa nella posizione scelta diviso la lunghezza della sequenza + 20. 
b è la probabilità di trovare l'aa, calcolata da swiss prot.
quindi quando il profilo è calcolato si fa heatmap!
quando ho il profilo uso il fold lasciato da parte per applicare il profilo nei primi 90 aa della sequenza.
il profilo scorre sui 90 aa una posizione alla volta e calcola lo score. per ogni sequenza si raccoglie lo score più alto.
si decide una serie di thrashold score (tipo in lab1 ne avevamo 15, ma di base si possono fare tutti i possibili trashold score)
per ogni trashold viene calcolata la CM e i relativi evaluation metrics. e quini la roc curve. In base alla roc curve si sceglie il threshold migliore.
dopo la fine dell'iterazione avremo 5 treshold di cui viene fatta la media (vd slides)
'''

'''
Di cosa abbiamo bisogno per iniziare?
questo file prenderà come input i 5 fold e li divide ogni volta nelle corrette cose

'''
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
                final=0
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
    'A': 0.0826, 'R': 0.553, 'N': 0.0406, 'D': 0.0546, 'C': 0.0139,
    'Q': 0.0393, 'E': 0.0671, 'G': 0.0707, 'H': 0.0228, 'I': 0.0590,
    'L': 0.0925, 'K': 0.0579, 'M': 0.0241, 'F': 0.0387, 'P': 0.0475,
    'S': 0.0667, 'T': 0.0537, 'W': 0.0111, 'Y': 0.0292, 'V': 0.0685}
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





#############################################################################################################






#region TRAINING
#endregion
th=[]
for i in range(0, 5):
    print(f'\n\n\nCROSS VALIDATION RUN N {i}')
    if i==0:
        training1,training2,training3, training4, validation =argv[1], argv[2], argv[3], argv[4], argv[5]
    elif i==1:
        validation, training1,training2,training3, training4 =argv[1], argv[2], argv[3], argv[4], argv[5]

    elif i==2:
        training1,validation,training2,training3, training4 =argv[1], argv[2], argv[3], argv[4], argv[5]

    elif i==3:
        training1,training2,validation,training3, training4 =argv[1], argv[2], argv[3], argv[4], argv[5]

    elif i==4:
        training1,training2,training3, validation, training4 =argv[1], argv[2], argv[3], argv[4], argv[5]

    else: raise IndexError('Qua qualcuno ha sbagliato qualcosa!!!!!')

    #region Trainingset merging
    ###Mergere i training, togliendo le sequenze negative: merge e drop se NP=0
    training1_df = pd.read_csv(training1, sep='\t', header=0)
    training2_df = pd.read_csv(training2, sep='\t', header=0)
    training3_df = pd.read_csv(training3, sep='\t', header=0)
    training4_df = pd.read_csv(training4, sep='\t', header=0)
    dataframe_list = [training1_df, training2_df, training3_df, training4_df]

    training_merged = pd.concat(dataframe_list, ignore_index=True)
    training_merged=training_merged[training_merged['NP'].isin(['0','1'])]
    training_merged['NP']=[int(x) for x in list(training_merged.NP)]
    training_positive = training_merged[training_merged['NP'] == 1]

    training_positive.dropna(subset=['Sequence'], inplace=True)
    #endregion
    
    #region Model
    #SIGNAL PEPTIDE (-13,+2) estraction 
    CS_list, num_valid_sequences=get_cleavage_sites(training_positive, 'Sequence', 'SP')
    
    #MODEL
    
    model_matrix=calc_pssm(CS_list, num_valid_sequences)
    with open(f'./results_cv{i}/results{i}.txt', 'w') as file:
        file.write(f'## CROSS VALIDATION RUN {i} model matrix and optimal TH\n')
        file.write('aas     -13             -12              -11             -10             -9             -8             -7              -6             -5              -4              -3            -2             -1              1            2\n')
        for  row in model_matrix.itertuples():
             linea=''
             for x in range(len(row)):
                linea+=str(row[x])+'\t'
             file.write(linea+'\n')


    heatmap(model_matrix, f'./results_cv{i}/', i)
    #endregion
    
    
    #region Validation
    
    val_df=pd.read_csv(validation, sep='\t', header=0)
    val_df=val_df[val_df['NP'].isin(['0','1', 1, 0])]
    val_df['NP']=[int(x) for x in list(val_df.NP)]

    val_df=window(val_df, model_matrix)
    
    #endregion
    
    #region Evaluation metrics

    val_df=val_df[val_df.Scores!='-']
    precision, recall, thresholds = precision_recall_curve(list(val_df.NP), list(val_df.Scores))
    f1 = (2 * precision * recall) / (precision + recall)
    optimal_threshold = thresholds[np.argmax(f1)]
    print(f'The optimal th for the cross validation run number {i} is {optimal_threshold}, for a f1 of {np.argmax(f1)}')
    with open(f'./results_cv{i}/results{i}.txt', 'a') as file:
         file.write('\n\n')
         file.write(f'TH: {optimal_threshold} \nF1: {np.argmax(f1)}')
    th.append(optimal_threshold)
    #endregion

    #region roc
    #parameters for the roc curve
    fpr, tpr, thresh =roc_curve(list(val_df.NP), list(val_df.Scores))
    auc_score=roc_auc_score(list(val_df.NP), list(val_df.Scores))
    #roc curve plot
    sns.set_theme(style="darkgrid")
    plt.figure()
    sns.lineplot(x=fpr, y=tpr, label=f'AUC = {auc_score:.4f}')
    plt.plot([0, 1], [0, 1], 'k--')
    plt.xlabel("False positive rate")
    plt.ylabel("True positive rate")
    plt.title(f"ROC Curve {i}")
    plt.legend(loc="lower right")
    plt.savefig(f"./results_cv{i}/roc_curve_{i}.png")
    plt.close()
    #enddregion
    
final_th=sum(th)/len(th)
std=np.std(th)
SE=std/math.sqrt(5)

with open('restult.txt', 'w') as file:
     file.write('TH: '+str(final_th)+'\n')
     file.write('SE: '+str(SE)+'\n')


    
print(f'The best th is {final_th}, with a standard error of {SE}')
