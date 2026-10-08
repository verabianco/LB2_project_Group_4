#!/home/um43/python3

'''
This python script is used for the model training and cross validation of the weight-matrix for signal-peptide detection.
The script takes as input the 5 fold cv sets.
CV sets must have this format:
Ids	Species	Taxonomy	Length	SP	NP	Fold	Sequence
P81623	Bos taurus	Metazoa	258.0	29	1	fold_1	MAAAIPRAASLSPLFPLLFLLSAPQDSSGLHTKGALPLDTI...
P28335	Homo sapiens	Metazoa	458.0	32	1	fold_1	MVNLRNAVHSFLVHLIGLLVWQ...
The script is devided in three parts
- Functions: 4 function. 
    One for obtaining the Cleavege site and respective cleavege region from the traingng tsv. 
    One for the matrix building. 
    One for obtaining the optimal score from the fragmnt of each sequence in the training set.
    One for the heatmap construction
- Training process: 
    The training process is inserted in a for loop in order to exchange variable names at each iteration and obtain a correct 5-fold cross-validation
    The functions are opportunly called so that for each cross-validation run are saved a heatmap matrix of the matrix model, a ROC curve and a file with the model matrix, the optimal th and the corresprctive f1 score.
- Final Output:
    in the last rows of the script is calculated the selected th as the avarage of the optimal th for each cross validation, 
    and the standard error SE as the standard deviation devided by the square root of five (number of validation run).
'''

#import pakages and set theme for graphs

from sys import argv
import pandas as pd
from sklearn.metrics import precision_recall_curve, roc_curve, roc_auc_score, matthews_corrcoef 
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
        for seq in val_seqs:
            if seq!='sequenza_non_trovata':
                final=0
                for i in range(0,len(seq)-window): 
                    kmer_n=seq[i:window+i]
                    tot=0
                    for aa, x in zip(kmer_n,range(0,window)): 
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


#region TRAINING
#endregion
th=[]
F1=[]
SEN=[]
ACC=[]
PPV=[]
MCC=[]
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
    else: raise IndexError('what happened')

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
    #save important information in a file
    with open(f'./results_cv{i}/results{i}.txt', 'w') as file:
        file.write(f'## CROSS VALIDATION RUN {i} model matrix and optimal TH\n')
        file.write('aas     -13             -12              -11             -10             -9             -8             -7              -6             -5              -4              -3            -2             -1              1            2\n')
        for  row in model_matrix.itertuples():
             linea=''
             for x in range(len(row)):
                linea+=str(row[x])+'\t'
             file.write(linea+'\n')
    #heatmap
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
    y_pred=[]
    for d in list(val_df.Scores):
         if d>= optimal_threshold:
              y_pred.append(1)
         else: y_pred.append(0)
    mcc=matthews_corrcoef(list(val_df.NP), y_pred)
    print(f'The optimal th for the cross validation run number {i} is {optimal_threshold}, for a f1 of {np.argmax(f1)*0.001}')
    th.append(optimal_threshold)
    F1.append(np.argmax(f1)*0.001)
    SEN.append(recall[np.argmax(f1)])
    PPV.append(precision[np.argmax(f1)])
    MCC.append(mcc)


    #endregion

    #region roc
    #parameters for the roc curve
    fpr, tpr, thresh =roc_curve(list(val_df.NP), list(val_df.Scores))
    auc_score=roc_auc_score(list(val_df.NP), list(val_df.Scores))

    with open(f'./results_cv{i}/results{i}.txt', 'a') as file:
             file.write('\n\n')
             file.write(f'#metrics:\n#TH: {optimal_threshold} \n#F1: {np.argmax(f1)*0.001}\n#SEN: {recall[np.argmax(f1)]}\n#PPV: {precision[np.argmax(f1)]}\n#MCC: {mcc}\n#ACC: {auc_score}')
        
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
    ACC.append(auc_score)
    #enddregion

#region FINAL OUTPUT
final_th=sum(th)/len(th)
SE_th=np.std(th)/math.sqrt(5)

th.append(final_th)
th.append(SE_th)

F1.append(sum(F1)/len(F1))
F1.append(np.std(F1)/math.sqrt(5))

ACC.append(sum(ACC)/len(ACC))
ACC.append(np.std(ACC)/math.sqrt(5))

SEN.append(sum(SEN)/len(SEN))
SEN.append(np.std(SEN)/math.sqrt(5))

PPV.append(sum(PPV)/len(PPV))
PPV.append(np.std(PPV)/math.sqrt(5))

MCC.append(sum(MCC)/len(MCC))
MCC.append(np.std(MCC)/math.sqrt(5))

final_table=pd.DataFrame({'': ['0','1','2','3','4','Mean', 'SE'], 'ACC':ACC, 'SEN':SEN, 'PPV':PPV, 'f1':F1, 'MCC':MCC, 'TH':th})
print(final_table)
final_table.to_csv('results.tsv', sep="\t", index=False)

print(f'The best th is {final_th}, with a standard error of {SE_th}')
#endregion