#!/home/um43/python3
'''This function is used to test the von Heijne model. Function used in this script are collected 
in the file function_VH.py; 
The file saves the number of TP, TN, FP and FN for a given TH in a txt file. The optimal Th has been identified previously 
during the 5- fold validation process as the mean of the optimal th for each round. 

The script takes as input: 
- the five folds in not specific order
- the banchmark set
- the results tsv file from the training process
'''

import os
from sys import argv
import pandas as pd
from sklearn.metrics import precision_score, recall_score, accuracy_score, matthews_corrcoef, f1_score
import numpy as np
import math
import matplotlib.pyplot as plt
import seaborn as sns
import functions_VH as fun

sns.set_theme(
    context='talk',
    style='darkgrid',
    palette='Paired',
    font='sans-serif',
    font_scale=1,
    color_codes=True,
    rc={'axes.facecolor': '.9', 'grid.color':'.8'}
)

def test_VH(cv1,cv2,cv3,cv4,cv5, benchmark, results):
    cv1 = pd.read_csv(cv1, sep='\t', header=0)
    cv2 = pd.read_csv(cv2, sep='\t', header=0)
    cv3 = pd.read_csv(cv3, sep='\t', header=0)
    cv4 = pd.read_csv(cv4, sep='\t', header=0)
    cv5 = pd.read_csv(cv5, sep='\t', header=0)
    benchmark = pd.read_csv(benchmark, sep='\t', header=0)
    results= pd.read_csv(results, sep='\t', header=0)

    CV_merged= pd.concat([cv1, cv2, cv3,cv4,cv5], ignore_index=True)
    CV_merged= CV_merged.dropna(subset=['Sequence', 'SP'])
    cv_labels= [int(x) for x in CV_merged['NP']]
    train_positives = CV_merged[CV_merged['NP'] == 1]
    
    benchmark = benchmark.dropna(subset=['Sequence', 'SP'])
    bench_labels = [int(x) for x in benchmark['NP']]
    
    cv_list, valid_seq_cv = fun.get_cleavage_sites(train_positives ,seq_column='Sequence', cleavage_column='SP')

    model_matrix_cv=fun.calc_pssm(cv_list, valid_seq_cv)
    benchmark=fun.window(benchmark, model_matrix_cv, window=15)
    scores=benchmark['Scores'].tolist()
    ids=benchmark['Ids'].tolist()
    if len(scores) != len(bench_labels):
        raise ValueError(f"Length of scores ({len(scores)}) does not match length of benchmark labels ({len(bench_labels)}).")
    
    TH=results.loc[results.iloc[:, 0] == 'Mean', 'TH'].values[0]
    pred=[1 if x>=TH else 0 for x in scores]

    Precision, Recall, Accuracy, MCC, F1=precision_score(bench_labels, pred), recall_score(bench_labels, pred), accuracy_score(bench_labels, pred), matthews_corrcoef(bench_labels, pred) ,f1_score(bench_labels, pred)
    metrics={'Precision':Precision, 'Recall':Recall, 'Accuracy':Accuracy , 'MCC':MCC, 'F1':F1}
    metrics_df = pd.DataFrame.from_dict(metrics, orient='index').T
    metrics_df.to_csv('./output_testing/metrics_VH_testing.tsv', sep="\t", index=False)
    print(metrics_df)
    cm_df= fun.cm_names(pred, bench_labels, ids)
    
    cm_df.to_csv('./output_testing/cm_VH.tsv', sep="\t", index=False)
    #print(cm_df)

    heatmap_cv=fun.heatmap(model_matrix_cv, './output_testing/' , 'cv')






if __name__=='__main__':
    cv1,cv2,cv3,cv4,cv5,benchmark, results= argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], argv[7]
    test_VH(cv1,cv2,cv3,cv4,cv5, benchmark, results)