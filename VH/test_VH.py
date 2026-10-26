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
from sklearn.metrics import precision_recall_curve, roc_curve, roc_auc_score
import numpy as np
import math
import matplotlib.pyplot as plt
import seaborn as sns
import functions_VH as fun
from FP_FN import cm_names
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
    
    tn , tp, fn, fp= fun.cm_names(pred, bench_labels, ids)
    with open('./output_testing/results_VH.txt', 'w') as f:
        f.write(f"TN: {len(tn)}\n")
        f.write(f"TP: {len(tp)}\n")
        f.write(f"FN: {len(fn)}\n")
        f.write(f"FP: {len(fp)}\n")
        f.write(f"TH: {TH}\n")

    print (f"TN: {len(tn)}\n")
    print (f"TP: {len(tp)}\n")
    print (f"FN: {len(fn)}\n")  
    print (f"FP: {len(fp)}\n")
    print (f"TH: {TH}\n") 

    heatmap_cv=fun.heatmap(model_matrix_cv, './output_testing/' , 'cv')






if __name__=='__main__':
    cv1,cv2,cv3,cv4,cv5,benchmark, results= argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], argv[7]
    test_VH(cv1,cv2,cv3,cv4,cv5, benchmark, results,)
