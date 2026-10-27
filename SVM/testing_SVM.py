'''in this file you can find the functions to test the SVM model'''
#!/home/um43/python3
import numpy as np
import matplotlib.pyplot as plt
from sys import argv
import pandas as pd
import statistics as st
from collections import Counter
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import ProtParamData
from sklearn.ensemble import RandomForestClassifier
from feature_extraction import feature_extraction, variance_filter, correlation_filter, cm_names
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.metrics import matthews_corrcoef, precision_score, recall_score, accuracy_score 
import math
import os
from contextlib import redirect_stdout, redirect_stderr

'''Prendere la miglior combinazione ottenuta ($K$ feature, $C$, $\gamma$).
Riaddestrare l'SVM di produzione sull'intero training set (unendo tutti e 5 i fold).
Testare il modello una sola volta sul benchmarking set.'''

def test_SVM(metr,hyp,cv1,cv2,cv3,cv4,cv5, benchmark, filepath):
    #best hyperparameters
    metr=pd.read_csv(metr, sep='\t', header=0)
    hyp=pd.read_csv(hyp, sep='\t', header=0)
    best_run= metr['MCC'].idxmax()
    k,C,gamma=int(hyp.loc[best_run, 'k']), (hyp.loc[best_run, 'C']), (hyp.loc[best_run, 'gamma'])
    print(f"best hyperparameters: Top-{k} features, C={C}, Gamma={gamma}")
    cv1 = pd.read_csv(cv1, sep='\t', header=0)
    cv2 = pd.read_csv(cv2, sep='\t', header=0)
    cv3 = pd.read_csv(cv3, sep='\t', header=0)
    cv4 = pd.read_csv(cv4, sep='\t', header=0)
    cv5 = pd.read_csv(cv5, sep='\t', header=0)
    benchmark = pd.read_csv(benchmark, sep='\t', header=0)
    
    CV_merged= pd.concat([cv1, cv2, cv3,cv4,cv5], ignore_index=True)
    CV_merged= CV_merged.dropna(subset=['Sequence', 'SP'])
    cv_labels= [int(x) for x in CV_merged['NP']]

    lista_sp = [int(x) for x in CV_merged['SP'] if x not in ['True', 'False']]
    median = int(np.median(lista_sp))


    #filter features 
    cv_features_train=feature_extraction(CV_merged, filepath, n=40, median=median)
    cv_features_train=cv_features_train.set_index("Ids")
    cv_features_train.index = cv_features_train.index.map(lambda x: x[0] if isinstance(x, tuple) else x)
   
    cv_train_var, cv_final_var=variance_filter(cv_features_train, var_threshold=0.00)
    cv_train_corr, cv_final_corr=correlation_filter(cv_train_var, corr_threshold=0.90)

    #random forest
    rf_out = RandomForestClassifier(n_estimators=500, random_state=0).fit(cv_train_corr, cv_labels)
    ranking_out = np.argsort(rf_out.feature_importances_)[::-1]
    
    #topk
    final_features_names = [cv_final_corr[i] for i in ranking_out[:k]]
    cv_train_final = cv_train_corr.loc[:, final_features_names]

    #benchmark
    bench=benchmark.dropna(subset=['Sequence', 'SP'])
    bench_labels= [int(x) for x in bench['NP']]

    bench_features_test=feature_extraction(bench, filepath, n=40, median=median)
    bench_features_test=bench_features_test.set_index("Ids")
    bench_features_test.index = bench_features_test.index.map(lambda x: x[0] if isinstance(x, tuple) else x)
    
    bench_final = bench_features_test.loc[:, final_features_names]


    #SVM
    scaler = StandardScaler().fit(cv_train_final)
    svm_final = SVC(C=C, kernel='rbf', gamma=gamma)
    svm_final.fit(scaler.transform(cv_train_final), cv_labels)
    bench_predictions = svm_final.predict(scaler.transform(bench_final))  

    #metrics
    mcc = matthews_corrcoef(bench_labels, bench_predictions)
    ppv = precision_score(bench_labels, bench_predictions, zero_division=0)
    sen = recall_score(bench_labels, bench_predictions, zero_division=0)
    acc = accuracy_score(bench_labels, bench_predictions)
    f1_final = 2 * (ppv * sen) / (ppv + sen) if (ppv + sen) > 0 else 0

    #False positive and false negatives extraction
    bench_names = bench_features_test.index.tolist()
    output_SVM_df = cm_names(bench_predictions, bench_labels, bench_names)

#output
    print("final results SVM on benchmark set:")
    print(f"selected features: {final_features_names}")
    print(f"MCC      : {mcc:.4f}")
    print(f"Precision: {ppv:.4f}")
    print(f"Recall   : {sen:.4f}")
    print(f"Accuracy : {acc:.4f}")
    print(f"F1 Score : {f1_final:.4f}")

#save into files
    output_SVM_df.to_csv('./output_testing/cm_SVM.tsv', sep="\t", index=False)
    print(output_SVM_df)
    with open('./output_testing/metrics.txt', 'w') as file:
    	file.write(f"MCC      : {mcc:.4f}\n")
    	file.write(f"Precision: {ppv:.4f}\n")
    	file.write(f"Recall   : {sen:.4f}\n")
    	file.write(f"Accuracy : {acc:.4f}\n")
    	file.write(f"F1 Score : {f1_final:.4f}\n")




if __name__ == '__main__':
# Lo script richiede 7 parametri: metriche, hyperparameters, 5 fold, 1 benchmark, 1 filepath (aaindex)
    if len(argv) != 10:
        print("Uso corretto: python3 final_SVM.py metr hyperpar cv1 cv2 cv3 cv4 cv5 benchmark aaindex")
        exit(1)
    metr, hyp = argv[1], argv[2]    
    cv1, cv2, cv3, cv4, cv5 =  argv[3], argv[4], argv[5], argv[6], argv[7]
    benchmark, filepath = argv[8], argv[9]

    test_SVM(metr, hyp, cv1, cv2, cv3, cv4, cv5, benchmark, filepath)
