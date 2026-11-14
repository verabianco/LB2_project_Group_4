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
from feature_extraction import scales_aaindex, feature_extraction, correlation_filter, variance_filter
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.metrics import matthews_corrcoef, precision_score, recall_score, accuracy_score 
import math
import os
from contextlib import redirect_stdout, redirect_stderr


def in_out_loop(cv1,cv2,cv3,cv4,cv5, filepath):
    cv1 = pd.read_csv(cv1, sep='\t', header=0)
    cv2 = pd.read_csv(cv2, sep='\t', header=0)
    cv3 = pd.read_csv(cv3, sep='\t', header=0)
    cv4 = pd.read_csv(cv4, sep='\t', header=0)
    cv5 = pd.read_csv(cv5, sep='\t', header=0)

    train1, train2 , train3, train4, test= cv1, cv2, cv3, cv4, cv5
    tr1, tr2, tr3, val = train1, train2 , train3, train4
    parameters={}
    HP={}
    #outer loop
    for out in range(0,5):
        print(f'\n\n\n\nstarting outer loop {out}')
        if out==0:
            train1, train2 , train3, train4, test= cv1, cv2, cv3, cv4, cv5
        elif out==1:
            test, train1, train2 , train3, train4= cv1, cv2, cv3, cv4, cv5
        elif out==2:
            train1, test, train2 , train3, train4= cv1, cv2, cv3, cv4, cv5
        elif out==3:
            train1, train2, test, train3, train4= cv1, cv2, cv3, cv4, cv5
        elif out==4:
            train1, train2, train3, test, train4= cv1, cv2, cv3, cv4, cv5

        mcc={}
        for inn in range(0,4):
            print(f'\n\n\n\nSTARTING INNER LOOP {inn}')
            if inn ==0:
                tr1, tr2, tr3, val=train1, train2 , train3, train4
            if inn ==1:
                val, tr1, tr2, tr3=train1, train2 , train3, train4
            if inn ==2:
                tr1, val, tr2, tr3=train1, train2 , train3, train4
            if inn ==3:
                tr1, tr2, val, tr3=train1, train2 , train3, train4

            #merging the training set and filtering
            training_merged = pd.concat([tr1, tr2, tr3], ignore_index=True)
            training_merged = training_merged.dropna(subset=['Sequence'])
            training = training_merged.dropna(subset=['SP'])
            train_lables=[int(x) for x in list(training['NP'])]

            #filtering the validation
            val=val.dropna(subset=['Sequence'])
            validation=val.dropna(subset=['SP'])
            val_lables=[int(x) for x in list(validation['NP'])]

            #median calculation
            lista_s= training['SP']
            lista_sp=[]
            for x in lista_s:
                if x!='True' and x!='False':
                    lista_sp.append(x)
            lista_sp=[int(x) for x in lista_sp]
            m=int(np.median(lista_sp))

            #feature extraction and variance and correlation filtering for training
            training_f= feature_extraction(training,filepath, n=40, median=m)
            training_f = training_f.set_index("Ids")
            training_f.index = training_f.index.map(lambda x: x[0] if isinstance(x, tuple) else x)

            training_f, kept_var_names_t = variance_filter(training_f, var_threshold=0.0)
            training_f, kept_corr_names_t = correlation_filter(training_f, corr_threshold=0.90)
            
            #feature estraction and variance and correlation filtering for validation
            validation_f= feature_extraction(validation, filepath, n=40, median=m)
            validation_f = validation_f.set_index("Ids")
            validation_f.index = validation_f.index.map(lambda x: x[0] if isinstance(x, tuple) else x)
            validation_f = validation_f.loc[:, kept_corr_names_t]
            
            
            #numero delle features
            D=len(kept_corr_names_t)
            K = [D/4, D/2, D]
            C = [1, 4, 16] 
            G = [0.5, 1, 2]
            #random forest 
            rf = RandomForestClassifier(n_estimators=500, random_state=0).fit(training_f, train_lables)
            ranking = np.argsort(rf.feature_importances_)[::-1] # most important first
            for k in K:
                for g in G:
                    g=g/k
                    for c in C:
                        k=int(k)
                        X_train_k = training_f.iloc[:, ranking[:k]]
                        X_val_k = validation_f.iloc[:, ranking[:k]]
                        scaler = StandardScaler().fit(X_train_k) # fit on the training data only
                        clf = SVC(C=c, kernel='rbf', gamma=g).fit(scaler.transform(X_train_k), train_lables)
                        #print("Classi vere:", np.unique(val_lables, return_counts=True))
                        #print("Classi predette:", np.unique(clf.predict(scaler.transform(X_val_k)), return_counts=True))
                        matcc=matthews_corrcoef(clf.predict(scaler.transform(X_val_k)), val_lables)
                        mcc[matcc] = [inn, k, c, g]
                        
        print(f'\n\n\n\n FINE INNER LOOP PER OUT N {out}')
        #select best hyperparameters from the inner loop
        max_mcc=max(list(mcc.keys()))
        best_hp=mcc[max_mcc]
        best_inn, best_k, best_C, best_g= best_hp[0], best_hp[1], best_hp[2], best_hp[3]
        HP[out]=[best_k, best_C, best_g]
        print(best_inn, best_k, best_C, best_g)
        #build and filter the testing 
        training_merged_out = pd.concat([train1, train2, train3, train4], ignore_index=True)
        training_merged_out = training_merged_out.dropna(subset=['Sequence'])
        training_out = training_merged_out.dropna(subset=['SP'])
        train_lables_out=[int(x) for x in list(training_out['NP'])]

        #build and filter the testing 
        test = test.dropna(subset=['Sequence'])
        test = test.dropna(subset=['SP'])
        test_lables_out=[int(x) for x in list(test['NP'])]

        #find the median of sp
        lista_s_out= training_out['SP']
        lista_sp_out=[]
        for x in lista_s_out:
            if x!='True' and x!='False':
                lista_sp_out.append(x)
        lista_sp_out=[int(x) for x in lista_sp_out]
        m_out=int(np.median(lista_sp_out))

        #apply feature extraction in tr and tst
        training_out_f= feature_extraction(training_out, filepath, n=40, median=m_out)
        training_out_f = training_out_f.set_index("Ids")
        training_out_f.index = training_out_f.index.map(lambda x: x[0] if isinstance(x, tuple) else x)
        
        training_out_f, kept_var_names_tout = variance_filter(training_out_f, var_threshold=0.0)
        training_out_f, kept_corr_names_tout = correlation_filter(training_out_f, corr_threshold=0.90)

        #testing feature extraction and filtering
        testing_out_f= feature_extraction(test, filepath, n=40,median= m_out)
        testing_out_f = testing_out_f.set_index("Ids")
        testing_out_f.index = testing_out_f.index.map(lambda x: x[0] if isinstance(x, tuple) else x)
        testing_out_f = testing_out_f.loc[:, kept_corr_names_tout]
        
        #random forest
        rf_out = RandomForestClassifier(n_estimators=500, random_state=0).fit(training_out_f, train_lables_out)
        ranking_out = np.argsort(rf_out.feature_importances_)[::-1]

        #taking just best_k features calculated in the inner loop
        X_trainout_k = training_out_f.iloc[:, ranking_out[:best_k]]
        X_test_k = testing_out_f.iloc[:, ranking_out[:best_k]]

        scaler_out = StandardScaler().fit(X_trainout_k) 
        model = SVC(C=best_C, kernel='rbf', gamma=best_g).fit(scaler_out.transform(X_trainout_k), train_lables_out)

        #metrics evaluation
        model_tested=model.predict(scaler_out.transform(X_test_k))
        
        MCC = matthews_corrcoef(model_tested, test_lables_out)
        PPV= precision_score(test_lables_out, model_tested)
        SEN= recall_score(test_lables_out, model_tested)
        Accuracy= accuracy_score(test_lables_out, model_tested)
        F1= (2 * precision_score(test_lables_out, model_tested) * recall_score(test_lables_out, model_tested)) / (precision_score(test_lables_out, model_tested) + recall_score(test_lables_out, model_tested))

        parameters[out]=[MCC, PPV, SEN, Accuracy, F1]

    #fine
    means=[]
    SE=[]
    #per 5 metriche // MCC, PPV, SEN, Accuracy, F1
    for i in range(5):
        summ=[]
        for j in range(len(list(parameters.values()))):
            summ.append(list(parameters.values())[j][i])
        means.append(sum(summ)/5)
        SE.append(np.std(summ)/math.sqrt(5))
    parameters['means']=means
    parameters['SE']=SE
    print(parameters)

    #save hyperparameters for outer run
    df_hp = pd.DataFrame.from_dict(HP, orient='index', columns=['k','C','gamma'])
    df_hp.index = ['Run 0', 'Run 1', 'Run 2', 'Run 3', 'Run 4']

    df_hp_to_save = df_hp.reset_index()
    df_hp_to_save = df_hp_to_save.rename(columns={'index': 'Fold/Stats'})
    df_hp_to_save.to_csv('./output_training/hyperparameters.tsv', sep="\t", index=False)
    print(df_hp)

    #save metric for outer run
    metric_names = ['MCC', 'PPV', 'SEN', 'Accuracy', 'F1']
    df_par = pd.DataFrame.from_dict(parameters, orient='index', columns=metric_names)
    df_par.index = ['Run 0', 'Run 1', 'Run 2', 'Run 3', 'Run 4', 'Mean', 'SE']    
    print("\nFinal Results for Nested Cross-Validation:")
    df_par_to_save = df_par.reset_index()
    df_par_to_save = df_par_to_save.rename(columns={'index': 'Fold/Stats'})    
    df_par_to_save.to_csv('./output_training/outer_metrics_final.tsv', sep="\t", index=False)
    print(df_par)
    print('END NESTED VALIDATION')



if __name__=='__main__':
    cv1,cv2,cv3,cv4,cv5, filepath= argv[1], argv[2], argv[3], argv[4], argv[5], argv[6]
    in_out_loop(cv1,cv2,cv3,cv4,cv5, filepath)



        
        
                        
                
                

            

