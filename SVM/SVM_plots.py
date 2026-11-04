import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sys import argv
from collections import Counter
from feature_extraction import feature_extraction, variance_filter, correlation_filter, cm_names


def n_terminal_plot(metr,hyp,cv1,cv2,cv3,cv4,cv5, benchmark, cm, filepath_aaindex):
    metr=pd.read_csv(metr, sep='\t', header=0)
    metr.columns = metr.columns.str.strip()
    hyp=pd.read_csv(hyp, sep='\t', header=0)
    cm= pd.read_csv(cm, sep='\t', header=0)
    cv1 = pd.read_csv(cv1, sep='\t', header=0)
    cv2 = pd.read_csv(cv2, sep='\t', header=0)
    cv3 = pd.read_csv(cv3, sep='\t', header=0)
    cv4 = pd.read_csv(cv4, sep='\t', header=0)
    cv5 = pd.read_csv(cv5, sep='\t', header=0)
    CV_merged= pd.concat([cv1, cv2, cv3,cv4,cv5], ignore_index=True)
    df_train= CV_merged.dropna(subset=['Sequence', 'SP'])
    bench = pd.read_csv(benchmark, sep='\t', header=0)
    bench = bench.dropna(subset=['Sequence', 'SP'])
    best_run= metr['MCC'].idxmax()
    optimal_k=int(hyp.loc[best_run, 'k'])

    fn_ids = cm['fn'].dropna().astype(str).str.strip().tolist()
    tp_ids = cm['tp'].dropna().astype(str).str.strip().tolist()
    
    df_fn = bench[bench['Ids'].isin(fn_ids)].copy()
    df_tp = bench[bench['Ids'].isin(tp_ids)].copy()
    df_train_pos = df_train[df_train['NP'].isin([1, '1'])].copy()
    
    
    feat_train = feature_extraction(df_train_pos, filepath_aaindex, n=40, median=optimal_k)
    feat_tp = feature_extraction(df_tp, filepath_aaindex, n=40, median=optimal_k)
    feat_fn = feature_extraction(df_fn, filepath_aaindex, n=40, median=optimal_k)
    
    standard_aas = 'AVLIMFPGSWTNQCDEKRHY'

    mean_train = feat_train.iloc[:, -20:].mean() * 100
    mean_tp = feat_tp.iloc[:, -20:].mean() * 100
    mean_fn = feat_fn.iloc[:, -20:].mean() * 100
#plot
    df_plot = pd.DataFrame({
        'Amino Acid': list(standard_aas),
        'Training Positives': mean_train.values,
        'Benchmark TP': mean_tp.values,
        'Benchmark FN': mean_fn.values
    })

    df_melt = df_plot.melt(id_vars='Amino Acid', var_name='Group', value_name='Frequency (%)')

    sns.set_theme(
        context='talk',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )
    plt.figure(figsize=(15, 7))
    sns.barplot(data=df_melt, x='Amino Acid', y='Frequency (%)', hue='Group')
    plt.title(f'N-terminal Composition Comparison (K={optimal_k} residues)', pad=20, fontweight='bold')
    plt.xlabel('Aminoacid', fontweight='bold')
    plt.ylabel('Frequency (%)', fontweight='bold')
    plt.legend(title='Sequence Group')
    
    plt.tight_layout()
    plt.savefig('output_plots/nterm_plot_svm.png', dpi=300)
    print("plot was succesfully generated in output_plots folder")

if __name__ == '__main__':
    # 10 argomenti da file + nome script = 11 parametri
    if len(argv) != 11:
        print("correct use: python3 SVM_plots.py output_training/outer_metrics_final.tsv output_training/hyperparameters.tsv ../data_prep/cv_fold/CV_1.tsv ../data_prep/cv_fold/CV_2.tsv ../data_prep/cv_fold/CV_3.tsv ../data_prep/cv_fold/CV_4.tsv ../data_prep/cv_fold/CV_5.tsv ../data_prep/sets/benchmark.tsv output_testing/cm_SVM.tsv input/aaindex1.txt")
        exit(1)
    n_terminal_plot(argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], argv[7], argv[8], argv[9], argv[10])