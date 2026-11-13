import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sys import argv
from collections import Counter
from feature_extraction import feature_extraction, variance_filter, correlation_filter, cm_names

def get_composition(sequence_list, k):
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
    counts = {aa: 0 for aa in amino_acids}
    total_aas = 0
    for seq in sequence_list:
        if pd.notna(seq) and isinstance(seq, str):
            n_term = seq[:k]
            for aa in n_term:
                if aa in amino_acids:
                    counts[aa] += 1
                    total_aas += 1          
    if total_aas == 0: return {aa: 0 for aa in amino_acids}
    return {aa: (count / total_aas) * 100 for aa, count in counts.items()}

def n_terminal_plot(train_set, bench, cm, K=40):
    train_df = pd.read_csv(train_set, sep='\t', header=0)
    bench_df = pd.read_csv(bench, sep='\t', header=0)
    cm_df = pd.read_csv(cm, sep='\t', header=0)
    
    train_pos = train_df[train_df['NP'].isin([1, '1'])]['Sequence'].tolist()
    #id extraction from confusion matrix
    tp_ids = cm_df['tp'].dropna().astype(str).str.strip().tolist()
    fn_ids = cm_df['fn'].dropna().astype(str).str.strip().tolist()
    bench_df['Ids'] = bench_df['Ids'].astype(str).str.strip()

    tp_seqs = bench_df[bench_df['Ids'].isin(tp_ids)]['Sequence'].tolist()
    fn_seqs = bench_df[bench_df['Ids'].isin(fn_ids)]['Sequence'].tolist()

    print(f"Gruppi isolati con successo:")  
    print(f"- Positive Training Set: {len(train_pos)} sequenze")
    print(f"- True Positive Bench  : {len(tp_seqs)} sequenze")
    print(f"- False Negative Bench : {len(fn_seqs)} sequenze")
    print(f"Calcolo frequenze per K={K} in corso...")
    #n term composition calculation
    comp_train = get_composition(train_pos, K)
    comp_tp = get_composition(tp_seqs, K)
    comp_fn = get_composition(fn_seqs, K)
    #plot
    df_plot = pd.DataFrame({
        'Amino Acid': list('ACDEFGHIKLMNPQRSTVWY'),
        'Positive Training (NP=1)': [comp_train[aa] for aa in 'ACDEFGHIKLMNPQRSTVWY'],
        'True Positive Bench': [comp_tp[aa] for aa in 'ACDEFGHIKLMNPQRSTVWY'],
        'False Negative Bench': [comp_fn[aa] for aa in 'ACDEFGHIKLMNPQRSTVWY']
    })
    
    df_melt = df_plot.melt(id_vars='Amino Acid', var_name='Group', value_name='Frequency (%)')
    
    #plot
    #sns.set_theme(context='talk', style='whitegrid', palette='Set2')
    sns.set_theme(
        context='talk',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )
    plt.figure(figsize=(14, 7))
    sns.barplot(data=df_melt, x='Amino Acid', y='Frequency (%)', hue='Group')
    
    plt.title(f'N-terminal Composition (First {K} residues)', pad=20, fontweight='bold')
    plt.xlabel('Amino Acid', fontweight='bold')
    plt.ylabel('Frequency (%)', fontweight='bold')
    plt.legend(title='Dataset')
    plt.tight_layout()
    output_filename = 'output_plots/nterm_plot.png'
    plt.savefig(output_filename, dpi=300)
    print(f"Graphic generated and saved as: {output_filename}")

if __name__ == '__main__':
    if len(argv) != 4:
        print("correct use: python3 SVM_plots.py ../data_prep/sets/train.tsv data_prep/sets/benchmark.tsv output_testing/cm_SVM.tsv")
        exit(1)

n_terminal_plot(argv[1], argv[2], argv[3], K=40)

