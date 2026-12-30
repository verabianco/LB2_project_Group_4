#!/home/um43/python3
import sys
from sys import argv
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib_venn import venn3
from collections import Counter
#python3 final_evaluation.py ../data_prep/sets/train.tsv ../data_prep/sets/benchmark.tsv ../VH/output_testing/cm_VH.tsv VH ../SVM/output_testing/cm_SVM.tsv SVM ../DL/output_testing/cm_DL.tsv DL
#training, tsv, cm_names_VH, output_name_VH, cm_names_SVM, output_name_SVM, cm_names_DL, output_name_DL = argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], argv[7], argv[8]

def species_pie_chart(cm_names, tsv, output_name):
    sns.set_theme()
    sns.set_theme(
        context='paper',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )

    #open files
    fp = pd.read_csv(cm_names, sep = "\t")['fp'].to_list()
    fn = pd.read_csv(cm_names, sep = "\t")['fn'].to_list()

    df_tsv=pd.read_csv(tsv, sep = "\t")

    #get correct data
    #questa cosa è sbagliata devo mettere quella cosa di loc
    species_list_fp=[]
    for name in fp:
        if name in df_tsv['Ids'].to_list():
            Species = df_tsv.loc[df_tsv['Ids'] == name, 'Species'].item()
            species_list_fp.append(Species)

    species_list_fn=[]
    for name in fn:
        if name in df_tsv['Ids'].to_list():
            Species = df_tsv.loc[df_tsv['Ids'] == name, 'Species'].item()
            species_list_fn.append(Species)

    counts_fp = pd.Series(species_list_fp).value_counts()
    counts_fn = pd.Series(species_list_fn).value_counts()

    total_fp = counts_fp.sum()
    legend_labels_fp = [
        f"{label} ({(val / total_fp) * 100:.1f}%)"
        for label, val in zip(counts_fp.index, counts_fp)
    ]

    total_fn = counts_fn.sum()
    legend_labels_fn = [
        f"{label} ({(val / total_fn) * 100:.1f}%)"
        for label, val in zip(counts_fn.index, counts_fn)
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 7))
    fig.suptitle(f'Species Distribution Analysis\nFP vs FN of {output_name} method', fontweight='bold', fontsize=14)

    #wedges_fn, _ = ax1.pie(counts_fn, startangle=0, counterclock=False)
    #wedges_fp, _ = ax2.pie(counts_fp, startangle=180, counterclock=False)
    wedges_fn, _, _ = ax1.pie(
        counts_fn,
        startangle=0,
        counterclock=False,
        autopct=lambda pct: f'{pct:.1f}%' if pct > 4.5 else '',
        pctdistance=0.75,
        textprops={'color': 'white', 'fontweight': 'bold'}
    )
    wedges_fp, _, _ = ax2.pie(
        counts_fp,
        startangle=180,
        counterclock=False,
        autopct=lambda pct: f'{pct:.1f}%' if pct > 9 else '',
        pctdistance=0.7,
        textprops={'color': 'white', 'fontweight': 'bold'}
    )

    ax1.set_title('False Negatives', fontweight='bold', pad=15)
    ax2.set_title('False Positives', fontweight='bold', pad=15)

    # Legend
    ax1.legend(
        wedges_fn, legend_labels_fn,
        title="Species",
        loc="upper center",
        bbox_to_anchor=(0.5, -0.05),
        frameon=True,
        fontsize=9
    )
    ax2.legend(
        wedges_fp, legend_labels_fp,
        title="Species",
        loc="upper center",
        bbox_to_anchor=(0.5, -0.05),
        frameon=True,
        fontsize=9
    )

    plt.subplots_adjust(wspace=0.2)
    plt.savefig(f'./plots_{output_name}/species_dist_{output_name}.png', dpi=500, format='png', bbox_inches='tight')
    plt.close()

def tm_plot(cm_vh, cm_svm, cm_dl, tsv):
    sns.set_theme()
    sns.set_theme(
        context='paper',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )

    fp_vh = pd.read_csv(cm_vh, sep = "\t")['fp'].str.strip().to_list()
    fp_svm = pd.read_csv(cm_svm, sep = "\t")['fp'].str.strip().to_list()
    fp_dl = pd.read_csv(cm_dl, sep = "\t")['fp'].str.strip().to_list()

    metadata_df = pd.read_csv(tsv, header=None, sep='\t')

    all_ids = metadata_df[0].astype(str).str.strip().to_list()

    fp_first90_vh = 0
    for id in fp_vh:
        if id in all_ids:
                index = metadata_df[metadata_df[0] == id].index[0]
                val = metadata_df.loc[index, 4]
                if 'true' in str(val).strip().lower():
                        fp_first90_vh += 1

    fp_first90_svm = 0
    for id in fp_svm:
        if id in all_ids:
                index = metadata_df[metadata_df[0] == id].index[0]
                val = metadata_df.loc[index, 4]
                if 'true' in str(val).strip().lower():
                        fp_first90_svm += 1

    fp_first90_dl = 0
    for id in fp_dl:
            if id in all_ids:
                    index = metadata_df[metadata_df[0] == id].index[0]
                    val = metadata_df.loc[index, 4]
                    if 'true' in str(val).strip().lower():
                            fp_first90_dl += 1

    tm_baseline = ((metadata_df[4] == 'True').sum()/len(metadata_df))* 100

    tm_fp_vh = (fp_first90_vh/len(fp_vh)) * 100
    tm_fp_svm = (fp_first90_svm/len(fp_svm)) * 100
    tm_fp_dl = (fp_first90_dl/len(fp_dl)) * 100

    categories = ['von Heijne FPs\n'+str(tm_fp_vh)[:4]+'%', 'SVM FPs\n'+str(tm_fp_svm)[:4]+'%','CNN FPs\n'+str(tm_fp_dl)[:4]+'%', 'Benchmark Negatives\n'+str(tm_baseline)[:4]+'%']
    percentages = [tm_fp_vh, tm_fp_svm, tm_fp_dl, tm_baseline]
    fig, ax = plt.subplots(figsize=(8, 5))
    sns.barplot(x = categories, y = percentages, ax = ax)
    ax.set_title(' % (TM) helix in the protein N-terminus')
    ax.set_ylabel('Percentage (%)')
    ax.set_ylim(0, 12) 
    #ax.bar_label(ax.containers[0], fmt='%.1f%%', padding=3)
    plt.savefig(f'./barplot_TM.png', dpi=300, format='png', bbox_inches ='tight')
    plt.clf()

def get_cleavege_site(cm_names, tsv, output_name):

    names = pd.read_csv(cm_names, sep = "\t")['fn'].to_list()
    df_b=pd.read_csv(tsv, sep = "\t", header=0)
    sequences=df_b['Sequence'].to_list()
    
    with  open(f'./plots_{output_name}/SP_region_{output_name}.txt', 'w') as output:
        for name, seq in zip(names, sequences):
                if name in list(df_b['Ids']):
                    CS = int(df_b.loc[df_b['Ids'] == name, 'SP'].item())
                    output.write(seq[CS-13:CS]+'|'+seq[CS:CS+2]+'\n')
                else: continue

def confusion_matrix(cm_names_vh, cm_names_svm, cm_names_dl):
    sns.set_theme()
    sns.set_theme(
        context='paper',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )

    def get_cm(cm_names):
        '''function that takes as input a cm with names and construct a cm with numbers'''
        tn=len(cm_names['tn'].dropna().to_list())
        tp=len(cm_names['tp'].dropna().to_list())
        fn=len(cm_names['fn'].dropna().to_list())
        fp=len(cm_names['fp'].dropna().to_list())

        cm=pd.DataFrame({'Pred Neg': [tn, fn], 'Pred Pos': [fp, tp]}, index = ['True Neg', 'True Pos'])
        return cm
    df_cm_names_vh=pd.read_csv(cm_names_vh, sep='\t', header = 0)
    df_cm_names_svm=pd.read_csv(cm_names_svm, sep='\t', header = 0)
    df_cm_names_dl=pd.read_csv(cm_names_dl, sep='\t', header = 0)
    cm_VH = get_cm(df_cm_names_vh)
    cm_SVM= get_cm(df_cm_names_svm)
    cm_DL= get_cm(df_cm_names_dl)

    fig, axes = plt.subplots(1, 3, figsize=(10, 4))

    sns.heatmap(cm_VH, annot=True, fmt="d", ax=axes[0], cbar=True ,cmap=sns.cubehelix_palette(start=1.1, rot=0.25, dark=0.35, light=0.85, as_cmap=True))
    axes[0].set_title(f"Confusion Matrix - Von Heijne Method")
    axes[0].set_xlabel("Predicted label")
    axes[0].set_ylabel("True label")

    sns.heatmap(cm_SVM, annot=True, fmt="d", ax=axes[1], cbar=True, cmap=sns.cubehelix_palette(dark=0.35, light=.85,as_cmap=True))
    axes[1].set_title(f"Confusion Matrix - SVM Method")
    axes[1].set_xlabel("Predicted label")
    axes[1].set_ylabel("True label")

    sns.heatmap(cm_DL, annot=True, fmt="d", ax=axes[2], cbar=True, cmap=sns.cubehelix_palette(start=.2,rot=-.3, dark=0.35, light=.85,as_cmap=True))
    axes[2].set_title(f"Confusion Matrix - DL Method")
    axes[2].set_xlabel("Predicted label")
    axes[2].set_ylabel("True label")

    plt.tight_layout()
    plt.savefig('./confusion_matrices.png', dpi=300, format='png', bbox_inches ='tight')
    plt.clf()

def sp_lenght_distribution(cm_svm, tsv, training, output_name):

    sns.set_theme()
    sns.set_theme(
        context='paper',
        style='darkgrid',
        palette='Paired',
        font='sans-serif',
        font_scale=1,
        color_codes=True,
        rc={'axes.facecolor': '.9', 'grid.color':'.8'}
    )

    #apri banch
    df_bench = pd.read_csv(tsv, sep='\t', header = 0)
    #df_bench['NP'] = df_bench['NP'].astype(int)
    df_bench['SP'] = pd.to_numeric(df_bench['SP'], errors='coerce')
    banch_pos = df_bench[df_bench['NP'].isin([1, "1"])].dropna(subset=['SP'])

    #apri training
    df_train = pd.read_csv(training, sep='\t', header = 0)
    #df_train['NP'] = df_train['NP'].astype(int)
    df_train['SP'] = pd.to_numeric(df_train['SP'], errors='coerce')

    #training positive
    positivi_reali = df_train[df_train['NP'].isin([1, "1"])].dropna(subset=['SP'])
    lunghezze_tutti = positivi_reali['SP']

    #true positives and true negatives
    df_cm_svm = pd.read_csv(cm_svm, sep='\t', header = 0)
    fn_ids = df_cm_svm['fn'].dropna().tolist()
    tp_ids = df_cm_svm['tp'].dropna().tolist()

    #true positives
    lunghezze_tp = banch_pos[banch_pos['Ids'].isin(tp_ids)]['SP']

    #false negatives
    lunghezze_fn = banch_pos[banch_pos['Ids'].isin(fn_ids)]['SP']

    # Controllo
    #print("\n--- Riassunto Dati SVH per Plot ---")
    #print(f"Totale Positivi nel benchmark: {len(lunghezze_tutti)}")
    #print(f"TP che hanno un valore SP: {len(lunghezze_tp)}")
    #print(f"FN che hanno un valore SP: {len(lunghezze_fn)}")

    #plot

    plt.figure(figsize= (10, 6))
    sns.kdeplot(
        data=lunghezze_tutti,
        label="Tutti i Positivi (Training)",
        fill=True,
        common_norm=False,
        palette=sns.color_palette("ch:s=-.2,r=.6", as_cmap=True),
        alpha=0.5,
        linewidth=2
    )

    sns.kdeplot(
        data=lunghezze_tp,
        label="True Positives (TP) in SVM",
        fill=True,
        common_norm=False,
        palette=sns.color_palette("ch:s=-.2,r=.6", as_cmap=True),
        alpha=0.3,
        linewidth=2
    )

    sns.kdeplot(
        data=lunghezze_fn,
        label="False Negatives (FN) in SVM",
        fill=True,
        common_norm=False,
        palette=sns.color_palette("ch:s=-.2,r=.6", as_cmap=True),
        alpha=0.3,
        linewidth=2

    )


    plt.title(f'SP Length Distribution: {output_name} error analysis', pad=20, fontweight='bold')
    plt.xlabel('Signal Peptide Length')
    plt.ylabel('Density')
    plt.xlim(10, 40)
    plt.legend()
    plt.tight_layout()


    plt.savefig(f'./plots_{output_name}/svm_sp_length_hist_{output_name}.png', dpi=500, format='png')
    plt.clf()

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

def n_terminal_plot(train_set, bench, cm, output_name, K=40):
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

    #print(f"- Positive Training Set: {len(train_pos)} sequences")
    #print(f"- True Positive Bench  : {len(tp_seqs)} sequences")
    #print(f"- False Negative Bench : {len(fn_seqs)} sequences")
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
    
    plt.title(f'N-terminal Composition (First {K} residues) - {output_name} method', pad=20, fontweight='bold')
    plt.xlabel('Amino Acid', fontweight='bold')
    plt.ylabel('Frequency (%)', fontweight='bold')
    plt.legend(title='Dataset')
    plt.tight_layout()
    output_filename = f'./plots_{output_name}/nterm_plot_{output_name}.png'
    plt.savefig(output_filename, dpi=300)
    #print(f"Graphic generated and saved as: {output_filename}")

def ven_diagram(cm1, cm2, cm3, group):
     
    sns.set_theme()
    sns.set_theme(
            context='paper',
            style='darkgrid',
            palette='Paired',
            font='sans-serif',
            font_scale=1,
            color_codes=True,
            rc={'axes.facecolor': '.9', 'grid.color':'.8'}
        )
    fn_vh=set(pd.read_csv(cm1, sep='\t', header = 0)[group].dropna().tolist())
    fn_svm=set(pd.read_csv(cm2, sep='\t', header = 0)[group].dropna().tolist())
    fn_dl=set(pd.read_csv(cm3, sep='\t', header = 0)[group].dropna().tolist())
    all_three = fn_vh & fn_svm & fn_dl

    fig, ax = plt.subplots(figsize=(6, 6))
    venn = venn3([fn_vh, fn_svm, fn_dl], set_labels=("VH", "SVM", "CNN"), ax=ax)
    ax.set_title(f"Overlapping {group}")
    plt.tight_layout()

    fig.savefig(f"./venn_diagram_{group}.png", dpi=300, bbox_inches="tight")

    plt.clf()



if __name__=='__main__':
    training, tsv, cm_names_VH, output_name_VH , cm_names_SVM, output_name_SVM, cm_names_DL, output_name_DL =argv[1],argv[2],argv[3], argv[4],argv[5],argv[6], argv[7],argv[8]

    #piecharts
    print('species_pie_chart building')
    species_pie_chart(cm_names_VH, tsv, output_name_VH)
    species_pie_chart(cm_names_SVM, tsv, output_name_SVM)
    species_pie_chart(cm_names_DL, tsv, output_name_DL)

    #barplot
    print('barplot bonstruction')
    tm_plot(cm_names_VH, cm_names_SVM, cm_names_DL,tsv )

    #get cleavege site
    print('get cleavege site')
    get_cleavege_site(cm_names_VH, tsv, output_name_VH)
    get_cleavege_site(cm_names_SVM, tsv, output_name_SVM)
    get_cleavege_site(cm_names_DL, tsv, output_name_DL)

    #confusion matrices:
    print('cm construction')
    confusion_matrix(cm_names_VH, cm_names_SVM, cm_names_DL)

    #analysis of SP length distribution on false negatives

    print('SP length distribution plot construction')
    sp_lenght_distribution(cm_names_VH, tsv, training, output_name_VH)
    sp_lenght_distribution(cm_names_SVM, tsv, training, output_name_SVM)
    sp_lenght_distribution(cm_names_DL, tsv, training, output_name_DL)

    #n terminal plot
    print('n terminal plot')
    n_terminal_plot(training, tsv, cm_names_SVM,output_name_SVM, K=40 )
    n_terminal_plot(training, tsv, cm_names_DL, output_name_DL, K=40)

    #ven diagram
    print('venn diagram')
    ven_diagram(cm_names_VH, cm_names_SVM, cm_names_DL, 'fn')
    ven_diagram(cm_names_VH, cm_names_SVM, cm_names_DL, 'fp')



