#!/home/um43/python3

import sys
from sys import argv
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.patches import Patch

#python3 plots.py ../data_prep/sets/train.tsv ../data_prep/sets/benchmark.tsv

import pandas as pd
import numpy as np

def clean_dataset(df):
    numeric_cols = ["Length", "SP", "NP"]
    df[numeric_cols] = df[numeric_cols].apply(pd.to_numeric, errors="coerce")
    before = len(df)
    #df= df.dropna(subset=numeric_cols)

    df[numeric_cols] = df[numeric_cols].astype("int64")
    print('initial rows:', before)
    print("Rows removed:", before - len(df))
    return df

def taxonomy_pie(df, name):
    print(f'TAXONOMY PIE FOR {name}')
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

    taxa= ['Metazoa', 'Fungi', 'Viridiplantae']
    discard_taxa= ['Amoebozoa', 'Cryptophyceae', 'Discoba', 'Glaucocystophyceae', 'Haptista', 'Metamonada', 'Rhodophyta', 'Sar']
    df.loc[~df['Taxonomy'].isin(taxa), 'Taxonomy'] = 'Others'
    counts = df['Taxonomy'].value_counts()
    #print(counts)
    fig, ax = plt.subplots()
    pie = ax.pie(counts, labels=counts.index, autopct="%1.1f%%", counterclock=False, startangle=0, colors=["#4582e3bd", "#54d171d1", "#eb5358d4", "#9d85ead1", "#f2d776d3", "#58caedd1"])
    plt.title(f'Taxonomy Distribution ({name} Set)')
    plt.axis('equal') 
    plt.savefig(f'./plots_{name}/taxonomy_plot_{name}.png', dpi=500, format='png')
    plt.clf()

 
def species_pie(df, name):
    print(f'SPECIES PIE FOR {name}')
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
    counts1 = df['Species'].value_counts()
    n= (len(df['Species'])*1.25)/100
    rare_species = counts1[counts1 < n].index.tolist()
    df.loc[df['Species'].isin(rare_species), 'Species'] = 'Others'
    counts = df['Species'].value_counts()
    fig, ax = plt.subplots()
    if name=='train': colors=["#4582e3bd", "#54d171d1", "#eb5358d4", "#9d85ead1", "#f2d776d3", "#58caedd1",  "#d34fe4b0", "#1a8433d1","#f3ac31d1" ]
    else: colors=["#4582e3bd", "#54d171d1", "#eb5358d4","#f2d776d3", "#9d85ead1", "#58caedd1", "#d34fe4b0", "#1a8433d1", "#f3ac31d1"]
    pie = ax.pie(counts, labels=counts.index, autopct="%1.1f%%", counterclock=False, startangle=0, colors=colors)
    plt.title(f'Species Distribution ({name} Set)')
    plt.axis('equal') 
    plt.savefig(f'./plots_{name}/species_plot_{name}.png', dpi=500, format='png', bbox_inches ='tight')
    plt.clf()



def lenght_distribution_violin(df, name):
    print(f'lenght distribution plot FOR {name}')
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
#Protein lengths (positive vs negative) plot training set
    columns=['NP','Length']
    df[columns] = df[columns].apply(pd.to_numeric, errors='coerce')
    df = df.dropna(subset=columns).copy()
    df[columns] = df[columns].astype(int)
    df=df[df.Length < 3000]
    vp=sns.violinplot(data=df, x='NP', y='Length', palette=['#fa7f7f', '#9fc5e8'])
    vp.set_ylim(-1000, 4000)
    vp.legend(title="Legend",
            handles=[
                Patch(facecolor='#fa7f7f', label='Negative'),
                Patch(facecolor='#9fc5e8', label='Positive')
                ],
            loc="upper right",
            frameon=True
        )
    plt.title(f'Distibution of protein Length (Positive vs Negative {name} Set)')
    plt.xlabel('Class')
    plt.ylabel('Sequence Length')
    plt.tight_layout()
    plt.savefig(f'./plots_{name}/pt_lenght_plot_{name}.png', dpi=500, format='png', bbox_inches ='tight')
    plt.clf()


def sp_lenght_hist(df, name, color):
    print(f'sp lenght histogram FOR {name}')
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
    columns=['NP','SP']
    df[columns] = df[columns].apply(pd.to_numeric, errors='coerce')
    df = df.dropna(subset=columns).copy()
    df[columns] = df[columns].astype(int)
    filtered = df[df['NP'] == 1].sort_values(by='SP')

    #filtered = filtered.dropna(subset=['SP'])
    #valori_numerici = filtered['SP'].astype(float).values
    ax = sns.histplot(data=filtered, x='SP', bins=30, kde=True, color=color)
    mediana_sp = filtered['SP'].median()
    plt.axvline(x=mediana_sp, color='#fa7f7f', linestyle='--', linewidth=2, label=f'Mediana: {mediana_sp:.2f}')
    plt.legend()
    plt.title(f'Distribution of SP ({name} Set)')
    plt.xlabel('Sequence Length')
    plt.ylabel('Frequency')
    plt.tight_layout()
    ax.xaxis.set_major_locator(ticker.MaxNLocator(10))
    plt.savefig(f'./plots_{name}/distribution_sp_{name}.png', dpi=500, format='png')
    plt.clf()



def aa_composition(df, nam, color, background={'A': 8.25  , 'G': 7.07,'V': 6.85, 'L': 9.64 , 'I': 5.90 , 'P': 4.75 , 'M': 2.41 , #apolar
            'Q': 3.93 ,'S': 6.66, 'T': 5.36, 'N': 4.06, 'C': 1.38, 'H': 2.27, #polar
             'E': 6.71, 'K': 5.79 , 'D': 5.46, 'R': 5.52 , #charged
             'F': 3.86, 'Y' :2.92,'W': 1.10  }, #aromatic, 
             ):
    print(f'aa BARPLOT FOR {nam}')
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

    dataset={'A': 0  , 'G':0,'V': 0, 'L': 0 , 'I': 0 , 'P': 0 , 'M': 0 , #apolar
            'Q': 0 ,'S': 0, 'T': 0, 'N': 0, 'C': 0, 'H': 0, #polar
             'E': 0, 'K': 0 , 'D': 0, 'R': 0 , #charged
             'F': 0, 'Y' :0,'W': 0  } #aromatic
    
    df = df[df['NP'] == 1]
    unknown=[] #lettere non associate agli amminoacidi convenzionali/ad amminoacidi (U and X)    
    total=0
    for name in df['Ids'].to_list():
        CS = int(df.loc[df['Ids'] == name, 'SP'].item())
        seq = str(df.loc[df['Ids'] == name, 'Sequence'].item())
        seq=seq[:CS]
        for aa in seq: #iterate on the cutted sequence, count the aa singularly and totally
            total+=1
            if aa in list(dataset.keys()):
                dataset[aa]+=1       
            else: 
                unknown.append(aa)
                continue

    for aa in list(dataset.keys()):
        dataset[aa]=dataset[aa]*100/total


    aminodf = pd.DataFrame([background, dataset])

    plot_df = (aminodf.T.rename_axis("dataset").reset_index().melt(id_vars="dataset", var_name="group", value_name="value"))
    fig, ax = plt.subplots(figsize=(16, 6))
    sns.barplot(data=plot_df,x="dataset",y="value",hue="group",dodge=True, palette=[ "#ed5885d1", color])
    ax.legend(title="Legend",
        handles=[
            Patch(facecolor="#ed5885d1", label='Background'),
            Patch(facecolor=color, label=f'{nam} Dataset')
            ],
        loc="upper right",
        frameon=True
    )
    plt.xlabel("AminoAcids")
    plt.ylabel("Percentage")
    plt.title(f"Comparative AminoAcids Analysis for {nam} set- SwissProt Background")
    plt.tight_layout()
    plt.savefig(f'./plots_{nam}/barplot_{nam}.png', dpi=500, format='png')
    plt.clf()



def get_cleavage_sites(df, name):
    print(f'cleavege site  FOR {name}')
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
    df = df[df["NP"] == 1]
    df = df.reset_index(drop=True)
    with  open(f'./plots_{name}/SP_region_{name}.txt', 'w') as output:
        for name in df['Ids'].to_list():
            CS = int(df.loc[df['Ids'] == name, 'SP'].item())
            seq = str(df.loc[df['Ids'] == name, 'Sequence'].item())
            output.write(seq[CS-13:CS]+'|'+seq[CS:CS+2]+'\n')


if __name__=='__main__':
    train_file = argv[1]
    benchmark_file = argv[2]
    df_train=pd.read_csv(train_file, sep='\t', header=0)
    df_bench=pd.read_csv(benchmark_file, sep='\t', header=0)

    #df_train = clean_dataset(df_train)
    #df_bench = clean_dataset(df_bench) 

    ''' 
    df_train["Length"] = pd.to_numeric(df_train["Length"], errors="coerce")
    df_train= df_train.dropna(subset=['Length'])
    df_train["Length"] = df_train["Length"].astype(int)
    df_bench["Length"] = pd.to_numeric(df_bench["Length"], errors="coerce")
    df_bench= df_bench.dropna(subset=['Length'])
    df_bench["Length"] = df_bench["Length"].astype(int)

    df_train=df_train[df_train.Length < 3000]
    df_bench=df_bench[df_bench.Length < 3000]'''

    #plots
    #spicies
    species_pie(df_train, 'train')
    species_pie(df_bench, 'bench')
    #taxonomy
    taxonomy_pie(df_bench, 'bench')
    taxonomy_pie(df_train, 'train')
    #sp lenght histogram
    sp_lenght_hist(df_train, 'train', '#54d171d1')
    sp_lenght_hist(df_bench, 'bench', "#4582e3bd")
    #pt lenght violin

    lenght_distribution_violin(df_bench, 'bench')
    lenght_distribution_violin(df_train, 'train')

    #aa composition
    aa_composition(df_train, 'train', color= "#54d171d1")
    aa_composition(df_bench, 'bench', color= "#4582e3bd")
    #logo fasta
    get_cleavage_sites(df_train, 'train')
    get_cleavage_sites(df_bench, 'bench')