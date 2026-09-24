import sys
from sys import argv
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker


train_file = argv[1]
benchmark_file=argv[2]
df_train=pd.read_csv(train_file, sep='\t', header=None, names=['Ids', 'Species', 'Taxonomy', 'Length', 'SP', 'NP', 'Fold'] )
df_bench=pd.read_csv(benchmark_file, sep='\t', header=None, names=['Ids', 'Species', 'Taxonomy', 'Length', 'SP', 'NP', 'Fold'] )
pos_fasta = argv[3]
neg_fasta= argv[4]
sns.set_theme()
sns.set_theme(
    context='talk',
    style='darkgrid',
    palette='Set2',
    font='sans-serif',
    font_scale=1,
    color_codes=True,
    rc={'axes.facecolor': '.9', 'grid.color':'.8'}
)
#region taxonomy plot
#taxonomy plot train
taxa= ['Metazoa', 'Fungi', 'Viridiplantae']
discard_taxa= ['Amoebozoa', 'Cryptophyceae', 'Discoba', 'Glaucocystophyceae', 'Haptista', 'Metamonada', 'Rhodophyta', 'Sar']
df_train.loc[df_train['Taxonomy'].isin(discard_taxa), 'Taxonomy'] = 'Others'
counts = df_train['Taxonomy'].value_counts()
plt.pie(counts, labels=counts.index, autopct=None, startangle=0)
plt.title('Taxonomy Distribution (Training Set)')
plt.axis('equal') 
plt.savefig('taxonomy_plot_train.pdf', dpi=500, format='pdf')
plt.clf()
 
#taxonomy plot bench
taxa= ['Metazoa', 'Fungi', 'Viridiplantae']
discard_taxa= ['Amoebozoa', 'Cryptophyceae', 'Discoba', 'Glaucocystophyceae', 'Haptista', 'Metamonada', 'Rhodophyta', 'Sar']
df_bench.loc[df_bench['Taxonomy'].isin(discard_taxa), 'Taxonomy'] = 'Others'
counts = df_bench['Taxonomy'].value_counts()
plt.pie(counts, labels=counts.index, autopct=None, startangle=0)
plt.title('Taxonomy Distribution (Benchmark Set) ')
plt.axis('equal') 
plt.savefig('taxonomy_plot_bench.pdf', dpi=500, format='pdf')
plt.clf()
#endregion
#region protein lenghts

#Protein lengths (positive vs negative) plot training set
sns.violinplot(data=df_train, x='NP', y='Length')
plt.title('Distibution of protein Length (Positive vs Negative Training Set)')
plt.xlabel('Class (0 = Negative, 1 = Positive)')
plt.ylabel('Sequence Length')
plt.savefig('pt_lenght_plot_train.pdf', dpi=500, format='pdf')
plt.clf()

#Protein lengths (positive vs negative) plot bench set
sns.violinplot(data=df_bench, x='NP', y='Length')
plt.title('Distibution of protein Length (Positive vs Negative) Benchmark Set')
plt.xlabel('Class (0 = Negative, 1 = Positive)')
plt.ylabel('Sequence Length')
plt.savefig('pt_lenght_plot_bench.pdf', dpi=500, format='pdf')
plt.clf()
#endregion

#region distribution sp
# Distribution of SP plot training set
df_train['NP'] = df_train['NP'].astype(int)
filtered = df_train[df_train['NP'] == 1].sort_values(by='SP')
ax = sns.histplot(data=filtered, x='SP', bins=30)
#sns.histplot(data=filtered, x='SP', bins=df_train['SP'].nunique())
plt.title('Distribution of SP (Training Set)')
plt.xlabel('Sequence Length')
plt.ylabel('Frequency')
plt.xticks(rotation=90)
plt.tight_layout()
ax.xaxis.set_major_locator(ticker.MaxNLocator(10))
plt.savefig('distribution_sp_train.pdf', dpi=500, format='pdf')
plt.clf()

# Distribution of SP plot benchmark set
df_bench['NP'] = df_bench['NP'].astype(int)
filtered = df_bench[df_bench['NP'] == 1].sort_values(by='SP')
ax = sns.histplot(data=filtered, x='SP', bins=30)
#sns.histplot(data=filtered, x='SP', bins=df_bench['SP'].nunique())
plt.title('Distribution of SP (Benchmark Set)')
plt.xlabel('Sequence Length')
plt.ylabel('Frequency')
plt.xticks(rotation=90)
plt.tight_layout()
ax.xaxis.set_major_locator(ticker.MaxNLocator(10))
plt.savefig('distribution_sp_bench.pdf', dpi=500, format='pdf')
plt.clf()
#end region

#region barplot
#comparative aminoacids with swiss-prot background

background={'A': 8.25  , 'G': 7.07,'V': 6.85, 'L': 9.64 , 'I': 5.90 , 'P': 4.75 , 'M': 2.41 , #apolar
            'Q': 3.93 ,'S': 6.66, 'T': 5.36, 'N': 4.06, 'C': 1.38, 'H': 2.27, #polar
             'E': 6.71, 'K': 5.79 , 'D': 5.46, 'R': 5.52 , #charged
             'F': 3.86, 'Y' :2.92,'W': 1.10  } #aromatic

dataset_train={'A': 0  , 'G':0,'V': 0, 'L': 0 , 'I': 0 , 'P': 0 , 'M': 0 , #apolar
            'Q': 0 ,'S': 0, 'T': 0, 'N': 0, 'C': 0, 'H': 0, #polar
             'E': 0, 'K': 0 , 'D': 0, 'R': 0 , #charged
             'F': 0, 'Y' :0,'W': 0  } #aromatic

dataset_bench={'A': 0  , 'G':0,'V': 0, 'L': 0 , 'I': 0 , 'P': 0 , 'M': 0 , #apolar
            'Q': 0 ,'S': 0, 'T': 0, 'N': 0, 'C': 0, 'H': 0, #polar
             'E': 0, 'K': 0 , 'D': 0, 'R': 0 , #charged
             'F': 0, 'Y' :0,'W': 0  } #aromaticss


unknown=[] #lettere non associate agli amminoacidi convenzionali
names=[]
seq=[]
total_train=0
total_bench=0
with open(pos_fasta, 'r') as pos, open(neg_fasta, 'r') as neg:
    for line in pos:
        l1 = line.strip()
        if l1.startswith(">"):
            names.append(l1[1:])
        if not l1.startswith(">"):
            seq.append(l1)

    for line in neg:
            l1 = line.strip()
            if l1.startswith(">"):
                names.append(l1[1:])
            if not l1.startswith(">"):
                seq.append(l1)

for name, seq in zip(names, seq):

    if name in list(df_train['Ids']):

        for aa in seq:
            total_train+=1
            if aa in list(dataset_train.keys()):
                dataset_train[aa]+=1
            else:
                unknown.append(aa)
                continue
    if name in list(df_bench['Ids']):
            for aa in seq:
                total_bench+=1
                if aa in list(dataset_bench.keys()):
                    dataset_bench[aa]+=1
                else:
                    unknown.append(aa)
                    continue


for aa in list(dataset_train.keys()):
    dataset_train[aa]=dataset_train[aa]*100/total_train

for aa in list(dataset_bench.keys()):
    dataset_bench[aa]=dataset_bench[aa]*100/total_bench


#training
aminodf = pd.DataFrame([background, dataset_train])

plot_df = (
    aminodf.T
      .rename_axis("dataset")
      .reset_index()
      .melt(
          id_vars="dataset",
          var_name="group",
          value_name="value"
      )
)

fig, ax = plt.subplots(figsize=(16, 6))

sns.barplot(
    data=plot_df,
    x="dataset",
    y="value",
    hue="group",
    dodge=True,
    errorbar=None,
    gap=0.15
)

ax.legend(
    title="Legend",
    labels=["Background", "Training Dataset"],
    loc="upper right",
    frameon=True
)

plt.xlabel("AminoAcids")
plt.ylabel("Percentage")
plt.title("Comparative AminoAcids Analysis for Training set- SwissProt Background")
plt.tight_layout()
plt.savefig('barplot_train.pdf', dpi=500, format='pdf')
plt.clf()

#bench
aminodf = pd.DataFrame([background, dataset_bench])

plot_df = (
    aminodf.T
      .rename_axis("dataset")
      .reset_index()
      .melt(
          id_vars="dataset",
          var_name="group",
          value_name="value"
      )
)

fig, ax = plt.subplots(figsize=(16, 6))

sns.barplot(
    data=plot_df,
    x="dataset",
    y="value",
    hue="group",
    dodge=True,
    errorbar=None,
    gap=0.15
)

ax.legend(
    title="Legend",
    labels=["Background", "Benchmarck Dataset"],
    loc="upper right",
    frameon=True
)

plt.xlabel("AminoAcids")
plt.ylabel("Percentage")
plt.title("Comparative AminoAcids Analysis for Benchmarck set- SwissProt Background")
plt.tight_layout()
plt.savefig('barplot_bench.pdf', dpi=500, format='pdf')
plt.clf()

#endregion

#region logo

#train
filtered_df_train = df_train[df_train["NP"] == 1]
filtered_df_train = filtered_df_train.reset_index(drop=True)
names=[]
sequences=[]
with open(pos_fasta, 'r') as pos, open('SP_region_train.txt', 'w') as output:
    for line in pos:
        l1 = line.strip()
        if l1.startswith(">"):
            names.append(l1[1:])
        elif not l1.startswith(">"):
            sequences.append(l1)

    for name in names:
        if name in list(filtered_df_train['Ids']):
            CS = int(filtered_df_train.loc[filtered_df_train['Ids'] == name, 'SP'].item())
            output.write(l1[CS-13:CS]+'|'+l1[CS:CS+2]+'\n')
        else: continue

#bench
filtered_df_bench = df_bench[df_bench["NP"] == 1]
filtered_df_bench = filtered_df_bench.reset_index(drop=True)
names=[]
sequences=[]
with open(pos_fasta, 'r') as pos, open('SP_region_bench.txt', 'w') as output:
    for line in pos:
        l1 = line.strip()
        if l1.startswith(">"):
            names.append(l1[1:])
        elif not l1.startswith(">"):
            sequences.append(l1)

    for name in names:
        if name in list(filtered_df_bench['Ids']):
            CS = int(filtered_df_bench.loc[filtered_df_bench['Ids'] == name, 'SP'].item())
            output.write(l1[CS-13:CS]+'|'+l1[CS:CS+2]+'\n')
        else: continue

#endregion


