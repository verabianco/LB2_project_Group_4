import sys
from sys import argv
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker


train_file = argv[1]
df=pd.read_csv(train_file, sep='\t', header=None, names=['Ids', 'Species', 'Taxonomy', 'Length', 'SP', 'NP', 'Fold'] )
pos_fasta = argv[2]
neg_fasta= argv[3]
print(df.head())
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
#taxonomy plot
taxa= ['Metazoa', 'Fungi', 'Viridiplantae']
discard_taxa= ['Amoebozoa', 'Cryptophyceae', 'Discoba', 'Glaucocystophyceae', 'Haptista', 'Metamonada', 'Rhodophyta', 'Sar']
df.loc[df['Taxonomy'].isin(discard_taxa), 'Taxonomy'] = 'Others'
counts = df['Taxonomy'].value_counts()
plt.pie(counts, labels=counts.index, autopct=None, startangle=0)
plt.title('Taxonomy Distribution')
plt.axis('equal') 
plt.savefig('taxonomy_plot.pdf', dpi=500, format='pdf')

plt.clf()

#Protein lengths (positive vs negative) plot
sns.violinplot(data=df, x='NP', y='Length')
plt.title('Distibution of protein Length (Positive vs Negative)')
plt.xlabel('Class (0 = Negative, 1 = Positive)')
plt.ylabel('Sequence Length')
plt.savefig('pt_lenght_plot.pdf', dpi=500, format='pdf')
plt.clf()

# Distribution of SP plot
df['NP'] = df['NP'].astype(int)
filtered = df[df['NP'] == 1].sort_values(by='SP')
ax = sns.histplot(data=filtered, x='SP', bins=30)
#sns.histplot(data=filtered, x='SP', bins=df['SP'].nunique())
plt.title('Distribution of SP')
plt.xlabel('Sequence Length')
plt.ylabel('Frequency')
plt.xticks(rotation=90)
plt.tight_layout()
ax.xaxis.set_major_locator(ticker.MaxNLocator(10))
plt.savefig('distribution_sp.pdf', dpi=500, format='pdf')
plt.show()
plt.clf()



#comparative aminoacids with swiss-prot background

background={'A': 8.25  , 'G': 7.07,'V': 6.85, 'L': 9.64 , 'I': 5.90 , 'P': 4.75 , 'M': 2.41 , #apolar
            'Q': 3.93 ,'S': 6.66, 'T': 5.36, 'N': 4.06, 'C': 1.38, 'H': 2.27, #polar
             'E': 6.71, 'K': 5.79 , 'D': 5.46, 'R': 5.52 , #charged
             'F': 3.86, 'Y' :2.92,'W': 1.10  } #aromatic

dataset={'A': 0  , 'G':0,'V': 0, 'L': 0 , 'I': 0 , 'P': 0 , 'M': 0 , #apolar
            'Q': 0 ,'S': 0, 'T': 0, 'N': 0, 'C': 0, 'H': 0, #polar
             'E': 0, 'K': 0 , 'D': 0, 'R': 0 , #charged
             'F': 0, 'Y' :0,'W': 0  } #aromatic

total=0
unknown=[] #lettere non associate agli amminoacidi convenzionali
with open(pos_fasta, 'r') as pos:
    for line in pos:
        l1 = line.strip()
        if not l1.startswith(">"):
            for aa in l1:
                total+=1
                if aa in list(dataset.keys()):
                    dataset[aa]+=1
                else:
                    unknown.append(aa)
                    continue

with open(neg_fasta, 'r') as neg:
    for line in neg:
            l1 = line.strip()
            if not l1.startswith(">"):
                for aa in l1:
                    total+=1
                    if aa in list(dataset.keys()):
                        dataset[aa]+=1
                    else:
                        unknown.append(aa)
                        continue



#print(total)

for aa in list(dataset.keys()):
    dataset[aa]=dataset[aa]*100/total
#print(dataset)

aminodf = pd.DataFrame([background, dataset])
#print(aminodf)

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

#h=sns.histplot(data=aminodf, )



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
    labels=["Background", "Dataset"],
    loc="upper right",
    frameon=True
)

plt.xlabel("AminoAcids")
plt.ylabel("Percentage")
plt.title("Comparative AminoAcids Analysis - SwissProt Background")
plt.tight_layout()
#plt.show()



#plt.show()
plt.savefig('barplot.pdf', dpi=500, format='pdf')
plt.clf()


#for sp logo

filtered_df = df[df["NP"] == 1]
filtered_df = filtered_df.reset_index(drop=True)
names=[]
sequences=[]
with open(pos_fasta, 'r') as pos, open('SP_region.txt', 'w') as output:
    for line in pos:
        l1 = line.strip()
        if l1.startswith(">"):
            names.append(l1[1:])
        elif not l1.startswith(">"):
            sequences.append(l1)

    for name in names:
        if name in list(filtered_df['Ids']):
            CS = int(filtered_df.loc[filtered_df['Ids'] == name, 'SP'].item())
            #print(CS)
            output.write(l1[CS-13:CS]+'|'+l1[CS:CS+2]+'\n')
        else: continue
