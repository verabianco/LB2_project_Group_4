import sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
train_file = argv[1]
df=pd.read_csv(train_file, sep='\t', header=None, name=['Ids', 'Species', 'Taxonomy', 'Lenght', 'SP', 'NP', 'Fold'] )
pos_fasta = argv[2]
neg_fasta= argv[3]
#taxonomy pie chart
print(df.head())

