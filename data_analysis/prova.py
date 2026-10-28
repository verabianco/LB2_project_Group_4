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
#pos_fasta = argv[3]
#neg_fasta= argv[4]
sns.set_theme()
sns.set_theme(
    context='talk',
    style='darkgrid',
    palette='Paired',
    font='sans-serif',
    font_scale=1,
    color_codes=True,
    rc={'axes.facecolor': '.9', 'grid.color':'.8'}
)

# Distribution of SP plot benchmark set
df_bench['NP'] = df_bench['NP'].astype(int)
dati_puliti = pd.to_numeric(df_bench[df_bench['NP'] == 1]['SP'], errors='coerce').dropna().astype(float)
plt.hist(dati_puliti, bins=30, color='lightblue', edgecolor='white')
mediana_sp = dati_puliti.median()
plt.axvline(x=mediana_sp, color='red', linestyle='--', linewidth=2, label=f'Mediana: {mediana_sp:.2f}')
plt.legend()
plt.title('Distribution of SP (Benchmark Set)')
plt.xlabel('Sequence Length')
plt.ylabel('Frequency')
plt.xticks(rotation=90)
plt.tight_layout()
plt.savefig('./plots_bench/distribution_sp_bench.pdf', dpi=500, format='pdf')
plt.show()
