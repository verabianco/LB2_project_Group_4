import sys
from sys import argv
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

"""Confronto tra la distribuzione della lunghezza dell'SP di tutti i
Positivi del Benchmark Set vs TP e FN con metodo VH"""

if len(sys.argv) != 3:
    print("Usage: python script.py <benchmark_file> <cm_svm_file>")
    sys.exit(1)

benchmark_file = argv[1]
cm_vh_file = argv[2]


# Carico file del benchmark
df_bench = pd.read_csv(benchmark_file, sep='\t', header = None, names=['Ids', 'Species', 'Taxonomy', 'Length', 'SP', 'NP', 'Fold','Sequence'])
df_bench['NP'] = df_bench['NP'].astype(int)
df_bench['SP'] = pd.to_numeric(df_bench['SP'], errors='coerce')


positivi_reali = df_bench[df_bench['NP'] == 1].dropna(subset=['SP'])
print(f"Nel benchmark ci sono {len(positivi_reali)} positivi in totale.")

df_cm_vh = pd.read_csv(cm_vh_file, sep='\t', header = None)

# Estraggo tp o fn
tp_ids_vh = df_cm_vh['tp'].dropna().tolist()
fn_ids_vh = df_cm_vh['fn'].dropna().tolist()

# Isolo le lunghezze SP per i tre gruppi dal dataset benchmark (come prima)
lunghezze_tutti_vh = positivi_reali['SP']

# Isolo i Veri Positivi
lunghezze_tp_vh = positivi_reali[positivi_reali['Ids'].isin(tp_ids_vh)]['SP']

# Isolo i Falsi Negativi
lunghezze_fn_vh = positivi_reali[positivi_reali['Ids'].isin(fn_ids_vh)]['SP']

# Controllo
print("\n--- Riassunto Dati VH per Plot ---")
print(f"Totale Positivi nel benchmark: {len(lunghezze_tutti_vh)}")
print(f"TP che hanno un valore SP: {len(lunghezze_tp_vh)}")
print(f"FN che hanno un valore SP: {len(lunghezze_fn_vh)}")



# Error Analysis in VH

# Creazione plot  KDE (https://seaborn.pydata.org/generated/seaborn.kdeplot.html)
plt.figure(figsize= (10, 6))

# Curva 1: Tutti i Positivi
sns.kdeplot(
    data=lunghezze_tutti_vh,
    label="Tutti i Positivi (Benchmark)",
    fill=True,
    common_norm=False,
    color="blue",
    alpha=0.2,
    linewidth=2
)

# Curva 2: True Positives in SVM
sns.kdeplot(
    data=lunghezze_tp_vh,
    label="True Positives (TP) in VH",
    fill=True,
    common_norm=False,
    color="green",
    alpha=0.3,
    linewidth=2
)

# Curva 3: False Negatives
sns.kdeplot(
    data=lunghezze_fn_vh,
    label="False Negatives (FN) in VH",
    fill=True,
    common_norm=False,
    color="red",
    alpha=0.5,
    linewidth=2.5
)

plt.title('Distribuzione Lunghezza SP: Analisi degli Errori in VH')
plt.xlabel('Lunghezza del Peptide Segnale (residui)')
plt.ylabel('Densità')
plt.xlim(10, 40)
plt.legend()
plt.tight_layout()

plt.savefig('./plots_bench/vh_error_analysis_sp_length_hist.pdf', dpi=500, format='pdf')
plt.show()
