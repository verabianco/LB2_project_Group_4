import sys
from sys import argv
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

"""Confronto tra la distribuzione della lunghezza dell'SP di tutti i
Positivi del Benchmark Set vs TP e FN con metodo SVM"""

if len(sys.argv) != 3:
    print("Usage: python script.py <benchmark_file> <cm_svm_file>")
    sys.exit(1)

benchmark_file = argv[1]
cm_svm_file = argv[2]


# Carico file del benchmark
df_bench = pd.read_csv(benchmark_file, sep='\t', header = None, names=['Ids', 'Species', 'Taxonomy', 'Length', 'SP', 'NP', 'Fold','Sequence'])
df_bench['NP'] = df_bench['NP'].astype(int)
df_bench['SP'] = pd.to_numeric(df_bench['SP'], errors='coerce')

# Isolo tutti i positivi reali dal benchmark
positivi_reali = df_bench[df_bench['NP'] == 1].dropna(subset=['SP'])
print(f"Nel benchmark ci sono {len(positivi_reali)} positivi in totale.")

# Carico la Confusion Matrix con gli IDs
df_cm_svm = pd.read_csv(cm_svm_file, sep='\t', header = None)


# Estraggo gli fn e tp in una lista
fn_ids = df_cm_svm['fn'].dropna().tolist()
tp_ids = df_cm_svm['tp'].dropna().tolist()


# Isolo le lunghezze SP per i tre gruppi dal dataset benchmark (come prima)
lunghezze_tutti = positivi_reali['SP']

# Isolo i Veri Positivi
lunghezze_tp = positivi_reali[positivi_reali['Ids'].isin(tp_ids)]['SP']

# Isolo i Falsi Negativi
lunghezze_fn = positivi_reali[positivi_reali['Ids'].isin(fn_ids)]['SP']

# Controllo
print("\n--- Riassunto Dati SVH per Plot ---")
print(f"Totale Positivi nel benchmark: {len(lunghezze_tutti)}")
print(f"TP che hanno un valore SP: {len(lunghezze_tp)}")
print(f"FN che hanno un valore SP: {len(lunghezze_fn)}")


# Error Analysis in SVM

# Creazione plot KDE (https://seaborn.pydata.org/generated/seaborn.kdeplot.html)
plt.figure(figsize= (10, 6))


# Curva 1: Tutti i Positivi
sns.kdeplot(
    data=lunghezze_tutti,
    label="Tutti i Positivi (Benchmark)",
    fill=True,
    common_norm=False,
    color="blue",
    alpha=0.2,
    linewidth=2
)

# Curva 2: True Positives in SVM
sns.kdeplot(
    data=lunghezze_tp,
    label="True Positives (TP) in SVM",
    fill=True,
    common_norm=False,
    color="green",
    alpha=0.3,
    linewidth=2
)

# Curva 3: False Negatives in SVM
sns.kdeplot(
    data=lunghezze_fn,
    label="False Negatives (FN) in SVM",
    fill=True,
    common_norm=False,
    color="red",
    alpha=0.5,
    linewidth=2.5
)


plt.title('Distribuzione Lunghezza SP: Analisi degli Errori in SVM')
plt.xlabel('Lunghezza del Peptide Segnale (residui)')
plt.ylabel('Densità')
plt.xlim(10, 40)
plt.legend()
plt.tight_layout()


plt.savefig('./plots_bench/svm_error_analysis_sp_length_hist.pdf', dpi=500, format='pdf')
plt.show()


