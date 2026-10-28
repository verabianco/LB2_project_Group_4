import pandas as pd
from sys import argv

pos_rec_seq_fasta = argv[1]

amino_acids = ['A', 'V', 'L', 'I', 'M', 'F', 'P', 'G', 'W', 'Y',
               'S', 'T', 'N', 'Q', 'C', 'D', 'E', 'K', 'R', 'H']

def profile(seq, n=21):
    #prendi i primi 21 aa della sequenza
    first_part = seq[:n].upper()
    L = len(first_part)

    freqs = []
    #calcolo le frequenze di ogni aa nella prima parte della sequenza dividendo il conteggio dell'aa per la lunghezza tot della prima parte
    for aa in amino_acids:
        freq = first_part.count(aa) / L
        freqs.append(freq)
    
    return freq

sequences = []
id_list = []
current_seq = []

with open(pos_rec_seq_fasta, 'r') as file:
    for line in file:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            # se current_seq è diverso da None allora c'è dentro la sequenza precedente quindi la rendo una stringa e la salvo dentro sequences
            # #poi svuoto current_seq per ripartire
            if current_seq:
                sequences.append("".join(current_seq))
                current_seq = []
            id_list.append(line[1:])  # così salviamo il nome dell'id dentro una lista
        else:
            #quindi se invece la riga del file non inizia con > allora aggiungi la linea a current_seq 
            current_seq.append(line)

    #questo serve a salvare nella lista sequences anche l'ultima sequenza
    if current_seq:
        sequences.append("".join(current_seq))

matrix_rows = []
for seq in sequences:
    matrix_rows.append(profile(seq, n=21))

# creo un dataframe con gli aa nelle colonne e gli id nella righe e le frequenze nel "corpo" della tabella
df = pd.DataFrame(matrix_rows, columns=amino_acids, index=id_list)
print(df)
# df.to_csv("matrice_profili.csv")
