#!/bin/bash

# Comando bash per isolare solo gli ids dei falsi negativi nel file cm_names.tsv e li mette nel file fn_ids_VH.tsv
awk 'NR > 1 && $4 != "" {print $4}' cm_names.tsv > fn_ids_VH.tsv

# Comando per estrarre il cleavage site da ogni sequenza che ha un id corrispondente ad un falso negativo 
# Le sequenze le ho prese dal file benchmark.tsv 
awk -F'\t' 'NR==FNR {ids[$1]; next} $1 in ids {inizio = $5 - 12; frammento = substr($8, inizio, 15); print ">"$1"\n"frammento}' fn_ids_VH.tsv benchmark.tsv > fn_sites_VH.fasta
# Il sequence logo l'ho fatto sulle sequenze dentro il file fn_sites_VH.fasta