
#!/bin/bash

# Isolate the False Negative IDs from the von Heijne model predictions
# This command skips the header and extracts the IDs from the 4th column
awk 'NR > 1 && $4 != "" {print $4}' cm_names.tsv > fn_ids_VH.tsv

# Extract the cleavage site sequence for each corresponding False Negative ID
# The output is a fasta file that contains the the ids and the cleavage site for every fn 
awk -F'\t' 'NR==FNR {ids[$1]; next} $1 in ids {inizio = $5 - 12; frammento = substr($8, inizio, 15); print ">"$1"\n"frammento}' fn_ids_VH.tsv benchmark.tsv > fn_sites_VH.fasta

rm fn_ids_VH.tsv


