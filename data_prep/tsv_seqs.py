#!/home/um43/python3

'''
This python script adds a column with the sequences to the TSV file.

The function reads positive and negative FASTA files to obtain IDs and strings 
of the sequences, matches them to the IDs in the TSV file and populates a 'Sequence' column
 in the file, outputting the uptated version.

Usage: python tsv_seqs.py <file> <fasta> <fasta_neg> <number>

Arguments:

file: path to original TSV
fasta: path to positive FASTA file
fasta_neg: path to negative FASTA file
number: CV fold number

'''

import sys
from sys import argv
import pandas as pd

file=argv[1]
fasta=argv[2]
fasta_neg=argv[3]
number=argv[4]


def sequenze(cv_fold, fasta, fasta_neg, n):
    rep_ids=[]
    rep_seq=[]
    with open(fasta, 'r') as fasta, open(fasta_neg, 'r') as fasta_neg:
        for line in fasta:
            l1 = line.strip()
            if l1.startswith(">"):
                id1 = l1.lstrip(">")
                rep_ids.append(id1)
            elif not l1.startswith(">"):
                rep_seq.append(l1)
        for line in fasta_neg:
                    l1 = line.strip()
                    if l1.startswith(">"):
                        id1 = l1.lstrip(">")
                        rep_ids.append(id1)
                    elif not l1.startswith(">"):
                        rep_seq.append(l1)


    cv=pd.read_csv(cv_fold, sep='\t', header=None, names=['Ids', 'Species', 'Taxonomy', 'Length', 'SP', 'NP', 'Fold', 'Sequence'] )

    for ID in list(cv.Ids):
        for x in range(len(rep_ids)):
            if ID==rep_ids[x]:
                cv.loc[cv["Ids"] == ID, 'Sequence'] = rep_seq[x]

    cv.to_csv('./cv_fold/CV_'+str(n)+".tsv", sep="\t", index=False)

sequenze(file, fasta, fasta_neg, number)




