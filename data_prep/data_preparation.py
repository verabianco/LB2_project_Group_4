#!/home/um43/python3

'''
This python script filters an input TSV file by sequence IDs obtained by a FASTA file (from output__mmseq) 
that contains only representative sequences.

Usage: 
python data_preparation.py <rep_fasta> <tsv> <out_tsv>

Arguments:
rep_fasta: path to FASTA file with the representative sequences
tsv: path to TSV file with the data to filter
out_tsv: path to output TSV file where the information relative tor epresentative sequences will be stored
 '''

import sys
print("input 1 - rep_fasta\ninput 2 - original tsv\ninput 3 - output tsv ")
rep_fasta = sys.argv[1]
tsv = sys.argv[2]
out_tsv = sys.argv[3]


def Filter(rep_fasta, tsv, out_tsv):

    with open(rep_fasta, "r") as infile_fasta, open(tsv, "r") as inp_tsv, open(out_tsv, "w") as outfile:
        rep_ids = [] #List of representative IDs, to filter the TSV with
        scartati=0  #Count of non relevant TSV line not added to the output file
        aggiunti=0 #Count of  relevant TSV line  added to the output file
        for line in infile_fasta:
            l1 = line.strip()
            
            if l1.startswith(">"):
                id1 = l1.lstrip(">")
                rep_ids.append(id1)
            

        for line in inp_tsv:
            l = line.split("\t")
            
            if l[0] in rep_ids:
                aggiunti+=1
                outfile.write(line)
            else:
                scartati+=1

    return (len(rep_ids), f'aggiunti: {aggiunti} ')

Filter(rep_fasta, tsv, out_tsv)

