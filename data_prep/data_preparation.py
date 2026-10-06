import sys
print("input 1 - rep_fasta\ninput 2 - original tsv\ninput 3 - output tsv ")
rep_fasta = sys.argv[1]
tsv = sys.argv[2]
out_tsv = sys.argv[3]

#file input is the fasta file with the the representative seqs


def Filter(rep_fasta, tsv, out_tsv):

    with open(rep_fasta, "r") as infile_fasta, open(tsv, "r") as inp_tsv, open(out_tsv, "w") as outfile:
        rep_ids = []
        scartati=0
        aggiunti=0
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

