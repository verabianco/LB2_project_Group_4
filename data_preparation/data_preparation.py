import sys
print("input 1 - rep_fasta\ninput 2 - original tsv\ninput 3 - output tsv ")
rep_fasta = sys.argv[1]
tsv = sys.argv[2]
out_tsv = sys.argv[3]

#file input is the fasta file with the the representative seqs


def Filter(rep_fasta, tsv, out_tsv):

    with open(rep_fasta, "r") as infile_fasta, open(tsv, "r") as inp_tsv, open(out_tsv, "w") as outfile:
        rep_ids = []
        for line in infile_fasta:
            line = line.strip()
            if line.startswith(">"):
                id_a = line.lstrip(">")
                rep_ids.append(id_a)

        len_ids = len(rep_ids)

        for line in inp_tsv:
            l = line.split("\t")
            id_b = l[0]
            if id_b in rep_ids:
                outfile.write(line)

        return len_ids

Filter(rep_fasta, tsv, out_tsv)

    





