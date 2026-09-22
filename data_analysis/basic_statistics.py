from sys import argv

train_file = argv[1]
benchmark_file = argv[2]

# funzione che calcola il numero di sequenze nel training set e nel benchmark set
def count_seq(train_file, benchmark_file):
    count_train = 0
    with open(train_file, "r") as f_train:
        for line in f_train:
            count_train += 1

    count_bm = 0
    with open(benchmark_file, "r") as f_benchmark:
        for line in f_benchmark:
            count_bm += 1

    return f"number of sequence in train.tsv: {count_train}\nnumber of sequence in benchmark.tsv: {count_bm}"

#print(count_seq(train_file, benchmark_file))


