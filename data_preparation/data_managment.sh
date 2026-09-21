#!/usr/bin/env bash

#1
##cluster with MMseq2 
#positive

mmseqs easy-cluster /home/um43/lab2/positive/output_positive.fasta /home/um43/lab2/data_prep/output_mmseq/positive_cluster /home/um43/lab2/data_prep/tmp --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1
#negative

mmseqs easy-cluster /home/um43/lab2/negative/output_negative.fasta /home/um43/lab2/data_prep/output_mmseq/negative_cluster /home/um43/lab2/data_prep/tmp --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1

##use get_rapresentatives.py to select the rapresentatives highlighted by MMseq2

#positive
python3 data_preparation.py /home/um43/lab2/data_prep/output_mmseq/positive_cluster_rep_seq.fasta /home/um43/lab2/positive/output_positive_labeled.tsv ./rep_output/rep_positive.tsv

#negative
python3 data_preparation.py /home/um43/lab2/data_prep/output_mmseq/negative_cluster_rep_seq.fasta /home/um43/lab2/negative/output_negative_labeled.tsv ./rep_output/rep_negative.tsv

#2
##randomizing and split 
sort -R ./rep_output/rep_negative.tsv -o ./rep_output/rep_negative.tsv
sort -R ./rep_output/rep_positive.tsv -o ./rep_output/rep_positive.tsv

RIGHE_POS=$(wc -l < ./rep_output/rep_positive.tsv)
TRAIN_POS=$((RIGHE_POS*80/100))
BENCH_POS=$((RIGHE_POS*20/100))

RIGHE_NEG=$(wc -l < ./rep_output/rep_negative.tsv)
TRAIN_NEG=$((RIGHE_NEG*80/100))
BENCH_NEG=$((RIGHE_NEG*20/100))

head -n $TRAIN_POS ./rep_output/rep_positive.tsv > train_pos.tsv
tail -n $BENCH_POS ./rep_output/rep_positive.tsv > ./sets/benchmark.tsv

head -n $TRAIN_NEG ./rep_output/rep_negative.tsv >> train_neg.tsv
tail -n $BENCH_NEG ./rep_output/rep_negative.tsv >> ./sets/benchmark.tsv

#3
split -n l/5 train_pos.tsv pos_fold_
split -n l/5 train_neg.tsv neg_fold_

cat train_pos.tsv train_neg.tsv > ./sets/train.tsv

cat pos_fold_aa neg_fold_aa > ./cv_fold/cv_fold_1.tsv
cat pos_fold_ab neg_fold_ab > ./cv_fold/cv_fold_2.tsv
cat pos_fold_ac neg_fold_ac > ./cv_fold/cv_fold_3.tsv
cat pos_fold_ad neg_fold_ad > ./cv_fold/cv_fold_4.tsv
cat pos_fold_ae neg_fold_ae > ./cv_fold/cv_fold_5.tsv

rm pos_fold_* neg_fold_*
rm train_pos.tsv train_neg.tsv
