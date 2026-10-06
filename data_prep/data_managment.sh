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
BENCH_POS=$((RIGHE_POS-TRAIN_POS))

RIGHE_NEG=$(wc -l < ./rep_output/rep_negative.tsv)
TRAIN_NEG=$((RIGHE_NEG*80/100))
BENCH_NEG=$((RIGHE_NEG-TRAIN_NEG))

head -n $TRAIN_POS ./rep_output/rep_positive.tsv > ./sets/train_pos.tsv
tail -n $BENCH_POS ./rep_output/rep_positive.tsv > ./sets/benchmark.tsv

head -n $TRAIN_NEG ./rep_output/rep_negative.tsv > ./sets/train_neg.tsv
tail -n $BENCH_NEG ./rep_output/rep_negative.tsv >> ./sets/benchmark.tsv

#3


split -n 5 ./sets/train_pos.tsv pos_fold_
split -n 5 ./sets/train_neg.tsv neg_fold_

awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_1"; print}' pos_fold_aa > pos_fold_aa_labeled.tsv
awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_1"; print}' neg_fold_aa > neg_fold_aa_labeled.tsv

awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_2"; print}' pos_fold_ab > pos_fold_ab_labeled.tsv
awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_2"; print}' neg_fold_ab > neg_fold_ab_labeled.tsv

awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_3"; print}' pos_fold_ac > pos_fold_ac_labeled.tsv
awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_3"; print}' neg_fold_ac > neg_fold_ac_labeled.tsv

awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_4"; print}' pos_fold_ad > pos_fold_ad_labeled.tsv
awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_4"; print}' neg_fold_ad > neg_fold_ad_labeled.tsv

awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_5"; print}' pos_fold_ae > pos_fold_ae_labeled.tsv
awk 'BEGIN{OFS="\t"} {$0=$0 OFS "fold_5"; print}' neg_fold_ae > neg_fold_ae_labeled.tsv

cat pos_fold_aa_labeled.tsv neg_fold_aa_labeled.tsv > ./cv_fold/cv_fold_1.tsv
cat pos_fold_ab_labeled.tsv neg_fold_ab_labeled.tsv > ./cv_fold/cv_fold_2.tsv
cat pos_fold_ac_labeled.tsv neg_fold_ac_labeled.tsv > ./cv_fold/cv_fold_3.tsv
cat pos_fold_ad_labeled.tsv neg_fold_ad_labeled.tsv > ./cv_fold/cv_fold_4.tsv
cat pos_fold_ae_labeled.tsv neg_fold_ae_labeled.tsv > ./cv_fold/cv_fold_5.tsv

cat ./cv_fold/cv_fold_1.tsv ./cv_fold/cv_fold_2.tsv ./cv_fold/cv_fold_3.tsv ./cv_fold/cv_fold_4.tsv ./cv_fold/cv_fold_5.tsv > ./sets/train.tsv

rm pos_fold_* neg_fold_*

python3 tsv_seqs.py ./cv_fold/cv_fold_1.tsv ./output_mmseq/positive_cluster_rep_seq.fasta ./output_mmseq/negative_cluster_rep_seq.fasta  1
python3 tsv_seqs.py ./cv_fold/cv_fold_2.tsv ./output_mmseq/positive_cluster_rep_seq.fasta ./output_mmseq/negative_cluster_rep_seq.fasta 2
python3 tsv_seqs.py ./cv_fold/cv_fold_3.tsv ./output_mmseq/positive_cluster_rep_seq.fasta ./output_mmseq/negative_cluster_rep_seq.fasta 3
python3 tsv_seqs.py ./cv_fold/cv_fold_4.tsv ./output_mmseq/positive_cluster_rep_seq.fasta ./output_mmseq/negative_cluster_rep_seq.fasta 4
python3 tsv_seqs.py ./cv_fold/cv_fold_5.tsv ./output_mmseq/positive_cluster_rep_seq.fasta ./output_mmseq/negative_cluster_rep_seq.fasta 5

rm ./cv_fold/cv_*
