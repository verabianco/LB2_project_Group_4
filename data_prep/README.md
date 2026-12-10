### Redundancy Reduction and Dataset Partitioning
To implement any computational method, the dataset must be cleaned from redundancy, and correctly partitioned. The file *data_managment.sh* collects bash commands and exploits *data_preparation.py* and *tsv_seqs.py* to correctltly perform redundancy reduction and dataset partitioning.

1. **Clustering (MMseqs2):** Positive and negative sets are clustered independently using connected-component clustering:
   - Sequence identity threshold: 30%
   - Sequence coverage threshold: 40% (coverage mode: both sequences)
   - Selection of one representative sequence per cluster
2. **Representative Mapping:** Rebuilt tabular datasets containing exclusively the representative sequences (*data_preparation.py*).
3. **Train / Benchmark Split:** A stratified random split allocated 80% of positive and negative representatives to the training set and 20% to the independent benchmark set.
4. **5-Fold Cross-Validation:** The 80% training set was split into 5 stratified subsets (folds), preserving the positive/negative ratio and recording the fold assignment for each sequence.
5. **Table finalization:** For each subset a new column containing protein sequences is added, in order to facilitate next pipline steps.

#### Directory Structure 
```text
LB2_project_Group_4/
├── data_prep/
│   ├── data_managment.sh
│   ├── data_preparation.py
│   ├── tsv_seq.py
│   ├── cv_fold/
│   │      ├──CV_1.tsv
│   │      ├──CV_2.tsv
│   │      ├──CV_3.tsv
│   │      ├──CV_4.tsv
│   │      └──CV_5.tsv
│   ├── output_mmseq/
│   │      ├──negative_cluster_all_seqs.fasta
│   │      ├──negative_cluster_cluster.tsv
│   │      ├──negative_cluster_rep_seqs.fasta
│   │      ├──positive_cluster_all_seqs.fasta
│   │      ├──positive_cluster_cluster.tsv
│   │      └──positive_cluster_rep_seqs.fasta
│   ├── rep_output/
│   │      ├──rep_negative.tsv
│   │      └──rep_positive.tsv
│   └── sets/
│          ├──benchmark.tsv
│          ├──train.tsv
│          ├──train_neg.tsv
│          └──train_pos.tsv
```
