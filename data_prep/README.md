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

**Outputs:**
- *./cv_fold/CV_@.tsv*: 5 different folds for cross validation;
- *./sets/train.tsv*: full not-splitted training set;
- *./sets/benchmarck.tsv*: testing dataset
