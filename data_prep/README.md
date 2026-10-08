### Redundancy Reduction and Dataset Partitioning
To eliminate homology bias and prepare data for supervised learning:

+ **Clustering (MMseqs2):** Positive and negative sets were clustered independently using connected-component clustering:
   - Sequence identity threshold: 30%
   - Sequence coverage threshold: 40% (coverage mode: both sequences)
   - Selection of one representative sequence per cluster
+ **Representative Mapping:** Rebuilt non-redundant tabular datasets containing exclusively representative sequences.
+ **Train / Benchmark Split:** A stratified random split allocated 80% of positive and negative representatives to the training set and 20% to the independent benchmark set.
+ **5-Fold Cross-Validation:** The 80% training set was split into 5 stratified subsets (folds), preserving the positive/negative ratio and recording the fold assignment for each sequence.
