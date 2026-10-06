# Signal Peptide Prediction Pipeline (LB2 Project - Group 4)

This repository contains the end-to-end bioinformatics and machine learning pipeline for the identification, analysis, and prediction of eukaryotic Signal Peptides (SPs). The project encompasses data retrieval, redundancy reduction, statistical analysis, feature extraction, classification models (von Heijne's method and SVM), cross-validation, and benchmarking.

---

## Project workflow

The project is structured according to the following workflow:

* Task 1: Data Retrieval from UniProtKB
* Task 2: Dataset Preprocessing, Clustering and Cross-Validation Splits
* Task 3: Dataset Statistics Analysis and Visualization
* Task 4: Feature Extraction for Classification
* Task 5: Model Implementation (von Heijne's Algorithm and SVM Classifier)
* Task 6: Cross-Validation and Blind Test Set Evaluation
* Task 7: Results Discussion and Reporting
* Task 8: (Optional) Extension with Additional Predictive Methods
* Task 9: Final Scientific Manuscript Preparation

---

## Detailed Pipeline

### Data Retrieval (UniProtKB)
Positive and negative eukaryotic protein datasets were retrieved from UniProtKB using defined query parameters:

* **General Criteria (Both Datasets):** Reviewed entries (Swiss-Prot), documented protein evidence, eukaryotic organisms only, no sequence fragments, and defined sequence length.
* **Positive Dataset (Signal Peptide):** Experimentally confirmed signal peptide evidence, known cleavage site, and SP length strictly greater than 13 amino acids.
* **Negative Dataset (Non-SP):** No signal peptide annotation (any evidence level) and experimental evidence confirming localization to non-secretory cellular compartments.

A dedicated sanity-check script verifies that all downloaded records strictly adhere to these criteria.

### Redundancy Reduction and Dataset Partitioning
To eliminate homology bias and prepare data for supervised learning:

+ **Clustering (MMseqs2):** Positive and negative sets were clustered independently using connected-component clustering:
   - Sequence identity threshold: 30%
   - Sequence coverage threshold: 40% (coverage mode: both sequences)
   - Selection of one representative sequence per cluster
+ **Representative Mapping:** Rebuilt non-redundant tabular datasets containing exclusively representative sequences.
+ **Train / Benchmark Split:** A stratified random split allocated 80% of positive and negative representatives to the training set and 20% to the independent benchmark set.
+ **5-Fold Cross-Validation:** The 80% training set was split into 5 stratified subsets (folds), preserving the positive/negative ratio and recording the fold assignment for each sequence.

### Dataset Statistics and Visualization
Statistical analyses performed on the training and benchmark sets to evaluate and compare their overall composition.

Plots generated using the Seaborn library for dataset characterization and visualization (benchmark and training sets):   
- Signal peptide (SP) length distribution   
- Protein length distribution (positive vs. negative)   
- Comparative amino acid composition of SPs vs. background   
- Taxonomic classification (kingdom and species level)   
- Sequence logos of SP cleavage sites (generated using weblogo.berkeley.edu)  
---

## Data Files Legend

### Data Collection (`data_collection/`)

| Folder | File Name | Entries / Dim | Description |
| :--- | :--- | :--- | :--- |
| `data_collection/` | `README.md` | — | Folder-specific documentation and detailed file logic |
| `data_collection/negative/` | `negative.py` | — | Python script for sanity check and negative dataset filtering |
| `data_collection/negative/` | `output_negative.fasta` | 20975 seqs | FASTA file containing negative protein sequences |
| `data_collection/negative/` | `output_negative.tsv` | 20975 lines | Raw tabular dataset of negative entries from UniProtKB |
| `data_collection/negative/` | `output_negative_labeled.tsv`| 20975 lines | Filtered and validated negative dataset with labels |
| `data_collection/positive/` | `positive.py` | — | Python script for sanity check and positive dataset filtering |
| `data_collection/positive/` | `output_positive.fasta` | 2961 seqs | FASTA file containing positive protein sequences |
| `data_collection/positive/` | `output_positive.tsv` | 2961 lines | Raw tabular dataset of positive entries from UniProtKB |
| `data_collection/positive/` | `output_positive_labeled.tsv`| 2961 lines | Filtered and validated positive dataset with labels |

### Data preparation (`data_preparation/`)

| Folder | File Name | Entries / Dim | Description |
| :--- | :--- | :--- | :--- |
| `data_preparation/` | `README.md` | — | Folder-specific documentation and detailed file logic |
| `data_preparation/` | `data_managment.sh` | — | Bash script running MMseqs2 clustering, executing the 80/20 train/benchmark split, and partitioning into 5 CV folds |
| `data_preparation/` | `data_preparation.py` | — | Python script to filter original TSVs by matching representative sequence IDs from the MMseqs2 FASTA output |
| `data_preparation/output_mmseq/` | `negative_cluster_all_seqs.fasta` | 20975  | Clustered negative sequences in FASTA format |
|`data_preparation/output_mmseq/` | `negative_cluster_cluster.tsv` | 20975  | MMseqs2 cluster membership mapping (representative ID to member ID) for negative data |
| `data_preparation/output_mmseq/` | `negative_cluster_rep_seq.fasta` | 9082 | Non-redundant representative negative sequences selected by MMseqs2 |
| `data_preparation/output_mmseq/` | `positive_cluster_all_seqs.fasta` | 2961 | Clustered positive sequences in FASTA format |
| `data_preparation/output_mmseq/` | `positive_cluster_cluster.tsv` | 2961 | MMseqs2 cluster membership mapping (representative ID to member ID) for positive data |
| `data_preparation/output_mmseq/` | `positive_cluster_rep_seq.fasta` | 1104 | Non-redundant representative positive sequences selected by MMseqs2 |
| `data_preparation/rep_output/` | `rep_negative.tsv` | 9082 | Tabular dataset containing full annotations for negative representative proteins |
| `data_preparation/rep_output/` | `rep_positive.tsv` | 1104 | Tabular dataset containing full annotations for positive representative proteins |
| `data_preparation/sets/` | `benchmark.tsv` | 2036 | Independent benchmarking test set (20% random stratified sample) |
| `data_preparation/sets/` | `train.tsv` | 8148 | Full training set (80% random stratified sample) |
| `data_preparation/sets/` | `train_pos.tsv` | 883 | Positive entries subset of the training set |
| `data_preparation/sets/` | `train_neg.tsv` | 7265 | Negative entries subset of the training set |
| `data_preparation/cv_fold/` | `cv_fold_1.tsv` | 1633 | Cross-validation fold 1 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `cv_fold_2.tsv` | 1648 | Cross-validation fold 2 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `cv_fold_3.tsv` | 1618 | Cross-validation fold 3 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `cv_fold_4.tsv` | 1625 | Cross-validation fold 4 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `cv_fold_5.tsv` | 1624 | Cross-validation fold 5 (stratified positive/negative balance) |

## Dataset Statistics Analysis and Visualization (./data_analysis/)
Datas of training and benchmaek sets are analysed and plotted. No significant differences between the composition of the two datasets are and should be observed.

### Taxonomy composition

<img width="851" height="355" alt="image" src="https://github.com/user-attachments/assets/448ab751-e9a6-4d3b-ba89-bb82666863ea" />

### Model Training (von Heijne's Method) (`model_training/`)

| Folder | File Name | Entries / Dim | Description |
| :--- | :--- | :--- | :--- |
| `model_training/` | `README.md` | — | Folder-specific documentation and detailed file logic |
| `model_training/results_cv0/` | `heat_map_0.png` | — | Heatmap visualization of the PSWM for CV fold 0 |
| `model_training/results_cv0/` | `results0.txt` | — | Text file containing the model matrix, optimal threshold, and F1 score for CV fold 0 |
| `model_training/results_cv0/` | `roc_curve_0.png` | — | ROC curve plot and AUC score for CV fold 0 |
| `model_training/results_cv1/` | `heat_map_1.png` | — | Heatmap visualization of the PSWM for CV fold 1 |
| `model_training/results_cv1/` | `results1.txt` | — | Text file containing the model matrix, optimal threshold, and F1 score for CV fold 1 |
| `model_training/results_cv1/` | `roc_curve_1.png` | — | ROC curve plot and AUC score for CV fold 1 |
| `model_training/results_cv2/` | `heat_map_2.png` | — | Heatmap visualization of the PSWM for CV fold 2 |
| `model_training/results_cv2/` | `results2.txt` | — | Text file containing the model matrix, optimal threshold, and F1 score for CV fold 2 |
| `model_training/results_cv2/` | `roc_curve_2.png` | — | ROC curve plot and AUC score for CV fold 2 |
| `model_training/results_cv3/` | `heat_map_3.png` | — | Heatmap visualization of the PSWM for CV fold 3 |
| `model_training/results_cv3/` | `results3.txt` | — | Text file containing the model matrix, optimal threshold, and F1 score for CV fold 3 |
| `model_training/results_cv3/` | `roc_curve_3.png` | — | ROC curve plot and AUC score for CV fold 3 |
| `model_training/results_cv4/` | `heat_map_4.png` | — | Heatmap visualization of the PSWM for CV fold 4 |
| `model_training/results_cv4/` | `results4.txt` | — | Text file containing the model matrix, optimal threshold, and F1 score for CV fold 4 |
| `model_training/results_cv4/` | `roc_curve_4.png` | — | ROC curve plot and AUC score for CV fold 4 |
| `model_training/` | `model_training.py` | — | Python script for the PSWM training, sliding window, and 5-fold cross-validation |
| `model_training/` | `results.txt` | — | Text file containing the definitive classification threshold and final standard error (SE) |






### Model Training (von Heijne's Method)
* **Extracting the Cleavage Motif**: For all positive sequences in the training folds, a precise 15-residue context window around the cleavage site was isolated. This extraction was implemented via a dedicated function containing an iterative loop to span from position -13 (downstream in the hydrophobic region) up to +2 (upstream in the mature protein).
* **Building the Weight Matrix (PSWM)**: The position-specific counts for each amino acid within this motif were computed programmatically. To handle unseen residues and avoid log(0) calculations, a pseudocount of 1 was applied. Through nested iteration, these counts were then transformed into a log-odds matrix by comparing them against the empirical SwissProt background composition.
* **Sequence Scanning (Sliding Window)**: To score new validation sequences, their first 90 N-terminal residues were extracted. An iterative sliding-window algorithm was then applied to scan this region using the 15-residue PSWM, assigning the protein the maximum positional log-odds score detected.
* **Cross-Validation & Threshold Optimization**: A rigorous 5-fold cross-validation procedure was executed using a main automation loop. Crucially, to avoid data leakage, the classification threshold (θ) was never chosen on the test set. Instead, within each iteration, the Precision-Recall curve was plotted on the validation set, dynamically selecting the specific threshold that maximized the F1-score.

* **Performance Tracking & Final Metrics**: Finally, the model's performance on the unseen test folds was evaluated using standard metrics and ROC curves. The definitive classification threshold was calculated as the average of the optimal thresholds from all five runs, properly accompanied by its standard error (± SE).
