# Signal Peptide Prediction Pipeline (LB2 Project - Group 4)

This repository contains the end-to-end bioinformatics and machine learning pipeline for the identification, analysis, and prediction of eukaryotic Signal Peptides (SPs). The project encompasses data retrieval, redundancy reduction, statistical analysis, feature extraction, classification models (von Heijne's method and SVM), cross-validation, and benchmarking.

---

## Project workflow

The project is structured according to the following workflow:

* Task 1: Data Retrieval from UniProtKB
* Task 2: Dataset Preprocessing, Clustering and Cross-Validation Splits
* Task 3: Dataset Statistics Analysis and Visualization
* Task 4: Training and Testing of Von Heijne Method for SPs Identification
* Task 5: Training and Testing of Support Vector Machine (SVM) for SPs Identification
* Task 6: Training and Testing of DL method for SPs identification
* Task 7: Final Evaluations and Methods' Results Comparison
* Task 8: Final Scientific Manuscript Preparation

---
## Code Implementation

### 0. Setup
1. Enter in conda tools enviorment:
   
   ```
   source /opt/conda/bin/activate 
   conda activate tools
   ```
   
### 1. Data Retrieval from UniProtKB
1. Get in the correct directory; create the correct directories:
   ```
   cd ./data_collection
   mkdir positive negative
   ```
2. Run for positive and for negative:
   ```
   python3 ./positive/positive.py
   python3 ./negative/negative.py
   ```
3. Outputs:
   - *./positive/output_positive.fasta* and *./positive/output_positive_labeled.tsv*
   - *./negative/output_negative.fasta* and *./negative/output_negative_labeled.tsv*

### 2. Dataset Preprocessing, Clustering and Cross-Validation Splits
1. Get in the correct directory; create the correct directories:
   ```
   cd ./data_prep
   mkdir cv_fold output_mmseq rep_output sets
   ``` 
2. Run the .sh file:
   ```
   chmod +x ./data_managment.sh
   ./data_managment.sh
   ```
3. Relevant Outputs:
   - *./sets/train.tsv*; *./sets/benchmarck.tsv*
   - *./cv_fold/* -> contains 5 cv fold for cross validation analysis.

### 3. Dataset Statistics Analysis and Visualization
1. Get in the correct directory; create the correct directories:
   ```
   cd ./data_analysis
   mkdir plots_train plots_bench
   ```
2. Run plots.py file:
   ```
   python3 plots.py ../data_prep/sets/train.tsv ../data_prep/sets/benchmark.tsv
   ```
3. Notice:
   Logo image of cleavege site regions for both train and bench dataset are constructed with *https://weblogo.berkeley.edu/create.cgi* using as input
   *./plots_#/SP_#.txt*. Modified parameters: *Y-axis scale* set as 2; *Color scheme: Costume - {A: #DD75D5, L: #64D589, F: #f5c945, V: #BA1200, G: #006989}*

### 4. Training and Testing of Von Heijne Method for SPs Identification
1. Get in the correct directory; create the correct directories:
   ```
   cd ./VH
   mkdir output_testing output_training
   mkdir ./output_training/results_cv0 ./output_training/results_cv1 ./output_training/results_cv2 ./output_training/results_cv3 ./output_training/results_cv4
   ```
2. Run training process:
   ```
   python3 training_VH.py ../data_prep/cv_fold/CV_1.tsv ../data_prep/cv_fold/CV_2.tsv ../data_prep/cv_fold/CV_3.tsv ../data_prep/cv_fold/CV_4.tsv ../data_prep/cv_fold/CV_5.tsv
   ```
3. Relevant training output:
   - *./output_training/results.tsv* -> necessary for testing process
     
4. Run testing Process:
   ```
   python3 testing_VH.py ../data_prep/cv_fold/CV_1.tsv ../data_prep/cv_fold/CV_2.tsv ../data_prep/cv_fold/CV_3.tsv ../data_prep/cv_fold/CV_4.tsv ../data_prep/cv_fold/CV_5.tsv ../data_prep/sets/benchmark.tsv ./output_training/results.tsv
   ```
5. Relevat testing output:
   - *./output_testing/cm_VH.txt* Confusion Matrix informations for final evaluation;

### 5. Training and Testing of Support Vector Machine (SVM) for SPs Identification
1. Get in the correct directory; create the correct directories:
   ```
   cd ./SVM
   mkdir output_testing output_training input
   ```
   In the *./input/* directory must be contained the file *aaindex1.txt*, downloaded on the web page: https://www.genome.jp/ftp/db/community/aaindex/
   
3. Run training process:
   ```
   python3 training_SVM.py ../data_prep/cv_fold/CV_1.tsv ../data_prep/cv_fold/CV_2.tsv ../data_prep/cv_fold/CV_3.tsv ../data_prep/cv_fold/CV_4.tsv ../data_prep/cv_fold/CV_5.tsv ./input/aaindex.txt
   ```
4. Relevant training output:
   - *./output_training/hyperparameters.tsv* -> hyperparameters for each outer loop
   - *./output_training/outer_metrics_final.tsv* -> metrics for each outer loop
   both important for testing process.

5. Run testing Process:
   ```
   python3 test_SVM.py ./output_training/outer_metrics_final.tsv ./output_training/hyperparameters.tsv ../data_prep/cv_fold/CV_1.tsv ../data_prep/cv_fold/CV_2.tsv ../data_prep/cv_fold/CV_3.tsv ../data_prep/cv_fold/CV_4.tsv ../data_prep/cv_fold/CV_5.tsv ../data_prep/sets/benchmark.tsv ./input/aaindex.txt
   ```
6. Relevat testing output:
   - *./output_testing/cm_SVM.txt* Confusion Matrix informations for final evaluation;
  
### 6. Training and Testing of DL method for SPs identification
1. Get in the correct directory; create the correct directories:
   ```
   cd ./DL
   mkdir output_testing output_training 
   ```

2. Run the Training and Testing process on keggle: In the DL directory, it can be found a copy of the notebook used, and the corresponding link. When you run it, remember to switch on internet and set the accelerator in GPU
   
3. Important outputs:
   - *cm_DL.tsv*: Confusion Matrix informations for final evaluation;
   - *metrics_final.tsv*: Testing final metrics);
   They must be locally downloaded and moved to ./DL/output_testing
     

### 7. Final Evaluations and Methods' Results Comparison
1. Get in the correct directory; create the correct directories:
   ```
   cd ./final_evaluation
   mkdir plots  
   ```

2. Run *final_evaluation.py*:
   ```
   python3 final_evaluation.py ../data_prep/sets/train.tsv ../data_prep/sets/benchmark.tsv ../VH/output_testing/cm_VH.tsv VH ../SVM/output_testing/cm_SVM.tsv SVM ../DL/output_testing/cm_DL.tsv DL
   ```
3. Run *gini_importance*:
   ```
   python3 gini_importance.py ../data_prep/sets/train.tsv ../SVM/input/aaindex.txt
   ```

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
| `data_preparation/cv_fold/` | `CV_1.tsv` | 1633 | Cross-validation fold 1 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `CV_2.tsv` | 1648 | Cross-validation fold 2 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `CV_3.tsv` | 1618 | Cross-validation fold 3 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `CV_4.tsv` | 1625 | Cross-validation fold 4 (stratified positive/negative balance) |
| `data_preparation/cv_fold/` | `CV_5.tsv` | 1624 | Cross-validation fold 5 (stratified positive/negative balance) |

## Data Analysis ( `data_analysis/` )

| Folder | File Name | Entries / Dim | Description |
| :--- | :--- | :--- | :--- |
| `data_analysis/` | `README.md` | — | Folder-specific documentation and analysis workflow logic |
| `data_analysis/` | `plots.py` | — | Python script for generating analytical plots and data distributions |
| `data_analysis/` | `protein_profile.py` | — | Python script for protein profiling and feature extraction |
| `data_analysis/plots_train/` | `SP_region_train.txt` | — | Text report containing Signal Peptide region analysis for training data |
| `data_analysis/plots_train/` | `barplot_train.png` | — | Bar plot visualizing distributions for the training dataset |
| `data_analysis/plots_train/` | `distribution_sp_train.png` | — | Distribution plot of signal peptides for the training set |
| `data_analysis/plots_train/` | `logo_train.pdf` | — | Sequence logo visualization for training sequences |
| `data_analysis/plots_train/` | `pt_lenght_plot_train.png` | — | Protein length distribution plot for the training set |
| `data_analysis/plots_train/` | `species_plot_train.png` | — | Species distribution plot for the training set |
| `data_analysis/plots_train/` | `taxonomy_plot_train.png` | — | Taxonomic distribution plot for the training set |
| `data_analysis/plots_bench/` | `SP_region_bench.txt` | — | Text report containing Signal Peptide region analysis for benchmark data |
| `data_analysis/plots_bench/` | `barplot_bench.png` | — | Bar plot visualizing distributions for the benchmark dataset |
| `data_analysis/plots_bench/` | `distribution_sp_bench.png` | — | Distribution plot of signal peptides for the benchmark set |
| `data_analysis/plots_bench/` | `logo_bench.pdf` | — | Sequence logo visualization for benchmark sequences |
| `data_analysis/plots_bench/` | `pt_lenght_plot_bench.png` | — | Protein length distribution plot for the benchmark set |
| `data_analysis/plots_bench/` | `species_plot_bench.png` | — | Species distribution plot for the benchmark set |
| `data_analysis/plots_bench/` | `taxonomy_plot_bench.png` | — | Taxonomic distribution plot for the benchmark set |

## Von Heijne's Method (`VH/`)

| Folder | File Name | Entries / Dim | Description |
| :--- | :--- | :--- | :--- |
| `VH/` | `README.md` | — | Folder-specific documentation and detailed file logic |
| `VH/` | `functions_VH.py` | — | Python script containing functions for training and testing of VH model |
| `VH/` | `training_VH.py` | — | Python script for the PSWM training|
| `VH/` | `tresting_VH.py` | — | Python script for the PSWM testing|
| `VH/output_training/results_cv0/` | `heat_map_0.png` | — | Heatmap visualization of the PSWM for CV fold 0 |
| `VH/output_training/results_cv0/` | `roc_curve_0.png` | — | ROC curve plot and AUC score for CV fold 0 |
| `VH/output_training/results_cv1/` | `heat_map_1.png` | — | Heatmap visualization of the PSWM for CV fold 1 |
| `VH/output_training/results_cv1/` | `roc_curve_1.png` | — | ROC curve plot and AUC score for CV fold 1 |
| `VH/output_training/results_cv2/` | `heat_map_2.png` | — | Heatmap visualization of the PSWM for CV fold 2 |
| `VH/output_training/results_cv2/` | `roc_curve_2.png` | — | ROC curve plot and AUC score for CV fold 2 |
| `VH/output_training/results_cv3/` | `heat_map_3.png` | — | Heatmap visualization of the PSWM for CV fold 3 |
| `VH/output_training/results_cv3/` | `roc_curve_3.png` | — | ROC curve plot and AUC score for CV fold 3 |
| `VH/output_training/results_cv4/` | `heat_map_4.png` | — | Heatmap visualization of the PSWM for CV fold 4 |
| `VH/output_training/results_cv4/` | `roc_curve_4.png` | — | ROC curve plot and AUC score for CV fold 4 |
| `VH/output_testing/` | `heat_map_cv.png` | — | Heatmap visualization of the PSWM for the testing process |
| `VH/output_testing/` | `results_VH_testing.tsv` | — | tsv file containing the output metrics of the testing procedure |
| `VH/output_testing/` | `cm_VH.tsv` | — | tsv file containing proteins ID classified as TP, TN, FP, FN |

## Support Vector Machine ( `SVM/` )

| Folder | File Name | Entries / Dim | Description |
| :--- | :--- | :--- | :--- |
| `SVM/` | `README.md` | — | Folder-specific documentation and SVM training/testing workflow logic |
| `SVM/` | `feature_extraction.py` | — | Python script for extracting and filtering amino-acid and propensity scale features |
| `SVM/` | `training_SVM.py` | — | Python script managing nested cross-validation inner and outer loops |
| `SVM/` | `testing_SVM.py` | — | Python script for training final models and evaluating on the benchmark set |
| `SVM/input/` | `aaindex1.txt` | 10575 lines | Database file containing amino acid propensity scales and physicochemical indices |
| `SVM/output_training/` | `hyperparameters.tsv` | 6 lines | Tabular file storing optimal hyperparameters ($k, C, \gamma$) selected per cross-validation run |
| `SVM/output_training/` | `outer_metrics_final.tsv` | 8 lines | Tabular file containing performance metrics (MCC, PPV, SEN, Accuracy, F1) for outer folds, mean, and SE |
| `SVM/output_testing/` | `cm_SVM.tsv` | 1799 lines | Tabular file storing confusion matrix sequence identifiers (tn, tp, fp, fn) |
| `SVM/output_testing/` | `metrics.txt` | 5 lines | Summary text report of final evaluation metrics on the benchmark set |

