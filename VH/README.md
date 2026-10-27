## Model Training (von Heijne's Method)
This module implements Gunnar von Heijne's 1986 method to detect eukaryotic signal peptides and predict their cleavage sites using a Position-Specific Weight Matrix (PSWM). The workflow is divided into three scripts: `functions_VH.py` for core matrix generation and scoring routines, `training_VH.py` for 5-fold cross-validation and threshold optimization, and `test_VH.py` for final evaluation on an independent benchmark dataset.
### Methodology & Pipeline Overview
#### 1. Cleavage Motif Extraction (`get_cleavage_sites`)
For every sequence annotated with a verified signal peptide (where NP equals 1), the extraction routine isolates an asymmetric 15-residue window around the cleavage boundary. This window spans from position -13 in the upstream hydrophobic segment to +2 in the downstream mature peptide, with the actual cleavage occurring between positions -1 and +1. 
Given an annotated cleavage index C, the sequence fragment is extracted using the coordinate slice from index C - 13 to C + 2. If this window extends past either terminus of the protein chain, the sequence is excluded to ensure that all aligned motifs have a consistent length. Biologically, this captures the hydrophobic core region (positions -13 through -4) responsible for translocon insertion, the classic (-3, -1) motif of small uncharged residues required by signal peptidase, and the first two amino acids of the mature protein (+1 and +2).
#### 2. Weight Matrix Construction (`calc_pssm`)
The extracted 15-mer positive motifs are converted into a 20x15 log-odds position-specific scoring matrix. 
To account for unobserved amino acids at specific positions and prevent math domain errors during log transformation, Laplace add-1 smoothing is applied across all positions and residues:
Probability = (Count(aa, pos) + 1) / (N_valid_sequences + 20)
These probabilities are then converted to log-odds scores by comparing them against SwissProt empirical background amino acid frequencies:
Weight(aa, pos) = log2(Probability / bg(aa))
A positive weight reflects an enrichment of that amino acid at that specific position compared to natural abundance, while a negative weight penalizes disfavored residues.
#### 3. Sequence Scoring (`window`)
Signal peptides occur exclusively at the N-terminus, so scoring full-length sequences adds unnecessary computation and increases false positives caused by internal hydrophobic transmembrane segments.
The scoring routine restricts the search space to the first 90 N-terminal amino acids, evaluating the full length only if the chain is shorter than 90 residues. A 15-residue window moves along this slice one residue at a time, calculating local scores by summing the corresponding weights from the matrix. Ambiguous characters such as 'U' and 'X' contribute 0 to the sum. 
The overall score assigned to the protein corresponds to the highest local score found along that 90-residue region:
Score(protein) = max(local_scores)
#### 4. Cross-Validation & Decision Threshold (`training_VH.py`)
To prevent data leakage and evaluate model stability, the training pipeline runs a 5-fold cross-validation loop. 
In each of the five iterations, four folds are merged to construct the weight matrix using positive entries only (NP equals 1). The fifth fold is kept aside as the validation set, containing both positive and negative sequences. 
The validation proteins are scored using the sliding window, and an optimal decision cutoff (TH) is determined by building a Precision-Recall curve and selecting the threshold that maximizes the F1 score:
F1 = (2 * Precision * Recall) / (Precision + Recall)
For each fold, the routine logs ROC curves, AUC scores, Matthews Correlation Coefficients (MCC), sensitivity, precision, and saves a heatmap image of the matrix. Once all five runs finish, the script computes the final operational threshold as the mean of the five individual thresholds, along with its standard error:
SE = standard_deviation / sqrt(5)
All fold-level metrics and aggregated summaries are exported to `output_training/results.tsv`.
#### 5. Benchmark Evaluation (`test_VH.py`)
To assess model generalization on unseen data, the testing script merges all five cross-validation folds to build a single reference matrix from all available training positives. 
The external benchmark dataset is then scanned across its first 90 residues. Proteins with a score greater than or equal to the mean threshold determined during cross-validation are classified as positive, while all others are classified as negative. Predictions are mapped to True Positives, True Negatives, False Positives, and False Negatives, and their accession IDs are saved to `output_testing/cm_names.tsv` for downstream analysis.

### Usage
#### Prerequisites
- Python 3.x
- numpy, pandas, scikit-learn, matplotlib, seaborn
#### Project Structure (relevant paths)
```text
LB2_project_Group_4/
├── data_prep/
│   └── cv_fold/
│       ├── CV_1.tsv
│       ├── CV_2.tsv
│       ├── CV_3.tsv
│       ├── CV_4.tsv
│       └── CV_5.tsv
└── VH/
    ├── functions_VH.py
    ├── training_VH.py
    └── test_VH.py
```
#### Running 5-Fold Cross-Validation
The script `training_VH.py` takes the 5 fold files as positional arguments via `sys.argv`. In each iteration, four folds are merged to train the model matrix while the remaining fold is held out for validation and threshold optimization.
Navigate to the `VH` directory and run:
```bash
cd LB2_project_Group_4/VH
python training_VH.py \
  ../data_prep/cv_fold/CV_1.tsv \
  ../data_prep/cv_fold/CV_2.tsv \
  ../data_prep/cv_fold/CV_3.tsv \
  ../data_prep/cv_fold/CV_4.tsv \
  ../data_prep/cv_fold/CV_5.tsv
