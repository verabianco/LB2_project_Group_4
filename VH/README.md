### Model Training (von Heijne's Method)
This module implements the classic Gunnar von Heijne method (1986) to identify eukaryotic signal peptides and predict their cleavage sites using a Position-Specific Weight Matrix. The pipeline is organized into three main components:
- core scoring functions (`functions_VH.py`)
- 5-fold cross-validation engine (`training_VH.py`)
- final evaluation on a benchmark dataset (`test_VH.py`).
### 1. Cleavage Motif Extraction (function`get_cleavage_sites`)
For sequences with an annotated signal peptide (`NP == 1`), a 15-residue asymmetric window is extracted around the cleavage boundary:
- **Relative Coordinates**: From **-13** (upstream in the hydrophobic core) to **+2** (downstream in the mature protein), where the peptide bond cleavage occurs between positions **-1** and **+1**.
- **Indexing & Filtering**: Given the annotated cleavage site position $C$, the window span is [C - 13, C + 2). Any sequence where the window boundaries fall outside the physical length (C - 13 < 0 or C + 2 > L) is discarded to preserve alignment integrity.
- **Structural**:
  - Positions **-13 to -4**: Encompass the core hydrophobic h-region that inserts into the translocon.
  - Positions **-3 and -1**: Encode the (-3, -1)-rule (predominantly small, uncharged residues such as Ala, Gly, or Ser required for signal peptidase recognition).
  - Positions **+1 to +2**: Capture the N-terminal boundary preferences of the mature chain.
  
### 2. Matrix Construction & Scoring (`calc_pssm`)
Using the aligned 15-mer positive motifs, a 20x15 log-odds matrix is built[cite: 3]:
1. **Pseudocount Smoothing**: To handle unobserved amino acids and avoid zero-division or log(0) errors, Laplace add-1 smoothing is applied across all 20 amino acids[cite: 3]:
   
   Probability = (Count(aa, pos) + 1) / (N_valid_sequences + 20)[cite: 3]

2. **Log-Odds Weighting**: Observed probabilities are compared against empirical SwissProt background frequencies (bg)[cite: 3]:
   
   Weight(aa, pos) = log2(Probability / bg(aa))[cite: 3]

   A positive weight indicates residue preference over natural occurrence, whereas negative values penalize disfavored residues[cite: 3].

### 3. Sequence Scanning (`window`)
Because signal peptides reside at the N-terminus, scanning the full sequence introduces computational overhead and false positives from internal hydrophobic segments[cite: 3]:
- **Sequence Truncation**: Only the first 90 N-terminal residues are evaluated[cite: 3]. For proteins shorter than 90 residues, the entire sequence is considered[cite: 3].
- **Sliding Window**: A 15-residue window slides along the sequence from index 0 to length - 15[cite: 3].
- **Positional Scoring**: For each 15-mer, the score is calculated by summing weights corresponding to the observed amino acids[cite: 3]. Ambiguous characters ('U', 'X') contribute 0 to the sum[cite: 3].
- **Sequence Score**: The overall protein score is defined as the maximum score detected across all scanned windows[cite: 3]:
   
   Score(protein) = max(local_scores)[cite: 3]

### 4. Cross-Validation & Threshold Optimization (`training_VH.py`)
To prevent data leakage and evaluate generalizability, a 5-fold cross-validation scheme is executed:
- **Data Splitting**: Across 5 iterations, 4 folds are merged to construct the PSWM using only positive samples (NP == 1), while the remaining fold serves as the validation set containing both positives and negatives[cite: 1].
- **Threshold Tuning**:
  - The validation fold is scanned and scored[cite: 1].
  - A Precision-Recall curve is constructed using true labels and sequence scores[cite: 1].
  - The optimal classification threshold (TH) is chosen by maximizing the F1 score:
    
    F1 = (2 * Precision * Recall) / (Precision + Recall)[cite: 1]

- **Metrics Tracked**: For each fold, ROC curves, AUC, Matthews Correlation Coefficient (MCC), Sensitivity (Recall), and PPV (Precision) are logged[cite: 1]. A heatmap of the model matrix is also generated for each run[cite: 1].
- **Aggregated Results**: The final operational threshold is calculated as the mean of optimal thresholds across all 5 folds, reported alongside its Standard Error:
  
  SE = standard_deviation / sqrt(5)[cite: 1]

  Mean values and standard errors for all metrics are summarized in `output_training/results.tsv`[cite: 1].

### 5. Benchmark Evaluation (`test_VH.py`)
To assess out-of-sample performance on an independent benchmark set:
1. All 5 cross-validation folds are merged to build a unified reference PSWM from all available positive samples[cite: 2].
2. The benchmark set is scanned over its first 90 residues using this matrix[cite: 2, 3].
3. Predictions are classified as positive if Score >= Mean_TH, and negative otherwise[cite: 2].
4. Predictions are mapped into True Positives (TP), True Negatives (TN), False Positives (FP), and False Negatives (FN), saving protein IDs into `cm_names.tsv` for detailed error analysis[cite: 2, 3].

---

## Usage

### Prerequisites
- Python 3.x
- numpy, pandas, scikit-learn, matplotlib, seaborn

### Project Structure (relevant paths)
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

### Running 5-Fold Cross-Validation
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
