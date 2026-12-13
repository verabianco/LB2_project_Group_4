## SVM Training and Testing Pipeline

An RBF-kernel Support Vector Machine (SVM) is trained to distinguish eukaryotic proteins with a Signal Peptide (SP) from non-secretory proteins.

### Training

1. **Feature Extraction (`feature_extraction.py`)**  
   Features are extracted from the N-terminal region of each protein in the training set:
   - Amino acid composition up to the median SP cleavage site (first 22 residues).
   - Maximum, minimum, and average values of 20 physicochemical propensity scales (from AAindex and ProtScale) over the first 40 residues using a sliding window.

2. **Feature Filtering**  
   After feature extraction, a variance and correlation filter removes features with zero variance (`0.0`) or pairwise correlation higher than `0.9` (reducing the feature set from 80 to 73).

3. **Nested 5-Fold Cross-Validation (`training_SVM.py`)**  
   Hyperparameter tuning is performed via nested 5-fold cross-validation:
   - A Random Forest (500 trees) ranks features in decreasing order of Gini importance (Mean Decrease in Impurity).
   - The inner loop performs a grid search over:
     - Number of top features: $k \in \{D/4,\ D/2,\ D\}$ (where $D$ is the total number of filtered features)
     - Regularization parameter: $C \in \{1,\ 4,\ 16\}$
     - RBF kernel coefficient: $\gamma \in \{0.5/k,\ 1/k,\ 2/k\}$
   - The hyperparameter combination maximizing the **MCC** is selected for each outer run and saved to `./output_training/hyperparameters.tsv`.
   - Using the selected hyperparameters, an SVM model is trained and evaluated on the corresponding outer test fold. Per-fold metrics (`MCC`, `PPV`, `SEN`, `Accuracy`, `F1`) along with `Mean` and `SE` are saved to `./output_training/outer_metrics_final.tsv`.

### Testing (`testing_SVM.py`)

The final SVM model is trained on the full training set and evaluated on the independent benchmark set using the hyperparameters from the best-performing outer run (highest MCC):

1. Features are extracted from the training set and filtered using `feature_extraction.py`.
2. Features are extracted from the benchmark set, dropping the exact same columns filtered out during training.
3. A Random Forest ranks the features by Gini importance.
4. The final SVM model is trained on the full training set using the best hyperparameters.
5. Predictions are evaluated on the benchmark set:
   - Performance metrics are saved to `./output_testing/metrics.txt`.
   - Confusion matrix protein IDs (`TP`, `TN`, `FP`, `FN`) are saved to `./output_testing/cm_SVM.tsv`.

### Directory Structure

```text
LB2_project_Group_4/
└── SVM/
    ├── feature_extraction.py
    ├── training_SVM.py
    ├── testing_SVM.py
    ├── input/
    │   └── aaindex1.txt
    ├── output_training/
    │   ├── hyperparameters.tsv
    │   └── outer_metrics_final.tsv
    └── output_testing/
        ├── cm_SVM.tsv
        └── metrics.txt
