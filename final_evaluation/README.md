# Final Evaluation & Comparative Analysis

This module performs comparative evaluation, error analysis, and feature importance analysis across the three signal peptide prediction approaches—**von Heijne (VH)**, **Support Vector Machine (SVM)**, and **Deep Learning / CNN (DL)**—on the benchmark dataset.

## Folder Structure

* **Scripts:**
  * `final_evaluation.py`: main analysis script taking training set, benchmark TSV, and per-method confusion matrix ID files (`tn`, `tp`, `fp`, `fn`) to generate comparative figures and method-specific error diagnostics.
  * `gini_importance.py`: extracts physicochemical/propensity features and amino acid composition from the benchmark dataset and fits a Random Forest classifier to plot the top 10 features by Gini importance.
  * `cleavage_site.sh`: shell script extracting False Negative IDs and 15-residue cleavage-site fragments in FASTA format using `awk` before cleaning up temporary ID files.
* **Subfolders (Per-Method Error & Sequence Diagnostics):**
  * **`plots_VH/`**: von Heijne outputs (`SP_region_VH.txt`, `logo_FN_VH.pdf`, `species_dist_VH.png`, `svm_sp_length_hist_VH.png`).
  * **`plots_SVM/`**: SVM outputs (`SP_region_SVM.txt`, `logo_FN_SVM.pdf`, `nterm_plot_SVM.png`, `species_dist_SVM.png`, `svm_sp_length_hist_SVM.png`).
  * **`plots_DL/`**: Deep Learning/CNN outputs (`SP_region_DL.txt`, `logo_FN_DL.pdf`, `nterm_plot_DL.png`, `species_dist_DL.png`, `svm_sp_length_hist_DL.png`).
* **Global Comparative Plots:**
  * `confusion_matrices.png`: side-by-side confusion matrices (`TP`, `TN`, `FP`, `FN` counts) for the VH, SVM, and DL models.
  * `venn_diagram.png`, `venn_diagram_fn.png`, `venn_diagram_fp.png`: Venn diagrams comparing overlapping predictions, False Negatives (`fn`), and False Positives (`fp`) across VH, SVM, and CNN.
  * `barplot_TM.png`: barplot comparing the percentage of proteins with a transmembrane (`TM`) helix annotation in the benchmark against False Positives from VH, SVM, and CNN.
  * `gini_importance.png`: horizontal barplot of the top 10 most important features (%) ranked by Random Forest Gini importance.

## Pipeline Overview

1. **Cross-Method Comparison & Error Overlap (`final_evaluation.py`)**
   The script collects classification outcomes (`TP`, `TN`, `FP`, `FN`) from the von Heijne, SVM, and Deep Learning predictions to build side-by-side confusion matrices (`confusion_matrices.png`) and Venn diagrams (`venn_diagram.png`, `venn_diagram_fn.png`, `venn_diagram_fp.png`) showing how errors overlap across the three models.

2. **Error & Sequence Characterization (`final_evaluation.py` and `cleavage_site.sh`)**
   To understand what drives misclassifications, the pipeline checks transmembrane domain presence in False Positives (`barplot_TM.png`), summarizes species distributions for False Positives and False Negatives (`species_dist_*.png`), extracts cleavage-site regions for False Negatives (`SP_region_*.txt` and `cleavage_site.sh`), and compares signal peptide lengths (`svm_sp_length_hist_*.png`) and N-terminal amino acid composition (`nterm_plot_*.png`).

3. **Feature Importance Analysis (`gini_importance.py`)**
   Using the benchmark dataset and AAindex/propensity scales together with N-terminal amino acid composition, the script trains a Random Forest model and plots the top 10 features ranked by Gini importance (`gini_importance.png`).