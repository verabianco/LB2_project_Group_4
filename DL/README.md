# Model Training & Evaluation (CNN)

This module implements a Convolutional Neural Network (CNN) workflow in `CNN_training_testing.ipynb` for model training, hyperparameter exploration, and final benchmark evaluation, exporting tabular summaries to `output_training/` and `output_testing/`.

## Folder Structure

* **`CNN_training_testing.ipynb`**: Jupyter notebook handling model training, hyperparameter configurations, and testing routines.
* **`output_training/`**: training outputs and hyperparameter logs.
  * `hyperparameters_training.tsv`: hyperparameter configurations explored across training runs (`K`, `Filters`, `batch_size`, `learning_r`, `weight_decay`).
  * `metrics_training.tsv`: evaluation metrics recorded for training runs (`mcc`, `PPV`, `SEN`, `Accuracy`, `F1`).
* **`output_testing/`**: final evaluation outputs on the test/benchmark set.
  * `metrics_final.tsv`: final test set evaluation metrics (`Precision`, `Recall`, `Accuracy`, `MCC`, `F1`).
  * `cm_DL.tsv`: confusion matrix breakdown (`tn`, `tp`, `fp`, `fn`) listing sequence/protein identifiers (such as UniProt accessions).

## Pipeline Overview

1. **Data Loading & Input Preparation (`CNN_training_testing.ipynb`)**
   Input sequences/features and labels are prepared inside the notebook for CNN training and evaluation. Specific preprocessing steps, input representations, and dataset splits are defined directly in the notebook cells.

2. **Model Training & Hyperparameter Exploration (`output_training/`)**
   The CNN is trained across hyperparameter combinations logged in `output_training/hyperparameters_training.tsv`, including window/kernel parameter `K` (e.g., `13`, `17`, `21`), number of convolutional `Filters` (e.g., `32`, `64`), `batch_size` (e.g., `32`, `64`), learning rate `learning_r` (e.g., `0.0003`, `0.001`), and `weight_decay` (e.g., `0.0001`). Performance for each run is recorded in `output_training/metrics_training.tsv` using `mcc`, `PPV`, `SEN`, `Accuracy`, and `F1`.

3. **Testing & Confusion Matrix Export (`output_testing/`)**
   The trained model is evaluated on the test set, writing aggregate test metrics to `output_testing/metrics_final.tsv` (`Precision`, `Recall`, `Accuracy`, `MCC`, `F1`) and mapping individual entries to `tn`, `tp`, `fp`, and `fn` columns in `output_testing/cm_DL.tsv`.
