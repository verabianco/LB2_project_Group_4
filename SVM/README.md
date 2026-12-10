## SVM training and testing process:

A support vector machine is trained in order to be able to recognise proteins with and without a Signal Peptide. 

***Training***

The first step of the process is to extract features from the N-terminal portion of the protein from the training set. The features will be:
- Amino-acidic composition of the first 20 ca. amino-acids.
- Max, Min and Avarege values of the propensity scales of selected protein parameters for the first 40 aa.
After feature selection, a correlation and variance filter is applied, in order to eliminate features with 0 variance and correlation higher than 0.9.

The validation process to find the best hyperparameters for the model is carried out using a nested cross validation process. A Random forest method is applied to list in decreasing order each feature of the training set. The inner loop considers a set of 3 possible grids (C), 3 possible number of features (k) and 3 possible gamma (g).
- K = [D/4, D/2, D] (Where D represents the total number of features)
- C = [1, 4, 16] 
- G = [0.5, 1, 2]
The inner loops are used to select the combination of Hyperparameters that guarantee the training of a SVM with the higher MCC. These parameters are saved in './output_training/hyperparameters.tsv'.

Given the selected hyperparameters for the specific outer run, a SVM model is trained and tested on the testing cv fold. MCC, PPV, SEN, Accuracy and F1 for each run are saved in './output_training/outer_metrics_final.tsv'.

***Testing***
The SVM model is modeled on the full training set and tested on the benchmark set, using the hyperparameters of the outer run that gives the best MCC. 
The procedure applied for model training is the same: 
- Features of the training set are extracted and filtered using functions in 'feature_extraction.py';
- Features of the benchmark set are extracted and columns filtered out from the training sets are also excluded;
- A Random Forest is applied for ordering features for their informative capacity;
- SVM model is trained on the training set, using the best performing hyperparameters;
- SVM model is tested on the testing set, and metrics are saved in './output_testing/metrics.txt';
- TP, TN, FP, FN names are saved in './output_testing/cm_SVM.tsv'


#### Directory Structure 
```text
LB2_project_Group_4/
├── SVM/
│   ├── feature_extraction.py
│   ├── testing_SVM.py
│   ├── training_SVM.py
│   ├── input/
│   │      └──aaindex1.txt
│   ├── output_testing/
│   │      ├──cm_SVM.tsv
│   │      └──metrics.tsv
│   └── output_testing/
│          ├──hyperparameters.tsv
│          └──outer_metrics_final.tsv
```

