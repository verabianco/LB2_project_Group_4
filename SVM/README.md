**SVM training and testing process:**

A support vector machine is trained in order to be able to recognise proteins with and without a Signal Peptide. 

*Training*

The fist step of the process is to extract features from the N-termial portion of the protein from the training set. The features will be:
- Amino-acidic composition of the first 20 ca. amino-acids.
- Max, Min and Avarage values of the propensity scales of selected protein parameters for the first 40 aa.
After feature selection, a correlation and variance filter is applied, in order to elimjinate features with 0 valiance and correlation higher then 0.9.

The validation process to find the best hyperparameters for the model is carried out using a nested cross validation process. The inner loop considers a set of 3 possible grids, 3 possible number of features and 3 


