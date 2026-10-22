import numpy as np
import matplotlib.pyplot as plt
from sys import argv
import pandas as pd
import statistics as st
from collections import Counter
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import ProtParamData
from sklearn.feature_selection import (VarianceThreshold, chi2, mutual_info_classif,
                                       RFE, RFECV, SequentialFeatureSelector, SelectKBest)

def correlation_filter(df_output, corr_threshold=0.90):
   corr = df_output.corr().abs()
   upper = corr.where(np.triu(np.ones(corr.shape), k=1).astype(bool))
   #trova le colonne da eliminare
   to_drop = [col for col in upper.columns if any(upper[col] > corr_threshold)]
   #mantiene quelle non correlate 
   kept_features = [col for col in df_output.columns if col not in to_drop]
   print(f"Correlation filter (threshold={corr_threshold}): dropped {len(to_drop)} feature {to_drop or 'nothing'}.")
   return df_output[kept_features], kept_features

def variance_filter(df_output, var_threshold=0.0):
    vt = VarianceThreshold(threshold=var_threshold)
    vt.fit(df_output)
    # prende i nomi delle colonne che superano
    kept_features = df_output.columns[vt.get_support()].tolist()
    dropped_count = len(df_output.columns) - len(kept_features)
    print(f"Variance filter (threshold={var_threshold}): dropped {dropped_count or '0'} features.")
    return df_output[kept_features], kept_features





