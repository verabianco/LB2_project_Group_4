## Data Retrieval (UniProtKB)
Positive and negative eukaryotic protein datasets were retrieved from UniProtKB using defined query parameters:

+ **General Criteria (Both Datasets)**:
  - Reviewed entries (Swiss-Prot);
  -  documented protein evidence;
  -  eukaryotic organisms only;
  -  no sequence fragments;
  -  defined sequence length.
  
+ **Positive Dataset (Signal Peptide)**:
  - Experimentally confirmed signal peptide evidence;
  - known cleavage site;
  - SP length strictly greater than 13 amino acids.
    
+ **Negative Dataset (Non-SP)**:
  - No signal peptide annotation (any evidence level)
  - experimental evidence confirming localization to non-secretory cellular compartments.
  
**OUTPUTS**:

  *positive set*:
    - *output_positive_labeled.tsv*: metadata for positive set. Columns contain: Ids; Species; Taxa; Seq length; Cleavage site position; Label (1);
    - *output_positive.fasta*: fasta fie with protein sequences;
  *negative set*:
    - *output_negative_labeled.tsv*: metadata for positive set. Columns contain: Ids; Species; Taxa; Seq length; T/F for presence of transmembrane domain in the first 90 residue; Lable (0);
    - *output_negative.fasta*: fasta fie with protein sequences;

 ### Directory organization:
```text
LB2_project_Group_4/
├── data_collection/
│   ├── positive/
│   │      ├──positive.py
│   │      ├──output_positive.fasta
│   │      └──output_positive_labeled.tsv
│   └── negative/
│          ├──negative.tsv
│          ├──output_negative.fasta
│          └──output_negative_labeled.tsv
```

