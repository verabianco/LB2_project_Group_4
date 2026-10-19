## Data Retrieval (UniProtKB)
Positive and negative eukaryotic protein datasets were retrieved from UniProtKB using defined query parameters:

+ **General Criteria (Both Datasets)**: Reviewed entries (Swiss-Prot), documented protein evidence, eukaryotic organisms only, no sequence fragments, and defined sequence length.
+ **Positive Dataset (Signal Peptide)**: Experimentally confirmed signal peptide evidence, known cleavage site, and SP length strictly greater than 13 amino acids.
+ **Negative Dataset (Non-SP)**: No signal peptide annotation (any evidence level) and experimental evidence confirming localization to non-secretory cellular compartments.
A dedicated sanity-check script verifies that all downloaded records strictly adhere to these criteria.

A dedicated sanity-check script verifies that all downloaded records strictly adhere to these criteria.
