### Dataset Statistics and Visualization
Statistical analyses performed on the training and benchmark sets to evaluate and compare their overall composition.
Plots are generated using the Seaborn library.

- **Signal peptide (SP) length distribution**
  
  <img width="920" height="346" alt="image" src="https://github.com/user-attachments/assets/1d89309b-e51e-4874-be2c-9b1ed0060b0e" />

  The plots represents signal peptide length distribution: it shows consistency between the two datasets, with a median of 22 residues per SP.
  
- **Protein length distribution (positive vs. negative)**
  
  <img width="901" height="328" alt="image" src="https://github.com/user-attachments/assets/87500e91-0633-486b-a154-f33484144ff6" />
    
  The plots represents Protein length distribution, setting positive (blue) and negative (red) protein agains each other. All distributions appear to have a similar distribution with a mean length between 200 and 300 residues. In both dataset, the negative subset shows a higer mean length.
  NB: For representation purposes, in this graph are included proteins with sequence length smaller then 3000 residues.
  
- **Comparative amino acid composition of SPs vs. background**
  
  <img width="810" height="603" alt="image" src="https://github.com/user-attachments/assets/f9a44d41-6fcd-4564-9a5f-62c75e75b1d9" />

  The plots represent amino acidic distribution of the clevege site for training (green) and benchmarck (blue) dataset, against Swiss-Prot background (magenta). Both dataset show a highly similar trend: apolar aa (A and L) are highly represented while charged and polar residues are underrepresented, respect to the expected standard.

- **Taxonomic (kingdom) classification:**
  
  <img width="804" height="392" alt="image" src="https://github.com/user-attachments/assets/8b01faaa-a41f-4102-a85d-92489d9704e8" />

  The plots show most common kingdoms in the dataset: the most represented are Metazoa, Fungi and Viridiplantae with similar percentage across the two datasets.
  
- **Species classification:**
  
  <img width="676" height="576" alt="image" src="https://github.com/user-attachments/assets/bee276a4-762c-4494-8f6a-517341cdaf4c" />

  The plots show the represented species in the dataset: Homo Sapiens, Saccharomyces cerevisiae (strains: ATCC 204508/S288c and 972/ATCC 24843), Mus musculus, Arabidopsis thaliana are the most common ones. Species was found less then 1,25%, were grouped in the category 'others'.

- **Sequence logos of SP cleavage sites:**
  
  <img width="495" height="410" alt="image" src="https://github.com/user-attachments/assets/6eb85579-2e45-43f4-abc5-dab9db7b48db" />
  
  Logo of the cleavage site region (-13,+2) generated using weblogo.berkeley.edu.
---

#### Directory Structure 
```text
LB2_project_Group_4/
├── data_analysis/
│   ├── plots.py
│   ├── plots_bench/
│   │      ├──SP_region_bench.txt
│   │      ├──barplot_bench.png
│   │      ├──distribution_sp_bench.png
│   │      ├──logo_bench.pdf
│   │      ├──pt_lenght_plot_bench.png
│   │      ├──species_plot_bench.png
│   │      └──taxonomy_plot_bench.png
│   └── plots_train/
│          ├──SP_region_train.txt
│          ├──barplot_train.png
│          ├──distribution_sp_train.png
│          ├──logo_train.pdf
│          ├──pt_lenght_plot_train.png
│          ├──species_plot_train.png
│          └──taxonomy_plot_train.png
```
