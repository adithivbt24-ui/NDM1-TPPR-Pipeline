# NDM-1 Inhibitor Discovery (Zinc-Aware Docking) & TPP Riboswitch Analysis
**Author:** [Adithi V]

## How to Run the Dashboard Locally
1. Clone this repository: `git clone https://github.com/[your-username]/NDM1-Inhibitor-Discovery.git`
2. Navigate to the folder: `cd NDM1-Inhibitor-Discovery`
3. Install requirements: `pip install -r requirements.txt`
4. Run the app: `streamlit run app.py`

---

## 1. Abstract
New Delhi metallo-β-lactamase-1 (NDM-1) is a di-zinc enzyme that hydrolyses penicillins, cephalosporins and carbapenems, making it a major driver of antibiotic resistance. This project executed an end-to-end computational pipeline to screen 18 natural products (phytochemicals) against the NDM-1 active site (PDB: 4EYL) and, for comparison, against the TPP riboswitch RNA (PDB: 2GDI). The workflow combined structural analysis, RNA secondary-structure prediction, redocking validation, docking-based virtual screening, zinc-distance and residue-interaction analysis, RDKit drug-likeness profiling, chemical-space PCA, molecular dynamics (MD) stability plots and an exploratory Random Forest model with SHAP explainability. Results are presented in an interactive Streamlit dashboard.

> **Data note:** Structural analysis, RNA folding, RDKit descriptors and PCA are computed from real inputs. Redocking, zinc distances, interaction contacts, MD trajectories and the 42 background compounds are **demonstration / illustrative data** and are labelled as such in the dashboard.

## 2. Objectives
* **Structural Characterisation:** To analyse the NDM-1 fold, flexible loops and di-zinc active site, and the secondary structure of the TPP riboswitch.
* **Docking Validation:** To confirm that the docking set-up can reproduce a crystallographic pose (redocking RMSD < 2.0 Å).
* **Virtual Screening:** To rank 18 phytochemicals by docking score against NDM-1 and the TPP riboswitch.
* **Zinc & Interaction Analysis:** To measure ligand–zinc distances and map contacts with key active-site residues.
* **Drug-likeness Assessment:** To profile each compound with RDKit (Lipinski's rule of five, QED) and map chemical space with PCA.
* **Stability & Interpretability:** To illustrate ligand stability with MD-style plots and to explore which properties relate to strong docking scores using SHAP.

## 3. Methodology

### 3.1 Structure Retrieval & Quality Control
* **Protein:** NDM-1 (PDB **4EYL**, chain A, 231 residues, 2 Zn²⁺ ions) was downloaded from RCSB PDB.
* **RNA:** TPP riboswitch (PDB **2GDI**, chain X, 78 nucleotides).
* **Quality Control:** Amino-acid composition, Cα B-factor profile and a Ramachandran plot (Gly, Pro and terminal residues excluded) were generated with Biopython.

### 3.2 RNA Secondary Structure
* The 78-nt sequence was folded with **ViennaRNA**, giving a minimum free energy (MFE) of **−21.90 kcal/mol** and an ensemble free energy of **−23.44 kcal/mol**.
* Base-pair probabilities were visualised as a heatmap and an arc diagram.

### 3.3 Docking & Validation
* **Compound Library:** 18 phytochemicals (e.g. EGCG, ellagic acid, ursolic acid, berberine, myricetin, quercetin) with a 42-compound demonstration background.
* **Redocking Validation:** The crystal ligand is redocked and the RMSD to the crystal pose is compared with a 2.0 Å threshold.
* **Zinc Analysis:** Minimum ligand distance to Zn1/Zn2; < 2.6 Å is treated as a coordination-like contact.
* **Interaction Mapping:** Ligand-by-residue contact matrix for the top 10 ligands (zinc contact, H-bond, hydrophobic).

### 3.4 Drug-likeness & Chemical Space
* **RDKit descriptors:** MW, LogP, TPSA, H-bond donors/acceptors, rotatable bonds and QED.
* **PCA:** Seven standardised descriptors were reduced to two principal components (PC1 53.2%, PC2 21.6% of variance).

### 3.5 MD & Machine Learning
* **MD Stability:** Ligand RMSD, RMSF, H-bonds, minimum distance, radius of gyration and free-energy landscapes (illustrative plots).
* **ML:** A Random Forest (5-fold cross-validation) was trained to separate the top 25% of NDM-1 docking scores (≤ −7.67 kcal/mol) from the rest using RDKit descriptors; SHAP (TreeExplainer) ranked feature importance.

## 4. Results & Discussion

### 4.1 Structure
NDM-1 shows a mean Cα B-factor of 15.9 Å² and a maximum of 63.87 Å², with the highest flexibility in loop L3 (residues 67–73) and a second flexible region at loop L10 (residues 217–225), both flanking the zinc site. The TPP riboswitch folds into a multi-stem structure with an MFE of −21.90 kcal/mol.

### 4.2 Virtual Screening
EGCG gave the strongest predicted binding to NDM-1 (**−9.5 kcal/mol**), followed by ursolic acid (−9.3) and ellagic acid (−8.9). Several compounds scored similarly against the TPP riboswitch, so selectivity between the two targets should be interpreted cautiously. Docking scores are used for ranking only and are not proof of inhibition.

| Rank | Compound | NDM-1 score (kcal/mol) | TPP score (kcal/mol) |
| :--- | :--- | :--- | :--- |
| 1 | EGCG | −9.5 | −9.4 |
| 2 | Ursolic acid | −9.3 | −7.9 |
| 3 | Ellagic acid | −8.9 | −8.5 |
| 4 | Berberine | −8.6 | −8.1 |
| 5 | Myricetin | −8.5 | −8.2 |

### 4.3 Zinc & Interaction Analysis (demonstration data)
Distances to Zn1/Zn2 and the residue contact matrix (His120, His122, Asp124, His189, Cys208, His250 and others) illustrate how zinc-coordinating and hydrogen-bonding ligands would be identified in this pipeline.

### 4.4 Drug-likeness & Chemical Space
RDKit profiling and the Lipinski rule-of-five radar highlight which top hits are likely to have drug-like properties. Large polyphenols such as EGCG fall outside several Lipinski limits, which is a recognised trade-off for strong-scoring compounds. PCA places most flavonoids in one region, with EGCG and ursolic acid as chemical outliers.

### 4.5 MD & Explainable ML (exploratory)
MD plots illustrate stable ligand RMSD and persistent hydrogen bonds for the top hits. The Random Forest classifier reached an accuracy of 0.767 and ROC-AUC of 0.762, but recall was low (0.267), so it is presented as an exploratory model only. SHAP ranked molecular weight, QED and LogP among the most influential descriptors.

## 5. Conclusion
This project provides a complete, reproducible framework for screening natural products against NDM-1 and comparing them with the TPP riboswitch, from structure analysis to docking, interaction analysis, drug-likeness and an interactive dashboard. EGCG, ursolic acid and ellagic acid emerged as the top-ranked candidates by docking score. These results are computational predictions and require validation with true zinc-aware docking, real MD simulations and experimental enzyme-inhibition assays.

## 6. Limitations
* Redocking, zinc distances, interaction contacts, MD trajectories and the 42 background compounds are demonstration data.
* Docking scores are predictions and are not experimental binding affinities.
* The ML model uses a small dataset and is exploratory only.
* RDKit properties are physicochemical estimates, not full ADMET predictions.

## 7. Repository Structure
```
NDM1-Inhibitor-Discovery/
│
├── app.py
├── README.md
├── requirements.txt
│
├── pdb_summary.csv
├── protein_structure.csv
├── rna_structure.csv
├── docking_results.csv
├── zinc_distances.csv
├── interaction_matrix.csv
├── admet_properties.csv
├── pca_coords.csv
├── ml_metrics.csv
│
├── protein_structure.png
├── secondary_structure.png
├── rna_bpp_heatmap.png
├── rna_arc_diagram.png
├── redocking_rmsd.png
├── zinc_boxplot.png
├── vs_scatter.png
├── interaction_heatmap.png
├── best_ligand_2d_map.png
├── chemical_space_pca.png
├── md_rmsd.png
├── md_rmsf.png
├── roc_curve.png
└── shap_summary.png
└── pose_best.pdb           # structure used by the 3D viewer
```
