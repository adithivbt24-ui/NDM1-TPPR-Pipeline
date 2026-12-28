**# 🧬 NDM-1 Inhibitor Discovery (Zinc-Aware Docking) + TPP Riboswitch RNA
An end-to-end structural bioinformatics and virtual screening dashboard deployed with **Streamlit Community Cloud**.

## 🎯 Project Aims
1. **NDM-1 Protein Structure (`PDB: 4EYL`):** Primary sequence, secondary structure strip, Ramachandran geometry, B-factor profile, and di-zinc catalytic site analysis (`Zn1`: His120, His122, His189; `Zn2`: Asp124, Cys208, His250).
2. **TPP Riboswitch RNA (`PDB: 2GDI`):** ViennaRNA MFE dot-bracket, centroid structure, ensemble free energy, base-pair probability heatmap, and arc diagram.
3. **Zinc-Aware Docking & Screening:** Combines **18 real docked natural products** (NDM-1 & TPPR AutoDock Vina scores) with 42 background drug-like/fragment compounds (60 total).
4. **ADMET & Chemical Space:** Real RDKit physicochemical descriptors, Lipinski Rule-of-5 analysis, radar plot for top 5 hits, and PCA chemical-space mapping.
5. **Explainable AI:** 5-fold cross-validated Random Forest classifier with SHAP beeswarm & mean-|SHAP| feature importance *(computational docking-score labels, not experimental IC₅₀)*.
6. **Interactive 3D Viewer:** Built-in `3Dmol.js` explorer showing NDM-1 Chain A, purple Zn²⁺ ions, and surface toggle.

## 📊 Data Transparency
- **Real / Computed:** RCSB PDB `4EYL` & `2GDI`, Biopython structural metrics, ViennaRNA RNA folding, RDKit ADMET & PCA, and the 18 user-docked natural product ligands.
- **Simulated / Illustrative (seed `42`):** Redocking pose overlay, 42 background library docking scores, Zn-distance boxplot distribution, contact heatmap matrix, and MD RMSD/RMSF trajectories. All demo figures are clearly labelled.

## 🚀 Run on Streamlit Community Cloud
1. Upload `app.py`, `requirements.txt`, `README.md`, and all unzipped files from `ndm1_tppr_outputs.zip` to the root of a **public GitHub repository**.
2. Go to [share.streamlit.io](https://share.streamlit.io), select the repository, branch `main`, main file `app.py`, and click **Deploy**.

## 📁 Dashboard Tabs
1. Overview  
2. Protein Structure  
3. RNA Structure (TPP only)  
4. Redocking Validation  
5. Zinc Analysis  
6. Virtual Screening  
7. Interaction Heatmap  
8. 3D Pose Explorer (`3Dmol.js`)  
9. ADMET (`RDKit`)  
10. Chemical Space (`PCA`)  
11. MD / Pose Diversity  
12. ML & Explainable AI (`SHAP`)
