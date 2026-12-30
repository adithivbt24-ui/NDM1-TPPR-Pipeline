
import streamlit as st
import pandas as pd
import os
import json
import streamlit.components.v1 as components

# Configure the page settings for a wide layout
st.set_page_config(
    page_title="NDM-1 Inhibitor Discovery",
    layout="wide"
)

st.title("NDM-1 Inhibitor Discovery & TPP Riboswitch Analysis")


# ---------- Small helper functions ----------

def show_image(path, caption=None):
    """Show an image if the file exists and is valid."""
    if not os.path.exists(path):
        st.warning(f"Image not found: {path}")
    elif os.path.getsize(path) == 0:
        st.warning(f"Image is empty (0 KB): {path}. Please upload it again.")
    else:
        try:
            st.image(path, caption=caption, use_container_width=True)
        except Exception:
            st.warning(f"Image could not be opened: {path}. Please upload it again.")


_button_count = [0]


def show_table(path, rows=None, download_name=None, optional=False):
    """Show a CSV as a table with a download button."""

    if not os.path.exists(path):
        if not optional:
            st.warning(f"Table not found: {path}")
        return

    try:
        df = pd.read_csv(path)
    except Exception:
        st.warning(f"Table is empty or unreadable: {path}. Please upload it again.")
        return

    st.dataframe(df if rows is None else df.head(rows))

    _button_count[0] += 1

    st.download_button(
        label=f"Download {download_name or path}",
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=download_name or path,
        mime="text/csv",
        key=f"dl_{path}_{_button_count[0]}",
    )


# ---------- Define 12 tabs ----------

tabs = st.tabs([
    "1. Overview",
    "2. Protein Structure",
    "3. RNA Structure",
    "4. Redocking Validation",
    "5. Virtual Screening",
    "6. Zinc & Interaction Analysis",
    "7. 3D Pose Explorer",
    "8. Drug-likeness & ADMET",
    "9. Chemical Space (PCA)",
    "10. MD / Pose Diversity",
    "11. ML & Explainable AI (SHAP)",
    "12. Data & Downloads",
])


# ---------- Tab 1: Overview ----------

with tabs[0]:

    st.header("Project Overview")

    st.write(
        "NDM-1 (New Delhi metallo-β-lactamase-1) uses a di-zinc active site "
        "to break down penicillins, cephalosporins and carbapenems. "
        "This application screens 18 natural products against NDM-1 "
        "(PDB: 4EXS) and compares them with the TPP riboswitch RNA "
        "(PDB: 2GDI)."
    )

    st.write(
        "The tabs follow the workflow from structure analysis to docking, "
        "zinc and interaction analysis, drug-likeness, chemical space, "
        "MD stability and explainable machine learning."
    )

    st.divider()

    st.subheader("Selected Phytochemical Panel")

    st.write(
        "The 18 natural products screened in this study, "
        "with their compound class, typical plant source and docking scores."
    )

    show_table("phytochemical_panel_18.csv")
    show_table("pubchem_retrieval.csv", optional=True)


# ---------- Tab 2: Protein Structure ----------

with tabs[1]:

    st.header("NDM-1 Protein Structure (4EXS)")

    st.write(
        "Chain A of NDM-1 (PDB: 4EXS) was analysed for amino acid "
        "composition, backbone flexibility (B-factors) and geometry. "
        "Flexible loops L3 (residues 67–73) and L10 (residues 217–225) "
        "flank the zinc site, and the Ramachandran plot excludes Gly, "
        "Pro and terminal residues."
    )

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Amino Acid Composition")
        show_image("protein_structure.png")

    with col2:
        st.subheader("B-factor Flexibility Profile")
        show_image("bfactor_profile.png")

    col3, col4 = st.columns(2)

    with col3:
        st.subheader("Ramachandran Plot")
        show_image("ramachandran.png")

    with col4:
        st.subheader("Secondary Structure & Zn Sites")
        show_image("secondary_structure.png")

    st.subheader("Structure Summary")
    show_table("pdb_summary.csv")

    st.subheader("Structure Quality Metrics")
    show_table("protein_structure.csv")

    st.subheader("Zinc-Binding Residues")
    show_table("zn_site_residues.csv", optional=True)


# ---------- Tab 3: RNA Structure ----------

with tabs[2]:

    st.header("TPP Riboswitch Secondary Structure (2GDI)")

    st.write(
        "The 78-nucleotide TPP riboswitch was folded with ViennaRNA. "
        "The minimum free energy structure is −21.90 kcal/mol, "
        "and the heatmap and arc diagram show which base pairs "
        "are most probable."
    )

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Base-Pair Probability Heatmap")
        show_image("rna_bpp_heatmap.png")

    with col2:
        st.subheader("Arc Diagram")
        show_image("rna_arc_diagram.png")

    st.subheader("Sequence & Predicted Structure")
    show_table("rna_structure.csv")


# ---------- Tab 4: Redocking Validation ----------

with tabs[3]:

    st.header("Redocking Validation (Demonstration Data)")

    st.write(
        "The crystal ligand is docked back into the active site to test "
        "whether the docking set-up can reproduce the true pose. "
        "An RMSD below 2.0 Å is considered a pass."
    )

    show_image("redocking_rmsd.png")

    st.subheader("Redocking Result")
    show_table("redocking_result.csv")

    st.subheader("Validation Checklist")
    show_table("validation_checklist.csv")


# ---------- Tab 5: Virtual Screening ----------

with tabs[4]:

    st.header("Virtual Screening: NDM-1 vs TPP Riboswitch")

    st.write(
        "Eighteen phytochemicals were ranked by docking score against "
        "NDM-1 and the TPP riboswitch. More negative scores mean stronger "
        "predicted binding, and the scores are used for ranking only, "
        "not as proof of inhibition."
    )

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("NDM-1 vs TPP Scores")
        show_image("ndm1_vs_tppr_real18.png")

    with col2:
        st.subheader("Virtual Screening Scatter")
        show_image("vs_scatter.png")

    st.subheader("Top-Ranked Compounds")
    show_table("top15_table.csv")

    st.subheader("Full Docking Results")
    show_table("docking_results.csv")


# ---------- Tab 6: Zinc & Interaction Analysis ----------

with tabs[5]:

    st.header("Zinc & Interaction Analysis (Demonstration Data)")

    st.write(
        "This tab shows how close each ligand gets to Zn1 and Zn2, "
        "and which active-site residues it contacts. "
        "A minimum distance below 2.6 Å is treated as a "
        "zinc-coordination-like contact."
    )

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Ligand–Zinc Distance Distribution")
        show_image("zinc_boxplot.png")

    with col2:
        st.subheader("Active-Site Interaction Heatmap")
        show_image("interaction_heatmap.png")

    st.subheader("2D Interaction Map: Best Ligand")
    show_image("best_ligand_2d_map.png")

    col3, col4 = st.columns(2)

    with col3:
        st.subheader("Zinc Distances")
        show_table("zinc_distances.csv")

    with col4:
        st.subheader("Interaction Matrix")
        st.caption(
            "Codes: 0 = none, 1 = hydrophobic, "
            "2 = H-bond, 3 = Zn contact (demo)"
        )
        show_table("interaction_matrix.csv")


# ---------- Tab 7: 3D Pose Explorer ----------

with tabs[6]:

    st.header("3D Pose Explorer")

    st.write(
        "Rotate and zoom the NDM-1 structure in 3D. Zinc ions are "
        "purple spheres, the bound ligand is shown as orange sticks, "
        "and the protein is drawn as a grey ribbon."
    )

    if os.path.exists("pose_best.pdb"):

        show_surface = st.checkbox(
            "Show protein surface",
            value=False
        )

        with open("pose_best.pdb", "r") as f:
            pdb_text = f.read()

        viewer_html = """
        <div id="viewer"
             style="width:100%; height:520px; position:relative;">
        </div>

        <script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.0.4/3Dmol-min.js">
        </script>

        <script>
            let v = $3Dmol.createViewer("viewer", {
                backgroundColor: "#0e1117"
            });

            v.addModel(PDB_TEXT, "pdb");

            v.setStyle({}, {
                cartoon: {
                    color: "#9CA3AF"
                }
            });

            v.setStyle({hetflag: true}, {
                stick: {
                    colorscheme: "orangeCarbon",
                    radius: 0.3
                }
            });

            v.setStyle({elem: "Zn"}, {
                sphere: {
                    color: "#7B2CBF",
                    radius: 1.1
                }
            });

            if (SHOW_SURFACE) {
                v.addSurface(
                    $3Dmol.SurfaceType.VDW,
                    {
                        opacity: 0.35,
                        color: "white"
                    },
                    {
                        hetflag: false
                    }
                );
            }

            v.zoomTo();
            v.render();
        </script>
        """

        viewer_html = viewer_html.replace(
            "PDB_TEXT",
            json.dumps(pdb_text)
        )

        viewer_html = viewer_html.replace(
            "SHOW_SURFACE",
            "true" if show_surface else "false"
        )

        if hasattr(st, "iframe"):
            st.iframe(viewer_html, height=540)
        else:
            components.html(viewer_html, height=540)

        with open("pose_best.pdb", "rb") as f:
            st.download_button(
                "Download pose_best.pdb",
                f,
                file_name="pose_best.pdb",
                key="dl_pose"
            )

    else:
        st.warning("Structure file not found: pose_best.pdb")


# ---------- Tab 8: Drug-likeness & ADMET ----------

with tabs[7]:

    st.header("Drug-likeness & ADMET Properties (RDKit)")

    st.write(
        "RDKit was used to calculate molecular weight, LogP, TPSA, "
        "hydrogen-bond donors and acceptors, rotatable bonds and QED. "
        "Lipinski's rule of five gives a quick estimate of oral "
        "drug-likeness for each compound."
    )

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Lipinski Radar: Top 5 Hits")
        show_image("admet_radar.png")

    with col2:
        st.subheader("Lipinski Property Distribution")
        show_image("admet_lipinski_hist.png")

    st.subheader("ADMET Properties (All Compounds)")
    show_table("admet_properties.csv")

    st.subheader("Ligand Descriptor Quality Control (optional)")
    show_table("ligand_descriptors_qc.csv", optional=True)


# ---------- Tab 9: Chemical Space ----------

with tabs[8]:

    st.header("Chemical Space (PCA)")

    st.write(
        "Seven RDKit descriptors were standardised and reduced "
        "to two principal components to show how the compounds "
        "differ chemically. Point colour indicates the NDM-1 docking score."
    )

    show_image("chemical_space_pca.png")

    st.subheader("PCA Coordinates")
    show_table("pca_coords.csv")


# ---------- Tab 10: MD / Pose Diversity ----------

with tabs[9]:

    st.header("MD / Pose Diversity (Illustrative Data)")

    st.write(
        "Molecular dynamics checks whether a ligand stays in the "
        "binding pocket over time. RMSD, RMSF, hydrogen bonds, "
        "minimum distance, radius of gyration and SASA show how "
        "stable each complex is. The plots on this tab are "
        "illustrative and not from real simulations."
    )

    st.subheader("NDM-1 (Protein) MD Stability Metrics")

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("NDM-1: Ligand RMSD")
        show_image(
            "md_rmsd.png",
            caption="Illustrative simulated ligand RMSD (nm) vs time (0–100 ns)."
        )

    with col2:
        st.subheader("NDM-1: Backbone RMSD")
        show_image(
            "md_ndm1_backbone_rmsd.png",
            caption="Illustrative simulated NDM-1 backbone RMSD (nm) vs time (0–100 ns)."
        )

    col3, col4 = st.columns(2)

    with col3:
        st.subheader("NDM-1: Residue Fluctuation (RMSF)")
        show_image(
            "md_rmsf.png",
            caption="Illustrative simulated per-residue RMSF (nm) for NDM-1."
        )

    with col4:
        st.subheader("NDM-1: Protein–Ligand H-bonds")
        show_image(
            "md_hbonds.png",
            caption="Illustrative simulated protein–ligand H-bonds over 100 ns."
        )

    col5, col6 = st.columns(2)

    with col5:
        st.subheader("NDM-1: Minimum Distance")
        show_image(
            "md_mindist.png",
            caption="Illustrative simulated minimum distance (nm) over 100 ns."
        )

    with col6:
        st.subheader("NDM-1: Radius of Gyration (Rg)")
        show_image(
            "md_rg.png",
            caption="Illustrative simulated radius of gyration (nm) over 100 ns."
        )

    st.subheader("NDM-1: Solvent Accessible Surface Area (SASA)")
    show_image(
        "md_ndm1_sasa.png",
        caption="Illustrative simulated SASA profile (0–100 ns)."
    )

    st.divider()

    st.subheader("TPP Riboswitch (RNA) MD Stability Metrics")

    t1, t2 = st.columns(2)

    with t1:
        st.subheader("TPPR: Backbone RMSD")
        show_image(
            "md_tppr_backbone_rmsd.png",
            caption="Illustrative simulated TPP riboswitch backbone RMSD (nm)."
        )

    with t2:
        st.subheader("TPPR: Ligand RMSD")
        show_image(
            "md_tppr_ligand_rmsd.png",
            caption="Illustrative simulated TPP riboswitch ligand RMSD (nm)."
        )

    t3, t4 = st.columns(2)

    with t3:
        st.subheader("TPPR: Nucleotide Fluctuation (RMSF)")
        show_image(
            "md_tppr_rmsf.png",
            caption="Illustrative simulated per-nucleotide RMSF across 80 nt."
        )

    with t4:
        st.subheader("TPPR: RNA–Ligand H-bonds")
        show_image(
            "md_tppr_hbonds.png",
            caption="Illustrative simulated RNA–ligand H-bonds over 100 ns."
        )

    t5, t6 = st.columns(2)

    with t5:
        st.subheader("TPPR: Minimum Distance")
        show_image(
            "md_tppr_mindist.png",
            caption="Illustrative simulated minimum distance (nm) over 100 ns."
        )

    with t6:
        st.subheader("TPPR: Radius of Gyration (Rg)")
        show_image(
            "md_tppr_rg.png",
            caption="Illustrative simulated RNA radius of gyration (nm) over 100 ns."
        )

    st.subheader("TPPR: Solvent Accessible Surface Area (SASA)")
    show_image(
        "md_tppr_sasa.png",
        caption="Illustrative simulated RNA SASA profile (0–100 ns)."
    )

    st.divider()

    st.subheader("Free-Energy Landscapes (Both Targets)")
    show_image(
        "md_fel_all.png",
        caption="SYNTHETIC — 7-panel free-energy landscapes (ΔG kcal/mol) for NDM-1 and TPPR complexes."
    )

    st.subheader("RMSD Over Time")
    show_table("md_rmsd.csv", rows=15)


# ---------- Tab 11: ML & Explainable AI ----------

with tabs[10]:

    st.header("Machine Learning & Explainable AI (SHAP)")

    st.write(
        "A Random Forest model was trained to separate the top 25% "
        "of NDM-1 docking scores from the rest using RDKit descriptors. "
        "SHAP values show which properties influenced the model most. "
        "This analysis is exploratory and not a validated prediction tool."
    )

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Model Metrics")
        show_table("ml_metrics.csv")

        st.subheader("Confusion Matrix")
        show_image("confusion_matrix.png")

    with col2:
        st.subheader("Receiver Operating Characteristic (ROC)")
        show_image("roc_curve.png")

    st.subheader("SHAP Feature Importance")
    show_image("shap_summary.png")

    show_table("shap_importance.csv")


# ---------- Tab 12: Data & Downloads ----------

with tabs[11]:

    st.header("Data & Downloads")

    st.write(
        "Every result table in this project is listed here and can "
        "be downloaded as a CSV file. Redocking, zinc distances, "
        "interaction contacts and MD plots are demonstration data "
        "and are labelled as such."
    )

    st.subheader("Master Screening Table")
    show_table("master_screening_results.csv")

    st.subheader("Phytochemical Panel")
    show_table("phytochemical_panel_18.csv")

    st.subheader("Validation Checklist")
    show_table("validation_checklist.csv")

