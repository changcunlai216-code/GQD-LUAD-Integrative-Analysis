# GQD-LUAD Integrative Analysis

Analysis code for the study: **Potential Immunomodulatory Associations of Gegen Qinlian Decoction With Lung Adenocarcinoma: An Integrated Network Pharmacology, Machine Learning, and Molecular Dynamics Analysis**.

The pipeline integrates network pharmacology, transcriptomic differential expression, machine learning–based signature construction, immune infiltration (CIBERSORT), survival analysis, molecular docking, single-cell transcriptomics (scanpy), cell–cell communication (LIANA) and a 50 ns molecular dynamics simulation (OpenMM).

## Repository layout

| Directory | Content | Manuscript output |
|---|---|---|
| `00_data_download/` | GEO data retrieval and matrix parsing | Training/validation cohorts |
| `01_DEG/` | Differential expression analysis (GSE19188) and plots | Fig. 2; 2,726 DEGs |
| `02_machine_learning/` | LASSO / SVM-RFE / random forest feature selection, majority voting | Fig. 5A–C; 11-gene signature |
| `03_immune_infiltration/` | CIBERSORT (LM22) on GSE72094, gene–immune correlations, KM survival | Fig. 7, Fig. 8 |
| `04_external_validation/` | External cohorts GSE31210 / GSE68465 survival analysis | Fig. 8; Table S1 |
| `05_docking/` | AutoDock Vina batch docking (16 component–target pairs) | Fig. 6; Table S2 |
| `06_single_cell/` | Single-cell localization (GSE117570, scanpy) and LIANA communication | Fig. 9, Fig. 11 |
| `07_md_simulation/` | 50 ns MD of puerarin–EGFR (PDB 1M17, OpenMM) and RMSD analysis | Fig. 10 |
| `08_figures/` | PPI network, enrichment, flowchart and network figures | Fig. 1, Fig. 3, Fig. 4 |

## Data sources

All datasets are publicly available:

- **GEO**: GSE19188 (training, NSCLC), GSE72094 (survival + CIBERSORT), GSE31210, GSE68465 (external validation), GSE117570 (single-cell)
- **PDB**: 1M17 (EGFR kinase domain)
- Component–target data: TCMSP database (OB ≥ 30%, DL ≥ 0.18), supplemented with published literature targets for puerarin

## Software

- Python 3.10+ — numpy, pandas, scipy, statsmodels, matplotlib, seaborn, scikit-learn, lifelines, scanpy, anndata, liana
- AutoDock Vina 1.1.2 (docking), OpenBabel (ligand/receptor preparation)
- OpenMM (MD simulation; run on a single NVIDIA T4 GPU, five consecutive 10 ns segments)

## Notes

- Scripts are provided as executed, with minor path normalization; intermediate data files are not included in this repository.
- The 90 gene–immune correlations reported in the manuscript correspond to `03_immune_infiltration/cibersort_final.py` outputs; all 90 pairs remain significant after Benjamini–Hochberg correction (FDR < 0.05).
- MD trajectory files (50 ns, five segments) are archived separately due to size.
