# Kpy-LUAD

**Study title:** Integrated multi-omics analysis reveals lysine pyruvylation-associated spatial heterogeneity and potential therapeutic vulnerabilities in lung adenocarcinoma.

This repository contains selected analysis and figure-generation code used for the manuscript. It is organized by study stage, not as an automatic end-to-end pipeline. Large and restricted inputs, fitted objects and intermediate results are not included.

## Data sources

The study uses public data from GSE273378 (spatial transcriptomics), GSE295067 (Kpy CUT&Tag), GSE171145 and GSE189357 (single-cell RNA-seq), TCGA-LUAD, GEO/ENA survival and immunotherapy cohorts, GDSC2, DepMap, and structural resources for PLK4 docking. Dataset-level references and cohort roles are documented in the manuscript and Supplementary Table S1. Obtain inputs from the cited repositories under their access and use terms.

## Directories

| Directory | Contents |
|---|---|
| 01_Spatial_transcriptomics | Spatial region annotation, CNV, metabolic scores, scFEA, deconvolution and boundary-distance analyses. |
| 02_Kpy_CUT_Tag | CUT&Tag TSS signal and peak annotation workflows. |
| 03_Single_cell_analysis | Single-cell integration/metadata scripts, REF01-V2 annotation view, and epithelial AUCell analyses. The frozen 314-gene list is in 05_KpySig_model/reference/. |
| 04_Cell_communication | CellChat, LIANA+, NicheNet, TF, CytoSig and PROGENy analyses. |
| 05_KpySig_model | KpySig model selection, validation, projection and frozen feature definitions. |
| 06_Immune_analysis | TCGA immune landscape and immunotherapy-cohort projection. |
| 07_Therapeutic_targets | Target prioritization, dependency, drug sensitivity and target mapping. |
| 08_Virtual_knockout | PLK4 virtual knockout and Kpy-network response. |
| 09_Molecular_docking | PLK4 redocking and candidate docking analyses. |
| 10_Figure_generation | Figure renderers, panel plots and assembly. Figure 3 final mapping: D=NicheNet, E=patient-level ligand–receptor analysis, G=PROGENy. |

## Run order

1. Download the required public inputs and prepare them as described in the manuscript Methods and the relevant directory README.
2. Run the spatial and CUT&Tag workflows (01, 02). The CUT&Tag shell workflow requires ROOT, FASTQ_DIR and REFERENCE_DIR environment variables.
3. If rebuilding the single-cell reference, provide the three preprocessed cohort H5AD files and set the KPY_SC paths described in 03_Single_cell_analysis/integration/README.md. The REF01-V2 view also requires the reviewed annotation/exclusion source package. Then run the epithelial scoring scripts as needed.
4. Run communication and receiver-program analyses (04), followed by KpySig and immune analyses (05, 06).
5. Run target/drug, virtual-knockout and docking workflows (07–09) with their documented external inputs.
6. Render the relevant panels and assemble figures (10) from the corresponding frozen result tables.

Run only the scripts needed for the target result. Some scripts consume frozen intermediate tables or objects that are not distributed here; they cannot be reproduced from the code package alone.

## External inputs and software

Raw FASTQ/peak files, tissue images, expression matrices, H5AD objects, patient-level clinical data, reviewed cell annotations, frozen scores, fitted models and downloaded reference resources remain external. In particular, the exact historical 57-pair TCGA-LUAD differential-expression source script and patient roster used to derive the frozen 314-gene set were not recovered; the verified frozen 314-gene list is included, and no substitute derivation script is presented as the original analysis.

The workflows use R and Python packages including Seurat, AUCell, scMetabolism, scCellFie, CellChat, LIANA+, nichenetr, decoupleR/PROGENy, survival, randomForestSRC, Scanpy/AnnData, pandas, SciPy and Matplotlib. CUT&Tag and docking workflows also require external command-line software. Follow the versions and parameters reported in the manuscript Methods; this repository does not provide a locked environment or vendor upstream software.

See CODE_INVENTORY.tsv, DEPENDENCY_MAP.tsv, CODE_AVAILABILITY.md and QA_REPORT.md for provenance and known source gaps. No analysis was rerun while preparing this code release. No license file is included; select a license before public distribution.
