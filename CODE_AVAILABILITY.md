# Code availability and reproducibility notes

This repository is a curated code release associated with the final Kpy-LUAD manuscript. It is not a data release or a complete one-click workflow. Scripts were collected from frozen project packages and retained with their source provenance in CODE_INVENTORY.tsv.

## External inputs

Raw FASTQ and peak files, tissue images, expression matrices, single-cell H5AD objects, patient-level clinical data, reviewed annotations and exclusion lists, frozen scores, fitted models, downloaded reference resources and experimental image assets are not redistributed. Obtain public inputs from the accessions and sources cited in the manuscript and Supplementary Table S1. Controlled data remain subject to their original access terms. No software binaries, package libraries, trained external reference models, or ligand–target/CNV resources are vendored.

## Source gaps

- The verified frozen 314-gene upKpy candidate list is included at 05_KpySig_model/reference/FROZEN_KPY_314_GENE_LIST.tsv. The exact historical 57-pair TCGA-LUAD DESeq2 derivation script, tested-gene universe and patient roster were not recovered. The available 58-pair differential table and an unrelated unpaired tutorial script were not substituted for that source.
- Actual single-cell integration, metadata restoration, and REF01-V2 analysis-view scripts are included under 03_Single_cell_analysis/integration/ and 03_Single_cell_analysis/annotation/. The source H5AD objects and reviewed annotation/exclusion package remain required external inputs.
- Figure 3 final panel letters are D=NicheNet, E=patient-level ligand–receptor analysis, and G=PROGENy. CytoSig response activity is retained as a separate analysis asset and is not assigned a final Figure 3 panel letter.
- Some renderers require frozen plotting tables, fitted objects or image inputs that are intentionally outside this code package. Follow the per-directory notes and manuscript Methods; do not interpret absent inputs as generated results.
- Figure 6G–N experimental panels use supplied experimental image assets; raw measurements, acquisition metadata and a complete wet-lab protocol were not available in the source audit. The code package alone cannot reconstruct those assays.

No biological analysis was rerun during curation. No unavailable script or result was fabricated.
