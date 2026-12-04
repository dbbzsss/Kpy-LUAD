# QA report

Scope: repository curation and static integrity checks only. No biological analyses, model fits or data downloads were rerun.

- Repository files: 124.
- Source/reference records in CODE_INVENTORY.tsv: 103, including the pre-existing curated assets, eight recovered single-cell scripts and the frozen 314-gene list.
- Required analysis directories present: 10/10.
- Inventory file paths missing: 0.
- Repository SHA-256 values inconsistent with CODE_INVENTORY.tsv: 0.
- Frozen candidate list: 314 gene rows.
- Final Figure 3 mapping verified in both the assembly code and panel map: D=NicheNet, E=patient-level ligand–receptor analysis, G=PROGENy. CytoSig remains a separate analysis asset.
- /mnt/e/ path strings: 0. Machine-specific absolute Windows paths in text files: 0. Personal email addresses: 0.
- Python AST syntax parse: 43/43 files passed.
- R syntax parse via the fixed Rscript launcher: 57/57 files passed. R emitted non-fatal native-encoding warnings for a Unicode comparison symbol; no syntax errors occurred.
- Duplicate code-content groups: 0.
- Raw expression matrices, H5AD objects, patient-level clinical tables, tissue/experimental images, software installers and vendored package libraries: not included.
- The exact historical 57-pair TCGA-LUAD differential-expression derivation script and patient roster were not recovered. The verified frozen 314-gene list is included; no substitute script was presented as the original source.
- The integration and REF01-V2 analysis-view scripts are included. Their H5AD and reviewed annotation/exclusion inputs remain external prerequisites.
- No analysis was rerun during final curation. No GitHub repository was created or published.

The inventory and SHA256SUMS.txt document source provenance and final repository file integrity. Static syntax checks do not guarantee successful execution without the specified external inputs, software and frozen intermediate results.
