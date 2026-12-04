# Curation and cleanup log

- Selected code corresponding to the frozen project analyses and final manuscript figure set; excluded exploratory probes, temporary QA/debug scripts, obsolete branches, raw data, intermediate results, binary tools and vendored libraries.
- Replaced local absolute paths in curated scripts with relative external-input placeholders or explicit environment variables. Removed personal email strings. Scientific methods, thresholds, grouping rules and model parameters were not intentionally changed.
- Added the verified frozen 314-gene candidate list and the available single-cell integration and REF01-V2 analysis-view scripts. The exact historical 57-pair TCGA-LUAD differential-expression derivation script and patient roster were not found and were not reconstructed.
- Updated the Figure 3 final mapping to D=NicheNet, E=patient-level ligand–receptor analysis, and G=PROGENy. CytoSig remains a separate analysis asset without a final panel letter.
- Updated CODE_INVENTORY.tsv with source provenance and repository hashes; SHA256SUMS.txt covers the final curated folder contents.
- No GitHub repository was created or published.
