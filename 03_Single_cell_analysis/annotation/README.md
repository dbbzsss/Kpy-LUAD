# REF01-V2 annotation view

build_ref01_v2_analysis_view.py applies the reviewed, frozen keep/exclude lists by exact global cell ID and verifies annotation/UMAP correspondence against the existing integrated object. It does not rerun cell typing or malignancy classification. finalize_ref01_v2_package.py prepares the corresponding review package.

Set KPY_SC_PROJECT_ROOT, KPY_REF01_V2_SOURCE_ZIP, KPY_SC_REVIEW_ROOT, and KPY_SC_V2_OUTPUT_ROOT as required. The H5AD and per-cell annotation tables remain external inputs.
