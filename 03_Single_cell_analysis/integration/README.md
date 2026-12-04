# Three-cohort single-cell integration and REF01-V2 view

These are the project integration and annotation-view scripts copied from the frozen LUAD_SC_FULL3 and REF01-V2 work directories. They preserve the original transformations and fixed analysis definitions. The H5AD inputs and reviewed REF01-V2 annotation/exclusion package are external and are not included.

## Required inputs

Set KPY_SC_OUTPUT_ROOT to the integration work directory. Set KPY_SC_GSE189357_H5AD, KPY_SC_GSE171145_H5AD, and KPY_SC_KAP241022_H5AD to the three preprocessed source AnnData objects. The REF01-V2 view scripts additionally require KPY_SC_PROJECT_ROOT and KPY_REF01_V2_SOURCE_ZIP. KPY_SC_REVIEW_ROOT and KPY_SC_TEMP_ROOT can be set to local review and temporary directories. The package finalizer also requires KPY_SC_V2_OUTPUT_ROOT.

## Suggested order

Run preflight and source audit, prepare the common protein-coding feature space, integrate and post-process, restore source metadata if needed, then finalize the integration audit. Build the REF01-V2 analysis view only from the frozen integrated object and exact reviewed source ZIP; run its finalizer after the view package is ready.

Dependencies include Scanpy/AnnData, NumPy, pandas, SciPy, Harmony/Scanpy integration dependencies, Matplotlib and scikit-learn. This source package does not pin or install software.
