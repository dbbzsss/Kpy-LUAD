CODE_DIR <- "external_data/KPY_FIG4_D2_R1_LASSO_ML_SURVIVAL_20261103T092240Z/08_CODE"
source(file.path(CODE_DIR, "analysis_common.R"))
source(file.path(CODE_DIR, "run_lasso_family_common.R"))
run_lasso_family("LASSO_Cox")
