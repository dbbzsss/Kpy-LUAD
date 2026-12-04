$ErrorActionPreference = 'Stop'
$root = 'external_data/KPY_FIG1D_SCFEA_PYRUVATE_FLUX_20261022T024231Z'
$repo = Join-Path $root '08_software\scFEA_official'
$inputDir = Join-Path $root '01_input'
$outputDir = Join-Path $root '04_model_output\formal'
$logPath = Join-Path $root '07_logs\SCFEA_FORMAL_CONSOLE.log'
New-Item -ItemType Directory -Path $outputDir -Force | Out-Null
$env:PYTHONPATH = (Join-Path $root '08_software\python_deps') + ';' + (Join-Path $repo 'src')
Set-Location $root
"FORMAL_START_UTC=$([DateTime]::UtcNow.ToString('yyyy-MM-ddTHH:mm:ssZ'))" | Set-Content -LiteralPath $logPath -Encoding utf8
& 'external_data/AI_global_env/run_python.ps1' (Join-Path $repo 'src\scFEA.py') `
    --data_dir (Join-Path $repo 'data') `
    --input_dir $inputDir `
    --res_dir $outputDir `
    --test_file 'FIG1D_SCFEA_INPUT_10K.csv' `
    --moduleGene_file 'module_gene_m168.csv' `
    --stoichiometry_matrix 'cmMat_c70_m168.csv' `
    --cName_file 'cName_c70_m168.csv' `
    --sc_imputation False `
    --train_epoch 100 `
    --output_flux_file (Join-Path $outputDir 'FIG1D_ALL_168_MODULE_FLUX.csv') `
    --output_balance_file (Join-Path $outputDir 'FIG1D_ALL_70_METABOLITE_BALANCE.csv') 2>&1 |
    Tee-Object -FilePath $logPath -Append
$code = $LASTEXITCODE
"FORMAL_EXIT_CODE=$code" | Add-Content -LiteralPath $logPath -Encoding utf8
"FORMAL_END_UTC=$([DateTime]::UtcNow.ToString('yyyy-MM-ddTHH:mm:ssZ'))" | Add-Content -LiteralPath $logPath -Encoding utf8
exit $code
