# StockRate-Sim: run the whole model, head to toe, or a range of stages.
#   .\run_all.ps1                         # all six stages
#   .\run_all.ps1 -From behaviour         # stages 4-6 (earlier outputs must exist)
#   .\run_all.ps1 -From data -To data     # data preparation only
#   .\run_all.ps1 -Draws 0                # skip the ~2 h parameter draws
#   .\run_all.ps1 -Engine stata           # stages 2-6 in Stata (code_stata/); stage 1 and figures stay Python
#   .\run_all.ps1 -Engine stata -From regressions   # Stata only, from the prepared data (no Python needed)
param(
    [ValidateSet('data','regressions','alternatives','behaviour','policy','results')][string]$From='data',
    [ValidateSet('data','regressions','alternatives','behaviour','policy','results')][string]$To='results',
    [string]$PythonExe='python',
    [string]$StataExe='',   # found automatically when left empty
    [int]$Draws=100,
    [ValidateSet('python','stata')][string]$Engine='python'
)
$ErrorActionPreference='Stop'
$root=$PSScriptRoot
Push-Location -LiteralPath $root
New-Item -ItemType Directory -Force 'logs/python','logs/stata' | Out-Null

# Find Stata: the newest StataNow/Stata 16+ installed under Program Files (MP, then SE, then BE).
function Find-Stata {
    $roots=@($env:ProgramFiles, ${env:ProgramFiles(x86)}, 'C:\Program Files', 'D:\Program Files') | Where-Object { $_ -and (Test-Path -LiteralPath $_) } | Select-Object -Unique
    $found=foreach ($r in $roots) {
        Get-ChildItem -LiteralPath $r -Directory -Filter 'Stata*' -ErrorAction SilentlyContinue | ForEach-Object {
            $v=0; if ($_.Name -match '(\d+)') { $v=[int]$Matches[1] }
            foreach ($ed in @('MP','SE','BE','IC')) {
                $exe=Join-Path $_.FullName "Stata$ed-64.exe"
                if ($v -ge 16 -and (Test-Path -LiteralPath $exe)) {
                    [pscustomobject]@{Exe=$exe; Version=$v; Now=($_.Name -match 'Now'); Rank=@{MP=0;SE=1;BE=2;IC=3}[$ed]}
                }
            }
        }
    }
    $found | Sort-Object @{e='Version';Descending=$true}, @{e='Now';Descending=$true}, Rank | Select-Object -First 1 -ExpandProperty Exe
}
if (-not $StataExe) { $StataExe=Find-Stata }
if (-not $StataExe -or -not (Test-Path -LiteralPath $StataExe)) {
    Write-Output 'Stata 16 or newer was not found. Tell the runner where it is, for example:'
    Write-Output '  .\run_all.ps1 -Engine stata -From regressions -StataExe "C:\Program Files\Stata18\StataSE-64.exe"'
    Pop-Location; exit 1
}
Write-Output "Stata: $StataExe"
$script:HavePython=$false
try { $ErrorActionPreference='Continue'; & $PythonExe --version *> $null; $script:HavePython=($LASTEXITCODE -eq 0) } catch {} finally { $ErrorActionPreference='Stop' }

function Run-Step([string]$path,[string[]]$arguments=@()){
    # Stata engine: every Python step of stages 2-6 has a Stata version with the same name in
    # code_stata/ that writes the same files (stage 1 and the figures stay in Python).
    if ($Engine -eq 'stata' -and $path.EndsWith('.py') -and $path -notmatch '1_data_preparation|01_figures') {
        $path=($path -replace '^code/','code_stata/') -replace '\.py$','.do'
    }
    $name=[IO.Path]::GetFileNameWithoutExtension($path)
    Write-Output "  $path $($arguments -join ' ')"
    if ($path.EndsWith('.do')) {
        $started=Get-Date
        Start-Process -FilePath $StataExe -ArgumentList "/e do $path $($arguments -join ' ')" -WorkingDirectory $root -WindowStyle Hidden -Wait
        # Stata batch mode also writes <name>.log in the project root; keep it with the other logs.
        if (Test-Path -LiteralPath "$name.log") { Move-Item -Force -LiteralPath "$name.log" "logs/stata/$name.batch.log" }
        $log="logs/stata/$name.log"
        if (-not (Test-Path -LiteralPath $log) -or (Get-Item -LiteralPath $log).LastWriteTime -lt $started -or -not (Select-String -LiteralPath $log -Pattern '^[A-Z0-9_]*COMPLETE' -CaseSensitive -Quiet)) {
            throw "Stata step did not complete: $path (see $log)"
        }
    } else {
        # Stata engine without Python: the figures cannot be redrawn; keep the ones in outputs/.
        if ($Engine -eq 'stata' -and $path -match '01_figures' -and -not $script:HavePython) {
            Write-Output '    skipped: the figures need Python, which was not found; the figures already in outputs/ are kept'
            return
        }
        $ErrorActionPreference='Continue'  # Python warnings on stderr are not failures
        & $PythonExe $path @arguments *> "logs/python/$name.log"
        $ErrorActionPreference='Stop'
        if ($LASTEXITCODE -ne 0) { Get-Content "logs/python/$name.log" -Tail 20; throw "Python step failed: $path (see logs/python/$name.log)" }
    }
}

$stages=[ordered]@{
    'data'=@(
        'code/1_data_preparation/01_prepare_panel.py',
        'code/1_data_preparation/02_farm_accounts.py',
        'code/1_data_preparation/03_model_foundation.py',
        'code/1_data_preparation/04_methane_annex_mapping.py',
        'code/1_data_preparation/05_farm_methane.py',
        'code/1_data_preparation/06_methane_factor_tables.py',
        'code/1_data_preparation/07_fetch_official_sources.py',
        'code/1_data_preparation/08_prices_and_cpi.py',
        'code/1_data_preparation/09_official_methane_factors.py',
        'code/1_data_preparation/10_methane_basis.py',
        'code/1_data_preparation/11_economic_variables.py',
        'code/1_data_preparation/12_regression_sample.py')
    'regressions'=@(
        'code/2_regressions/01_functional_forms.py',
        'code/2_regressions/02_estimator_data.py',
        'code/2_regressions/03_panel_estimators.do',
        'code/2_regressions/04_cre_coefficients.do',
        'code/2_regressions/05_select_cre_models.py',
        'code/2_regressions/06_hours_equation.do',
        'code/2_regressions/07_intra_class_correlation.py')
    'alternatives'=@(
        'code/3_alternatives/01_choice_sets.py')
    'behaviour'=@(
        'code/4_behaviour/01_behaviour_data.py',
        'code/4_behaviour/02_income_only_model.do',
        'code/4_behaviour/03_income_only_validation.py',
        'code/4_behaviour/04_main_model_data.py',
        'code/4_behaviour/05_main_model_hours_capital.do',
        'code/4_behaviour/06_main_model_selection.py',
        'code/4_behaviour/07_fit_diagnostics.py',
        'code/4_behaviour/08_taste_shifters.py',
        'code/4_behaviour/09_iia_test.do',
        'code/4_behaviour/10_collinearity.py')
    'policy'=@(
        'code/5_policy/01_policy_simulation.py',
        @('code/5_policy/02_robustness.py','quick'),
        @('code/5_policy/02_robustness.py','draws'),
        'code/5_policy/03_income_only_comparison.py',
        'code/5_policy/04_policy_design.py')
    'results'=@(
        'code/6_results/01_figures.py',
        'code/6_results/02_tables.py',
        'code/6_results/03_supplement_tables.py',
        'code/6_results/04_distribution_tables.py')
}

try {
    $names=@($stages.Keys);$a=$names.IndexOf($From);$b=$names.IndexOf($To)
    if ($b -lt 0) { $b=$names.Count-1 }
    for ($i=$a; $i -le $b; $i++) {
        Write-Output "Stage $($i+1): $($names[$i])"
        foreach ($step in $stages[$names[$i]]) {
            if ($step -is [array]) {
                $extra=@($step[1..($step.Count-1)])
                if ($extra[0] -eq 'draws') { if ($Draws -le 0) { continue }; $extra+="$Draws" }
                Run-Step $step[0] $extra
            } else { Run-Step $step }
        }
    }
    Write-Output 'StockRate-Sim run complete.'
} finally { Pop-Location }
