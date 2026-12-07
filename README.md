# StockRate-Sim

**A farm-level microsimulation of how Irish livestock farms would respond to destocking policies.**

StockRate-Sim tests two policy instruments before they are used: a **tax per livestock unit (LU)**
and a **tradable cap on livestock units** (cap-and-trade). It simulates dairy and cattle farms
from 2025 to 2030 and reports herd change, permit prices, farm income, government revenue and
bovine methane.

## How it works

1. **Economics (panel regressions).** Livestock output and costs are estimated against stocking
   rate on the Teagasc National Farm Survey (NFS) panel, 2000–2024, with correlated random
   effects (Mundlak). Fixed, random and first-difference estimators are reported as comparisons.
2. **Alternatives.** Each farm faces 20 possible herd sizes, from half to double last year's
   herd, each with its own output, costs, income and methane.
3. **Behaviour (revealed preference, discrete choice).** A conditional logit is estimated on
   the herd changes farmers **actually made** in the NFS, 2015–2024. It captures the value of
   income, the cost of growing or shrinking the herd, farm hours (dairy) and capital (cattle).
   It is validated on held-out farms and on 2022–2024.
4. **Policy simulation.** The estimated choice model is applied to every 2024 farm, year by
   year to 2030:
   - LU taxes;
   - LU caps (−5%, −10%, −20%), with auctioned or grandfathered permits and revenue kept or
     returned to farmers;
   - methane-based charges and caps as comparisons;
   - robustness checks and 100 parameter draws.
5. **Results.** Tables and figures for the paper and supplement.

Results are conditional simulations, not forecasts.

## Run it

You need the input files in `inputs/` (see `docs/DATA_REQUIREMENTS.md`), Python 3.12 with
`requirements.txt`, and Stata 16 or newer. From PowerShell in this folder:

```powershell
.\run_all.ps1                                   # all six stages (Python and Stata)
.\run_all.ps1 -Draws 0                          # skip the ~2 h parameter draws
.\run_all.ps1 -Engine stata -From regressions   # stages 2-6 in Stata only, from prepared data
```

The Stata-only run can also be started by double-clicking `RUN_STATA.bat`, or inside Stata with
`do run_all_stata.do`. Every Python step of stages 2–6 has a Stata version in `code_stata/` that
gives the same results.

## Layout

```
run_all.ps1, RUN_STATA.bat, run_all_stata.do   start the model
code/1_data_preparation ... code/6_results     the six stages, scripts numbered in run order
code_stata/                                    Stata version of stages 2-6
code/tools/extract_nfs_subset.do               keeps only the NFS variables the model uses
config/                                        model settings and variable registers
docs/                                          data requirements, prices, methane method
```

`code/README.md` lists every script. `data/`, `outputs/` and `logs/` are created when the model
runs.

## Data

The NFS microdata are confidential (Teagasc) and are **not** included. This repository holds
code and settings only: no data, farm-level files or results.

## Licence

GNU General Public License v3.0 (see `LICENSE`). The NFS data are not covered and remain under
Teagasc terms.

Part of a set of strategic foresight models for Irish agriculture; see
[my profile](https://github.com/ElvisKwameOfori123).
