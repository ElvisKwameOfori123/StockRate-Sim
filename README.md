# StockRate-Sim

**Testing market instruments for destocking before they are used.**

A farm-level behavioural microsimulation model for designing market instruments that induce livestock destocking.

StockRate-Sim combines economic relationships estimated from the Teagasc National Farm Survey (NFS, 2000–2024) with adjustment preferences inferred from historical stocking-rate decisions. It simulates how dairy, cattle-rearing and cattle-other farms would respond over 2025–2030 to a livestock-unit (LU) tax and to a tradable cap on livestock units, and reports herd reductions, allowance prices and trade, farm-income incidence and government revenue. Bovine methane is reported as a consequence of destocking; methane-based obligations are included as a comparison.

## In foresight terms

Foresight stress-tests plans against possible futures before committing to them. StockRate-Sim does
this for two instruments, a livestock-unit tax and a tradable livestock cap. It asks how farms, with
the preferences revealed in 25 years of their own stocking decisions, might respond over 2025–2030;
who would bear the cost; what allowances would trade at; and what government would raise. Design
choices (auctioned or grandfathered permits, revenue kept or recycled) can be compared in advance,
and the farms an instrument would reach hardest are flagged early. Results are conditional
simulations, not forecasts.

## What it can be used for

- Comparing a livestock-unit tax with a tradable cap before either is introduced.
- Testing design choices: auctioned or free permits, revenue kept or returned to farmers.
- Seeing which farm types lose most income, and which farms cut herds first.
- Estimating permit prices, government revenue and the methane that follows from herd cuts.

## Part of a strategic foresight system

This model is one of my strategic foresight models for Irish agriculture, each answering one part of the question of how the sector can change. See [my profile](https://github.com/ElvisKwameOfori123) for how they fit together.

## The model in six stages

| Stage | Folder | What it does |
|---|---|---|
| 1. Data preparation | `code/1_data_preparation` | NFS panel, CPI and deflators (real 2024 EUR), official milk and beef prices, farm bovine methane from inventory factors, regression sample |
| 2. Regressions | `code/2_regressions` | Mundlak CRE equations for livestock output and direct costs against stocking rate (FE, RE, FD as comparisons); hours equation; intra-class correlation |
| 3. Alternatives | `code/3_alternatives` | 20 herd-size alternatives per farm-year (0.5–2.0 × last year's herd) with output, costs, family farm income and methane |
| 4. Behaviour | `code/4_behaviour` | Conditional logit. Main model: income + principal farmer's hours (dairy) and capital-dependent resistance (cattle); income-only model as comparison; fit; taste shifters (targeting only) |
| 5. Policy | `code/5_policy` | BAU 2025–2030; LU tax and LU cap-and-trade (auctioned or grandfathered); revenue retained or recycled; methane comparisons; robustness and 100 parameter draws |
| 6. Results | `code/6_results` | Paper and supplement figures and tables |

`code/README.md` gives one line per script.

## Run it

Requires the input files in `inputs/` (the confidential NFS panel and public CSO and EPA sources; see `docs/DATA_REQUIREMENTS.md`), Python 3.12 with `requirements.txt`, and Stata 16 or newer. From PowerShell in the project root:

```powershell
.\run_all.ps1                          # all six stages
.\run_all.ps1 -From behaviour          # stages 4-6 (earlier outputs must exist)
.\run_all.ps1 -From data -To data      # data preparation only
.\run_all.ps1 -Draws 0                 # skip the ~2 h parameter draws
.\run_all.ps1 -Engine stata            # stages 2-6 with the Stata versions in code_stata/
.\run_all.ps1 -Engine stata -From regressions   # Stata only, from prepared data (no Python)
```

The Stata-only run can also be started by double-clicking `RUN_STATA.bat`, or inside Stata with `do run_all_stata.do`. Stage 1 and the figures stay in Python.

Logs go to `logs/python/` and `logs/stata/`. Model settings: `config/choice_set_v1.json`, `config/behaviour_v1.json`, `config/policy_v2.json`; input locations: `config/project.json` (or an ignored `config/local.json`).

## Layout

```
run_all.ps1                      runs the model, stage by stage
code/1_ ... code/6_              scripts, numbered in run order
code/1_data_preparation/checks   independent Stata/Python checks of the prepared data (run on demand)
code/common.py                   shared paths and settings
code/policy_engine.py            policy simulation engine used by stages 5 and 6
code/tools/extract_nfs_subset.do keeps only the NFS variables the model uses
code_stata/                      Stata version of every Python step of stages 2-6, same outputs (see code_stata/README.md)
RUN_STATA.bat, run_all_stata.do  start the Stata-only run
config/                          data paths, variable registers and model settings
docs/                            data requirements, prices and deflators, methane mapping, variable definitions
```

`data/`, `outputs/` and `logs/` are created locally when the model runs. They, and `inputs/`, are not part of the repository.

## Data

NFS microdata are confidential and are **not** included. The repository holds code and settings only; no data, farm-level files or results are distributed.

## Licence

GNU General Public License v3.0. See `LICENSE`. The NFS data are not covered: they remain under Teagasc terms.
