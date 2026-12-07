# Data requirements

StockRate-Sim needs one confidential input and a set of public inputs. No farm-level data are distributed with the code.

## 1. Teagasc National Farm Survey panel (confidential)

- **File:** the harmonised NFS panel 2000–2024 (`NFS_2000_2024_harmonised_nfs_so_h14_v1.0_PANEL.dta`), 25,448 farm-years and 3,217 farms.
- **Access:** under the Teagasc NFS / ISSDA data-access conditions. The model is designed to run only where those permissions apply.
- **Location:** `inputs/nfs/` (the default in `config/project.json`), or an ignored `config/local.json` with `{"source_panel": "<full path>"}` to point to your own copy. The source file is read only and never modified.
- **Contents used:** farm and year identifiers, farm system (dairy, cattle rearing, cattle other), bovine livestock by category, pasture and UAA, livestock gross output and direct costs, overheads, family farm income, supports, hours worked by the principal owner/manager, labour units, and buildings and machinery capital stocks. `config/variable_crosswalk.csv` lists every source field and its analysis name; `config/foundation_variable_register.csv` and `config/economic_variable_register.csv` define the derived fields.

## 2. Public inputs (in `inputs/`)

All files the model reads but does not make sit under one folder, `inputs/` (set by `inputs_folder` in
`config/project.json`; an absolute path in `config/local.json` overrides it).

| File under `inputs/` | Source | Used for |
|---|---|---|
| `nfs/NFS_2000_2024_harmonised_nfs_so_h14_v1.0_PANEL.dta` | Teagasc NFS (confidential, section 1) | The farm panel |
| `cso/pxstat/CPA01/CPA01.json` | CSO consumer price index | Real 2024 euros |
| `cso/pxstat/AHA01` … `AHA05/*.json` | CSO agricultural price indices | Milk and cattle prices, price checks |
| `epa/iir_2026/Annex-E-IE-IIR-2026.xlsx` | EPA Informative Inventory Report 2026, Annex E | Livestock populations |
| `epa/nid_2026/Annex-3.1-3.5-Ireland-NID-2026.zip` | EPA National Inventory Document 2026, annex | Full-precision CH4 factors |
| `epa/crt_2026/IRL-CRT-2026-V1.0.zip` | EPA Common Reporting Tables 2026 | National cattle methane check |
| `reports/epa/nid/EPA_2026_NID_Ireland_1990-2024.pdf` | EPA National Inventory Document 2026 | Factor cross-check against the printed tables |

Step `07_fetch_official_sources.py` hashes these files and downloads any public one that is missing.
The two annex methane factor tables as supplied (`IIR2026_annex_{enteric,manure}_CH4_factors.txt`) are
small public tables read from `config/official_tables/`, together with `cpi_official_verification.csv`.
They are not in the repository: transcribe them from the EPA inventory annex and the CSO CPI. `config/input_contracts.json` specifies the
required columns and rules for each public table.

The variable names, labels and units first taken from the IFT BioSim register are kept in
`config/variable_crosswalk.csv`, and the CPI is CSO CPA01, so no IFT BioSim file is needed.

## 3. Software

- Python 3.12 with `requirements.txt` (pandas, numpy, scipy, matplotlib, openpyxl, pypdf).
- Stata 16 or newer (developed on StataNow 19 SE), used for the panel estimators, conditional logit and mixed logit, and for the Stata version of stages 2-6. `run_all.ps1` finds it automatically; otherwise set its path with `-StataExe`.

## 4. What is written where

| Folder | Contents | Shared? |
|---|---|---|
| `data/processed/` | Farm-level intermediate files, choice sets, behaviour data, farm-level policy results | Never (ignored by Git) |
| `outputs/` | Aggregate tables, figures, coefficients and checks | No (local only) |
| `logs/` | Python and Stata logs | No (ignored) |

Any file whose name contains `PRIVATE`, any `.dta` or `.ster` file and the whole `data/` folder are excluded by `.gitignore`.
