# Data requirements

StockRate-Sim needs one confidential input and a set of public inputs. No farm-level data are distributed with the code.

## 1. Teagasc National Farm Survey panel (confidential)

- **File:** the harmonised NFS panel 2000–2024 (`NFS_2000_2024_harmonised_nfs_so_h14_v1.0_PANEL.dta`), 25,448 farm-years and 3,217 farms.
- **Access:** under the Teagasc NFS / ISSDA data-access conditions. The model is designed to run only where those permissions apply.
- **Location:** place it at `data/raw/` (the default in `config/project.json`), or create an ignored `config/local.json` with `{"source_panel": "<full path>"}` to point to your own copy. The source file is read only and never modified.
- **Contents used:** farm and year identifiers, farm system (dairy, cattle rearing, cattle other), bovine livestock by category, pasture and UAA, livestock gross output and direct costs, overheads, family farm income, supports, hours worked by the principal owner/manager, labour units, and buildings and machinery capital stocks. `config/variable_crosswalk.csv` lists every source field and its analysis name; `config/foundation_variable_register.csv` and `config/economic_variable_register.csv` define the derived fields.

## 2. Public inputs (in `data/external/`, fetched or transcribed by Step 1)

| Input | Source | Used for |
|---|---|---|
| CPI and agricultural price indices, 2000–2024 | CSO (CPA01 and agricultural price tables) | Real 2024 euros; price checks |
| Bovine CH4 emission factors (enteric and manure) | EPA National Inventory (2026 submission, annex factors) | Farm methane per LU |
| National cattle activity data | EPA / IIR 2026 | Reproduction of national methane totals |

`config/input_contracts.json` specifies the required columns and rules for each public table.

Source files that sit in `data/external/` rather than being fetched:

- `official_downloads/Annex-E-IE-IIR-2026.xlsx` and `official_downloads/IIR2026_annex_{enteric,manure}_CH4_factors.txt`
  (EPA IIR 2026 Annex E and the annex methane factor tables, as supplied). Their checksums are recorded in
  `outputs/audit/annex_e_review.json` and `outputs/audit/factor_table_crosscheck.json`.

The variable names, labels and units first taken from the IFT BioSim register are kept in
`config/variable_crosswalk.csv`, and the CPI is CSO CPA01, so no IFT BioSim file is needed.

## 3. Software

- Python 3.12 with `requirements.txt` (pandas, numpy, scipy, matplotlib, openpyxl, pypdf).
- Stata 19 (StataNow SE), used for the panel estimators, conditional logit and mixed logit. Set its path with `-StataExe` in `run_all.ps1` if it is not at `C:\Program Files\StataNow19\StataSE-64.exe`.

## 4. What is written where

| Folder | Contents | Shared? |
|---|---|---|
| `data/processed/` | Farm-level intermediate files, choice sets, behaviour data, farm-level policy results | Never (ignored by Git) |
| `outputs/` | Aggregate tables, figures, coefficients and checks | No (local only) |
| `logs/` | Python and Stata logs | No (ignored) |

Any file whose name contains `PRIVATE`, any `.dta` or `.ster` file and the whole `data/` folder are excluded by `.gitignore`.
