# Scripts, in run order

`run_all.ps1` (project root) runs these in this order. Each script reads only what earlier steps wrote.

## 1. Data preparation (`1_data_preparation`)

| Script | Does |
|---|---|
| 01_prepare_panel.py | Read the NFS panel (read only), rename variables (config/variable_crosswalk.csv), attach the CSO CPI |
| 02_farm_accounts.py | Farm accounts and observed year-to-year herd adjustment |
| 03_model_foundation.py | Accounts, livestock inventory and modelling inputs per farm-year |
| 04_methane_annex_mapping.py | Map NFS livestock categories to the national inventory annex |
| 05_farm_methane.py | Farm bovine methane from inventory factors |
| 06_methane_factor_tables.py | Parse and check the annex emission-factor tables |
| 07_fetch_official_sources.py | Download and cache public CSO and EPA sources |
| 08_prices_and_cpi.py | CSO CPI and agricultural price indices 2000–2024 (milk, cattle) |
| 09_official_methane_factors.py | Full-precision official factors; reproduce national cattle methane |
| 10_methane_basis.py | Check EPA tables behind the methane basis |
| 11_economic_variables.py | Real 2024 EUR output, costs, income, hours and capital per farm-year |
| 12_regression_sample.py | Regression sample and distributions |
| checks/ | Independent Stata re-computations and reports for the steps above (run `checks/run_stata_checks.do` on demand) |

## 2. Regressions (`2_regressions`)

| Script | Does |
|---|---|
| 01_functional_forms.py | Choose linear or quadratic stocking-rate form per equation |
| 02_estimator_data.py | Common estimation samples and Mundlak means |
| 03_panel_estimators.do | CRE, FE, RE and FD estimates (Stata) |
| 04_cre_coefficients.do | Export CRE and FE coefficients and covariances (Stata) |
| 05_select_cre_models.py | Selected CRE equations and elasticity intervals |
| 06_hours_equation.do | Within-farm response of the principal farmer's hours to stocking rate (Stata) |
| 07_intra_class_correlation.py | Share of residual variance due to persistent farm effects |

## 3. Alternatives (`3_alternatives`)

| Script | Does |
|---|---|
| 01_choice_sets.py | 20 herd-size alternatives per farm-year with income and methane |

## 4. Behaviour (`4_behaviour`)

| Script | Does |
|---|---|
| 01_behaviour_data.py | Behaviour variables on the choice sets |
| 02_income_only_model.do | Income-only conditional logit (comparison model, Stata) |
| 03_income_only_validation.py | Reproduce the Stata model, held-out and backcast validation |
| 04_main_model_data.py | Add hours and capital terms |
| 05_main_model_hours_capital.do | Main model: income + hours + capital-dependent resistance (Stata) |
| 06_main_model_selection.py | Select terms per system on held-out and backcast fit |
| 07_fit_diagnostics.py | McFadden pseudo-R² and hit rates |
| 08_taste_shifters.py | Holder and farm characteristics interacted with income and resistance (targeting only, not in policy runs) |
| 09_iia_test.do | Hausman–McFadden IIA tests on restricted choice sets, farm-clustered (Stata) |
| 10_collinearity.py | Within-choice-set variance inflation factors and condition index |

## 5. Policy (`5_policy`)

| Script | Does |
|---|---|
| 01_policy_simulation.py | BAU, LU tax, LU cap-and-trade, methane comparisons, HalfD |
| 02_robustness.py | `quick`: specification variants; `draws N`: parameter draws |
| 03_income_only_comparison.py | Headline instruments under the income-only model |
| 04_policy_design.py | Revenue, real cost versus transfers, allowance trade |

## 6. Results (`6_results`)

| Script | Does |
|---|---|
| 01_figures.py | Paper and supplement figures |
| 02_tables.py | Paper tables |
| 03_supplement_tables.py | Supplement tables |
| 04_distribution_tables.py | Within-system distribution of income changes and trade |

Shared: `common.py` (paths, settings) and `policy_engine.py` (simulation engine).
