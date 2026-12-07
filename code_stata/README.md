# Stata version of stages 2–6

Every Python step of stages 2–6 has a Stata `.do` file here with the same name and number. Each
one reads the same inputs and writes the same output files as the Python script it replaces, so
the two can be swapped step by step. Stage 1 (data preparation) and the figures
(`code/6_results/01_figures.py`) stay in Python. The Stata steps that were already in Stata
(`code/2_regressions/03`, `04`, `06` and `code/4_behaviour/02`, `05`, `09`) are shared by both.

Run the whole model with the Stata versions:

```powershell
.\run_all.ps1 -Engine stata                     # stage 1 in Python, stages 2-6 in Stata
.\run_all.ps1 -Engine stata -From regressions   # Stata only, from the prepared data in data/processed
```

Without Python the figures step is skipped and the existing figures in `outputs/figures_v2/` are kept.

or one step by hand in Stata, from the project folder:

```stata
cd "<path to the project folder>"
do code_stata/3_alternatives/01_choice_sets.do
```

| Folder | Stata files |
|---|---|
| `common.do` | Shared helpers: file hashes, pandas-style percentiles, JSON reading, CSV writing, Python number formats |
| `2_regressions/` | `01_functional_forms`, `02_estimator_data`, `05_select_cre_models`, `07_intra_class_correlation` |
| `3_alternatives/` | `01_choice_sets` |
| `4_behaviour/` | `01_behaviour_data`, `03_income_only_validation`, `04_main_model_data`, `06_main_model_selection`, `07_fit_diagnostics`, `08_taste_shifters`, `10_collinearity`; shared validation programs in `validation_tools.do` |
| `5_policy/` | `policy_engine.do` (the simulation engine, in Mata), `01_policy_simulation`, `02_robustness` (`quick` or `draws [n]`), `03_income_only_comparison`, `04_policy_design` |
| `6_results/` | `02_tables`, `03_supplement_tables`, `04_distribution_tables`; shared reading tools in `table_tools.do` |

## Random numbers

Four steps use random numbers: the herd-size points in the choice sets (step 20), the farm folds
of the validation (steps 23, 26, 28), and the particle check and parameter draws of the
robustness step (steps 32–33). Stata and Python use different random-number generators, so with
the same seed they draw different numbers. These steps therefore read the Python run's random
numbers from `<inputs>/python_random/` by default, and the Stata version reproduces the Python
results. Give the step the argument `stata` (or remove that folder) to draw fresh numbers with
Stata's own generator from the same seeds; the results are then statistically equivalent but not
identical to the last digit, and every later step inherits that small difference. The stored
numbers belong to the current data: if the input data change, use `stata`.

## How the Stata version was checked

Each Stata file was run on its own against the Python results of the same inputs and every
output file was compared number by number:

- Data steps and regressions (stages 2–3, steps 21, 24, 27, 30): identical to at least 9
  significant digits.
- Validation steps (23, 26, 28): agree to 4 or more significant digits. Python fits the
  conditional logit with its own optimiser, Stata uses `clogit`, which converges more tightly.
- Policy engine and tables: identical to the Python results. Every paper and supplementary table
  matches character for character, and a run from empty folders reproduces them.

File hashes recorded in the check files differ where a hashed file was itself written by Stata
(Stata lays the text out differently); the numbers in those files are the same.
