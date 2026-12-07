* StockRate-Sim, all in Stata: stages 2-6 from the prepared data in data/processed.
* Needs Stata 16 or newer; Python is not needed; takes about 2 hours.
* In Stata, change to this folder first, then run this file:
*     cd "<the folder this file is in>"
*     do run_all_stata.do
* Each step writes its own log in logs/stata/. Stata stops at the first step that fails.
* The figures (drawn in Python) are not redrawn; the ones in outputs/figures_v2 are kept.

capture confirm file "code_stata/common.do"
if _rc {
    display as error "Change to the StockRate-Sim folder first:  cd " `"""' "<the folder of run_all_stata.do>" `"""'
    exit 601
}
capture mkdir "logs"
capture mkdir "logs/stata"

* Stage 2: regressions
do code_stata/2_regressions/01_functional_forms.do
do code_stata/2_regressions/02_estimator_data.do
do code/2_regressions/03_panel_estimators.do
do code/2_regressions/04_cre_coefficients.do
do code_stata/2_regressions/05_select_cre_models.do
do code/2_regressions/06_hours_equation.do
do code_stata/2_regressions/07_intra_class_correlation.do

* Stage 3: herd-size alternatives
do code_stata/3_alternatives/01_choice_sets.do

* Stage 4: behaviour
do code_stata/4_behaviour/01_behaviour_data.do
do code/4_behaviour/02_income_only_model.do
do code_stata/4_behaviour/03_income_only_validation.do
do code_stata/4_behaviour/04_main_model_data.do
do code/4_behaviour/05_main_model_hours_capital.do
do code_stata/4_behaviour/06_main_model_selection.do
do code_stata/4_behaviour/07_fit_diagnostics.do
do code_stata/4_behaviour/08_taste_shifters.do
do code/4_behaviour/09_iia_test.do
do code_stata/4_behaviour/10_collinearity.do

* Stage 5: policy (the 100 parameter draws take most of the time)
do code_stata/5_policy/01_policy_simulation.do
do code_stata/5_policy/02_robustness.do quick
do code_stata/5_policy/02_robustness.do draws 100
do code_stata/5_policy/03_income_only_comparison.do
do code_stata/5_policy/04_policy_design.do

* Stage 6: tables
do code_stata/6_results/02_tables.do
do code_stata/6_results/03_supplement_tables.do
do code_stata/6_results/04_distribution_tables.do

display as result "StockRate-Sim (Stata) run complete. Tables: outputs/tables_v2"
