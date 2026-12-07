* Stata version of code/4_behaviour/07_fit_diagnostics.py (same output file).
* In-sample fit of the selected behavioural models: McFadden pseudo-R2 against a uniform choice
* over the J alternatives (ll_null = n ln(1/J), not Stata's null), mean probability of the
* observed choice, and hit rate. The refit is checked against extension_clogit_coefficients.csv.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
do code_stata/4_behaviour/validation_tools.do
capture log close _all
log using "logs/stata/07_fit_diagnostics.log", text replace

local core inc kdn2 kup2 hdn hup
local terms_base `core'
local terms_L `core' dhrs
local terms_LI `core' dhrs inc_dhrs
local terms_C `core' kdn2_cap kup2_cap
local terms_LC `core' dhrs kdn2_cap kup2_cap
mata: D = invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " ")

import delimited using "outputs/behaviour_v1/extension_clogit_coefficients.csv", clear varnames(1) asdouble stringcols(1/3)
tempfile stata
save "`stata'"

tempname pp
tempfile result
postfile `pp' str6 farm_system_h str16 system str6 model double cases double alternatives double ll_model ///
    double ll_python double ll_null_uniform double mcfadden_r2 double mean_p_observed ///
    double geomean_p_observed double uniform_p double hit_rate using "`result'", replace
foreach s in SO1 SO2A SO2B {
    local name = cond("`s'" == "SO1", "Dairy", cond("`s'" == "SO2A", "Cattle rearing", "Cattle other"))
    mata: st_local("m", srs_jget(D, "`s'"))
    use "`stata'", clear
    keep if farm_system_h == "`s'" & model == "`m'"
    local ll_stata = ll[1]
    use "data/processed/behaviour_v1/bh_extension.dta", clear
    keep if farm_system_h == "`s'"
    srs_cl_fit, terms(`terms_`m'') timing(year)
    local ll = CL_ll
    assert abs(`ll' - `ll_stata') < 0.5
    srs_cl_apply
    by case_id: egen double _pmax = max(_p)
    by case_id: generate int _J = _N
    * hit: the observed alternative has the highest probability (first one on ties)
    by case_id: generate byte _first = sum(_p == _pmax) == 1 & _p == _pmax
    generate byte _hit = _first & chosen == 1
    keep if chosen == 1
    local n = _N
    local J = _J[1]
    quietly summarize _p
    local pobs = r(mean)
    quietly summarize _hit
    local hit = r(mean)
    local null = `n' * ln(1 / `J')
    post `pp' ("`s'") ("`name'") ("`m'") (`n') (`J') (`ll_stata') (`ll') (`null') (1 - `ll_stata' / `null') ///
        (`pobs') (exp(`ll_stata' / `n')) (1 / `J') (`hit')
}
postclose `pp'
use "`result'", clear
list, noobs
export delimited using "outputs/behaviour_v1/fit_diagnostics.csv", replace
display as result "FIT_DIAGNOSTICS_COMPLETE"
log close
