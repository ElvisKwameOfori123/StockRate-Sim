* Stata version of code/4_behaviour/06_main_model_selection.py (same output files).
* Validates the leisure (L, LI) and capital (C, LC) extensions against the base model.
* Adoption rule, fixed in advance: an extension replaces the base model in a system only if it
* improves both held-out-farm and 2022-2024 backcast mean log-likelihood. Also reports the
* implied value of farm time (EUR/hour).
* Optional argument: a file with Python's farm folds, to reproduce the Python run exactly.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
args python_folds
do code_stata/common.do
srs_random_file python_folds "`python_folds'" folds_06_main_model_selection.csv
do code_stata/4_behaviour/validation_tools.do
capture log close _all
log using "logs/stata/06_main_model_selection.log", text replace

local out "outputs/behaviour_v1"
local seed 20261031
local folds 5
local last 2021
local core inc kdn2 kup2 hdn hup
local models base L LI C LC
local terms_base `core'
local terms_L `core' dhrs
local terms_LI `core' dhrs inc_dhrs
local terms_C `core' kdn2_cap kup2_cap
local terms_LC `core' dhrs kdn2_cap kup2_cap

import delimited using "`out'/extension_clogit_coefficients.csv", clear varnames(1) asdouble stringcols(1/3)
replace term = subinstr(term, "chosen:", "", 1)
replace term = ustrregexrf(term, "^([0-9]+)b\.", "$1.")
tempfile stata
save "`stata'"

tempname rp vl vt
tempfile rep val value
postfile `rp' str6 farm_system_h str6 model double python_ll double stata_ll double max_abs_coef_diff using "`rep'", replace
postfile `vl' str6 farm_system_h str6 model str20 exercise double cases double mean_loglik double uniform_loglik ///
    double rmse_lu double rmse_lu_unchanged double brier_contract double brier_contract_train_freq ///
    double predicted_contract_share double observed_contract_share double predicted_within_5pct ///
    double observed_within_5pct using "`val'", replace
postfile `vt' str6 farm_system_h str6 model double income_coef double hours_coef ///
    double value_of_time using "`value'", replace

set rng mt64
set seed `seed'
foreach s in SO1 SO2A SO2B {
    use "data/processed/behaviour_v1/bh_extension.dta", clear
    keep if farm_system_h == "`s'"
    tempfile ds
    save "`ds'"
    foreach m of local models {
        use "`ds'", clear
        srs_cl_fit, terms(`terms_`m'') timing(year)
        preserve
        use "`stata'", clear
        keep if farm_system_h == "`s'" & model == "`m'"
        local sll = ll[1]
        local maxdiff 0
        forvalues r = 1/`=_N' {
            local t = term[`r']
            if strpos("`t'", ".year#c.k") local mine = CL_by_`=substr("`t'", 1, 4)'
            else local mine = CL_b_`t'
            local maxdiff = max(`maxdiff', abs(`mine' - b[`r']))
        }
        restore
        post `rp' ("`s'") ("`m'") (CL_ll) (`sll') (`maxdiff')
        if inlist("`m'", "L", "LC") {
            local vot .
            if CL_b_inc > 0 local vot = -CL_b_dhrs / CL_b_inc
            post `vt' ("`s'") ("`m'") (CL_b_inc) (CL_b_dhrs) (`vot')
        }
    }
    use "`ds'", clear
    if "`python_folds'" != "" srs_folds, system(`s') folds(`folds') file("`python_folds'")
    else srs_folds, system(`s') folds(`folds')
    foreach m of local models {
        foreach ex in held_out_farms backcast_2022_2024 {
            srs_validate, handle(`vl') system(`s') model(`m') terms(`terms_`m'') timing(year) ///
                folds(`folds') last(`last') exercise(`ex')
        }
    }
}
postclose `rp'
postclose `vl'
postclose `vt'
use "`val'", clear
srs_export using "`out'/extension_validation.csv", names(brier_contract_train_freq brier_contract_training_frequency)
* adoption: L, C or LC must beat the base model in both exercises; best held-out fit wins
local adopted ""
foreach s in SO1 SO2A SO2B {
    local best base
    local best_h .
    foreach m in L C LC {
        local better 1
        foreach ex in held_out_farms backcast_2022_2024 {
            quietly summarize mean_loglik if farm_system_h == "`s'" & model == "base" & exercise == "`ex'"
            local b = r(mean)
            quietly summarize mean_loglik if farm_system_h == "`s'" & model == "`m'" & exercise == "`ex'"
            if !(r(mean) > `b') local better 0
        }
        if `better' {
            quietly summarize mean_loglik if farm_system_h == "`s'" & model == "`m'" & exercise == "held_out_farms"
            if `best_h' == . | r(mean) > `best_h' {
                local best `m'
                local best_h = r(mean)
            }
        }
    }
    local adopted `"`adopted'`=cond(`"`adopted'"' == "", "", ", ")'"`s'": "`best'""'
}
use "`rep'", clear
export delimited using "`out'/extension_reproduction.csv", replace
quietly summarize max_abs_coef_diff
mata: st_local("maxc", srs_num(st_numscalar("r(max)")))
use "`value'", clear
srs_export using "`out'/extension_value_of_time.csv", names(value_of_time implied_value_of_farm_time_eur_per_hour)
tempname fh
file open `fh' using "`out'/extension_decision.json", write text replace
file write `fh' "{" _n ///
    `"  "rule": "adopt only if both held-out-farm and 2022-2024 backcast mean log-likelihood improve; LI reported as a check only","' _n ///
    `"  "adopted": {`adopted'},"' _n `"  "max_coef_diff": `maxc'"' _n "}" _n
file close `fh'
display as result `"Adopted: `adopted'"'
display as result "MAIN_MODEL_SELECTION_COMPLETE"
log close
