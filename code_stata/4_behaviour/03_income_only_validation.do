* Stata version of code/4_behaviour/03_income_only_validation.py (same output files).
* Refits the income-only conditional logits (checking them against 02_income_only_model.do),
* validates them on held-out farms (5 farm folds) and as a 2022-2024 backcast from a
* 2015-2021 fit, and reports interpretable quantities in EUR.
*
* Farm folds: Stata's generator (seed from config) by default. To reproduce the Python run
* exactly, pass a file with Python's folds (columns system, farm_id, fold).
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
args python_folds
do code_stata/common.do
srs_random_file python_folds "`python_folds'" folds_03_income_only_validation.csv
do code_stata/4_behaviour/validation_tools.do
capture log close _all
log using "logs/stata/03_income_only_validation.log", text replace

local out "outputs/behaviour_v1"
local seed 20261031
local folds 5
local last 2021
local tax 100
mata: cfg = invtokens(cat("config/behaviour_v1.json")', " ")
mata: st_local("cfg_seed", srs_jget(cfg, "seed")); st_local("cfg_tax", srs_jget(cfg, "reporting_tax_eur_per_lu"))
assert `cfg_seed' == `seed' & `cfg_tax' == `tax'

local core inc kdn2 kup2 hdn hup
local models A_hurdle B_hurdle_trend A_no_hurdle A_frictions_only
local terms_A_hurdle `core'
local timing_A_hurdle year
local terms_B_hurdle_trend `core'
local timing_B_hurdle_trend trend
local terms_A_no_hurdle inc kdn2 kup2
local timing_A_no_hurdle year
local terms_A_frictions_only kdn2 kup2 hdn hup
local timing_A_frictions_only year

* Stata coefficients from 02_income_only_model.do
import delimited using "`out'/stata_clogit_coefficients.csv", clear varnames(1) asdouble stringcols(1/5)
keep if variant == "main_J20" & sample == "main"
replace term = subinstr(term, "chosen:", "", 1)
replace term = ustrregexrf(term, "^([0-9]+)b\.", "$1.")
tempfile stata
save "`stata'"

use "data/processed/behaviour_v1/bh_main_J20.dta", clear
keep if sample_main == 1
tempfile main
save "`main'"

tempname rp vl sm
tempfile rep val summ
postfile `rp' str6 farm_system_h str24 model double python_ll double stata_ll double max_abs_coef_diff ///
    str5 converged using "`rep'", replace
postfile `vl' str6 farm_system_h str24 model str20 exercise double cases double mean_loglik double uniform_loglik ///
    double rmse_lu double rmse_lu_unchanged double brier_contract double brier_contract_train_freq ///
    double predicted_contract_share double observed_contract_share double predicted_within_5pct ///
    double observed_within_5pct using "`val'", replace
postfile `sm' str6 farm_system_h str24 model double cases double income_coef_per_eur100_per_lu ///
    double contraction_k2 double expansion_k2 double hurdle_contract double hurdle_expand ///
    double herd_resp_pct double money_cut ///
    double money_expand using "`summ'", replace

set rng mt64
set seed `seed'
foreach s in SO1 SO2A SO2B {
    use "`main'", clear
    keep if farm_system_h == "`s'"
    tempfile ds
    save "`ds'"
    * full fits, checked against the Stata estimates of 02_income_only_model.do
    foreach m of local models {
        use "`ds'", clear
        srs_cl_fit, terms(`terms_`m'') timing(`timing_`m'')
        foreach v in ll converged {
            scalar full_`v'_`m' = CL_`v'
        }
        foreach t of local terms_`m' {
            scalar full_`t'_`m' = CL_b_`t'
        }
        preserve
        use "`stata'", clear
        keep if farm_system_h == "`s'" & model == "`m'"
        local sll = ll[1]
        local maxdiff 0
        forvalues r = 1/`=_N' {
            local t = term[`r']
            local mine .
            if strpos("`t'", ".year#c.k") local mine = CL_by_`=substr("`t'", 1, 4)'
            else if "`t'" == "k" local mine = CL_b_k
            else if "`t'" == "c.k#c.trend" local mine = CL_b_ktrend
            else local mine = CL_b_`t'
            local maxdiff = max(`maxdiff', abs(`mine' - b[`r']))
        }
        restore
        post `rp' ("`s'") ("`m'") (CL_ll) (`sll') (`maxdiff') ("`=cond(CL_converged, "True", "False")'")
        if inlist("`m'", "A_hurdle", "B_hurdle_trend") {
            * interpretable quantities from the full main fit
            srs_cl_apply
            local beta = CL_b_inc
            generate double _v1 = _v - `beta' * `tax' * exp(k) / 100
            by case_id: egen double _m1 = max(_v1)
            by case_id: egen double _s1 = total(exp(_v1 - _m1))
            generate double _p1 = exp(_v1 - _m1) / _s1
            generate double h0 = lu0 * _p * exp(k)
            generate double h1 = lu0 * _p1 * exp(k)
            quietly summarize h0
            local herd0 = r(sum)
            quietly summarize h1
            local herd1 = r(sum)
            quietly levelsof case_id
            local n = r(r)
            local m_cut .
            local m_exp .
            if `beta' > 0 {
                local m_cut = -(CL_b_kdn2 * ln(.9)^2 + CL_b_hdn) / `beta' * 100
                local m_exp = -(CL_b_kup2 * ln(1.1)^2 + CL_b_hup) / `beta' * 100
            }
            post `sm' ("`s'") ("`m'") (`n') (`beta') (CL_b_kdn2) (CL_b_kup2) (CL_b_hdn) (CL_b_hup) ///
                ((`herd1' / `herd0' - 1) * 100) (`m_cut') (`m_exp')
        }
    }
    * held-out farms, then the 2022-2024 backcast
    use "`ds'", clear
    if "`python_folds'" != "" srs_folds, system(`s') folds(`folds') file("`python_folds'")
    else srs_folds, system(`s') folds(`folds')
    foreach ex in held_out_farms backcast_2022_2024 {
        foreach m of local models {
            srs_validate, handle(`vl') system(`s') model(`m') terms(`terms_`m'') timing(`timing_`m'') ///
                folds(`folds') last(`last') exercise(`ex')
        }
    }
}
postclose `rp'
postclose `vl'
postclose `sm'
use "`rep'", clear
export delimited using "`out'/python_stata_reproduction.csv", replace
generate byte _ok = converged == "True"
quietly summarize max_abs_coef_diff
local maxc = r(max)
generate double _lld = abs(python_ll - stata_ll)
quietly summarize _lld
local maxl = r(max)
quietly summarize _ok
local allc = cond(r(min) == 1, "true", "false")
use "`val'", clear
srs_export using "`out'/validation.csv", names(brier_contract_train_freq brier_contract_training_frequency)
use "`summ'", clear
srs_export using "`out'/interpretable_summary.csv", names(herd_resp_pct one_year_herd_response_pct_to_eur100_per_lu ///
    money_cut money_equivalent_friction_cut_10pct_eur_per_lu money_expand money_equivalent_friction_expand_10pct_eur_per_lu)
mata: st_local("maxc", srs_num(`maxc')); st_local("maxl", srs_num(`maxl'))
tempname fh
file open `fh' using "outputs/checks/income_only_validation_audit.json", write text replace
file write `fh' "{" _n `"  "max_coef_diff": `maxc',"' _n `"  "max_ll_diff": `maxl',"' _n ///
    `"  "all_converged": `allc'"' _n "}" _n
file close `fh'
display as result "INCOME_ONLY_VALIDATION_COMPLETE"
log close
