* Stata version of code/4_behaviour/10_collinearity.py (same output file).
* Collinearity of the selected behavioural models (Supplementary Table S27). Regressors are
* demeaned within case (the conditional logit uses only within-case variation); reports the
* variance inflation factors, the largest VIF of the year-specific k terms, and the condition
* index of the standardised regressor covariance.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/10_collinearity.log", text replace

local terms_L inc dhrs kdn2 kup2 hdn hup
local terms_C inc kdn2 kup2 kdn2_cap kup2_cap hdn hup
mata: D = invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " ")

tempname pp
tempfile result
postfile `pp' str6 farm_system_h str16 system str20 term double vif using "`result'", replace
foreach s in SO1 SO2A SO2B {
    local name = cond("`s'" == "SO1", "Dairy", cond("`s'" == "SO2A", "Cattle rearing", "Cattle other"))
    mata: st_local("m", srs_jget(D, "`s'"))
    use "data/processed/behaviour_v1/bh_extension.dta", clear
    keep if farm_system_h == "`s'"
    local terms `terms_`m''
    quietly levelsof year, local(years)
    local cols `terms'
    foreach y of local years {
        generate double k_`y' = k * (year == `y')
        local cols `cols' k_`y'
    }
    * demean within case; drop columns without variation
    local keep ""
    foreach c of local cols {
        by case_id, sort: egen double _m = mean(`c')
        generate double w_`c' = `c' - _m
        drop _m
        quietly summarize w_`c'
        if r(sd) > 0 local keep `keep' `c'
    }
    local wk ""
    foreach c of local keep {
        local wk `wk' w_`c'
    }
    mata: W = st_data(., tokens("`wk'")); ///
        R = correlation(W); vif = diagonal(invsym(R)); ///
        ev = symeigenvalues(R); ///
        st_matrix("VIF", vif'); st_numscalar("CI", sqrt(max(ev) / min(ev)))
    local i 0
    local maxk .
    foreach c of local keep {
        local ++i
        local v = VIF[1, `i']
        if substr("`c'", 1, 2) == "k_" local maxk = max(`v', cond(`maxk' == ., `v', `maxk'))
        local vif_`c' = `v'
    }
    foreach t of local terms {
        post `pp' ("`s'") ("`name'") ("`t'") (`vif_`t'')
    }
    post `pp' ("`s'") ("`name'") ("max_year_k") (`maxk')
    post `pp' ("`s'") ("`name'") ("condition_index") (CI)
}
postclose `pp'
use "`result'", clear
list, noobs
export delimited using "outputs/behaviour_v1/collinearity_vif.csv", replace
display as result "COLLINEARITY_COMPLETE"
log close
