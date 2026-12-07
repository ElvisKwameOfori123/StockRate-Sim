* Step 4: conditional logit over Step 3 herd-size alternatives (behaviour_v1).
* Income = FFI change per inherited LU (EUR 100); asymmetric squared frictions;
* fixed hurdles beyond +/-5%; A = year-specific k terms, B = k with linear trend.
* Systems are estimated separately; standard errors clustered by farm.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
set more off
capture log close _all
log using "logs/stata/02_income_only_model.log", text replace

tempname pp
tempfile result
postfile `pp' str6 farm_system_h str24 model str12 variant str12 sample str40 term double b double se ///
    long cases long farms double ll int converged using "`result'", replace

capture program drop store
program define store
    args pp system model variant sample
    tempname B V
    matrix `B'=e(b)
    matrix `V'=e(V)
    local names: colfullnames `B'
    local j=0
    foreach n of local names {
        local ++j
        post `pp' ("`system'") ("`model'") ("`variant'") ("`sample'") ("`n'") (`B'[1,`j']) (sqrt(`V'[`j',`j'])) ///
            (e(N_case)) (e(N_clust)) (e(ll)) (e(converged))
    }
end

local core "inc kdn2 kup2 hdn hup"
foreach system in SO1 SO2A SO2B {
    * Main sample, grid variants and support check.
    foreach variant in main_J20 J10 J40 narrow_J20 {
        use "data/processed/behaviour_v1/bh_`variant'.dta", clear
        keep if farm_system_h=="`system'" & sample_main==1
        quietly clogit chosen `core' i.year#c.k, group(case_id) vce(cluster farm_id)
        store `pp' `system' A_hurdle `variant' main
        if "`variant'"=="main_J20" {
            quietly clogit chosen `core' c.k c.k#c.trend, group(case_id) vce(cluster farm_id)
            store `pp' `system' B_hurdle_trend `variant' main
            quietly clogit chosen inc kdn2 kup2 i.year#c.k, group(case_id) vce(cluster farm_id)
            store `pp' `system' A_no_hurdle `variant' main
            quietly clogit chosen kdn2 kup2 hdn hup i.year#c.k, group(case_id) vce(cluster farm_id)
            store `pp' `system' A_frictions_only `variant' main
            preserve
            drop if outside_stage1_support==1 & chosen==0
            quietly clogit chosen `core' i.year#c.k, group(case_id) vce(cluster farm_id)
            store `pp' `system' A_hurdle_insupport `variant' main
            restore
        }
    }
    * Historical stability on the main grid.
    foreach sample in hist all {
        use "data/processed/behaviour_v1/bh_main_J20.dta", clear
        keep if farm_system_h=="`system'" & sample_`sample'==1
        quietly clogit chosen `core' i.year#c.k, group(case_id) vce(cluster farm_id)
        store `pp' `system' A_hurdle main_J20 `sample'
    }
}
postclose `pp'
use "`result'", clear
export delimited using "outputs/behaviour_v1/stata_clogit_coefficients.csv", replace

* IIA / heterogeneity check: normal random income coefficient (mixed logit).
tempname mm
tempfile mix
postfile `mm' str6 farm_system_h str40 term double b double se long cases double ll int converged using "`mix'", replace
foreach system in SO1 SO2A SO2B {
    use "data/processed/behaviour_v1/bh_main_J20.dta", clear
    keep if farm_system_h=="`system'" & sample_main==1
    cmset case_id alt
    capture noisily cmmixlogit chosen kdn2 kup2 hdn hup i.year#c.k, random(inc) noconstant vce(cluster farm_id)
    if _rc==0 {
        tempname B V
        matrix `B'=e(b)
        matrix `V'=e(V)
        local names: colfullnames `B'
        local j=0
        foreach n of local names {
            local ++j
            post `mm' ("`system'") ("`n'") (`B'[1,`j']) (sqrt(`V'[`j',`j'])) (e(N_case)) (e(ll)) (e(converged))
        }
    }
    else post `mm' ("`system'") ("failed rc=`=_rc'") (.) (.) (.) (.) (0)
}
postclose `mm'
use "`mix'", clear
export delimited using "outputs/behaviour_v1/stata_mixed_logit_income.csv", replace
display as result "BEHAVIOUR_CLOGIT_COMPLETE"
log close
