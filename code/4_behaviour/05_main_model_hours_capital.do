* Leisure and capital extension of the Step 4 model, on one common sample.
* base = main model A; L = + hours change; LI = + hours and income x hours
* (income-leisure interaction, as in the supervisor's labour-supply framework);
* C = capital shifts frictions; LC = hours + capital. Farm-clustered SEs.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
set more off
capture log close _all
log using "logs/stata/05_main_model_hours_capital.log", text replace

tempname pp
tempfile result
postfile `pp' str6 farm_system_h str12 model str40 term double b double se long farms double ll int converged using "`result'", replace

capture program drop store
program define store
    args pp system model
    tempname B V
    matrix `B'=e(b)
    matrix `V'=e(V)
    local names: colfullnames `B'
    local j=0
    foreach n of local names {
        local ++j
        post `pp' ("`system'") ("`model'") ("`n'") (`B'[1,`j']) (sqrt(`V'[`j',`j'])) (e(N_clust)) (e(ll)) (e(converged))
    }
end

local core "inc kdn2 kup2 hdn hup"
foreach system in SO1 SO2A SO2B {
    use "data/processed/behaviour_v1/bh_extension.dta", clear
    keep if farm_system_h=="`system'"
    quietly clogit chosen `core' i.year#c.k, group(case_id) vce(cluster farm_id)
    store `pp' `system' base
    quietly clogit chosen `core' dhrs i.year#c.k, group(case_id) vce(cluster farm_id)
    store `pp' `system' L
    quietly clogit chosen `core' dhrs inc_dhrs i.year#c.k, group(case_id) vce(cluster farm_id)
    store `pp' `system' LI
    quietly clogit chosen `core' kdn2_cap kup2_cap i.year#c.k, group(case_id) vce(cluster farm_id)
    store `pp' `system' C
    quietly clogit chosen `core' dhrs kdn2_cap kup2_cap i.year#c.k, group(case_id) vce(cluster farm_id)
    store `pp' `system' LC
}
postclose `pp'
use "`result'", clear
export delimited using "outputs/behaviour_v1/extension_clogit_coefficients.csv", replace
display as result "BEHAVIOUR_EXTENSION_COMPLETE"
log close
