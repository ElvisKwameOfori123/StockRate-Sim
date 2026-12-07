* Hausman-McFadden tests of IIA for the selected behavioural models (Table 3; Supplementary Table S28).
* Full model: all 20 herd-change bands. Restricted model: a group of bands removed; cases whose
* observed choice lies in a removed band are excluded. Under IIA both estimators share a probability limit.
* Reported test: joint equality of all non-year coefficients using a farm-clustered covariance of the two
* estimators (suest). The classical statistic, which assumes an efficient full-set estimator, is kept for
* audit only: observations repeat within farms and the covariance difference need not be positive definite.
* Selected specifications as adopted in 06_main_model_selection (dairy: hours; cattle: capital interactions).
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
set more off
capture log close _all
log using "logs/stata/09_iia_test.log", text replace

tempname pp
tempfile result
postfile `pp' str6 farm_system_h str10 restriction int cases_full int cases_restricted int df_cluster ///
    double chi2_cluster double p_cluster int df_classical double chi2_classical double p_classical ///
    double income_full double income_restricted using "`result'", replace

foreach sys in SO1 SO2A SO2B {
    if "`sys'"=="SO1" local x "inc dhrs kdn2 kup2 hdn hup"
    else              local x "inc kdn2 kup2 kdn2_cap kup2_cap hdn hup"
    local kx: word count `x'
    foreach sub in noExpTail noConTail central12 alternate {
        use "data/processed/behaviour_v1/bh_extension.dta", clear
        keep if farm_system_h=="`sys'"
        * bands 1-20 are equally spaced in k over [ln 0.5, ln 2]
        gen byte keepalt = 1
        if "`sub'"=="noExpTail" replace keepalt = alt<=15                     // drop rises > 41%
        if "`sub'"=="noConTail" replace keepalt = alt>=6                      // drop cuts > 29%
        if "`sub'"=="central12" replace keepalt = inrange(alt,5,16)           // drop cuts > 34%, rises > 51%
        if "`sub'"=="alternate" replace keepalt = inrange(alt,9,12) | mod(alt,2)==1
        bysort case_id: egen byte chosen_kept = max(chosen*keepalt)
        gen byte inR = keepalt & chosen_kept

        quietly clogit chosen `x' i.year#c.k, group(case_id)
        estimates store F
        quietly tab case_id if e(sample)
        local nF = r(r)
        matrix bF = e(b)
        matrix VF = e(V)
        quietly clogit chosen `x' i.year#c.k if inR, group(case_id)
        estimates store R
        quietly tab case_id if e(sample)
        local nR = r(r)
        matrix bR = e(b)
        matrix VR = e(V)

        * classical statistic on the common non-year terms (audit only)
        matrix d = J(1,`kx',.)
        matrix D = J(`kx',`kx',.)
        forvalues i=1/`kx' {
            local vi: word `i' of `x'
            matrix d[1,`i'] = bR[1,colnumb(bR,"`vi'")] - bF[1,colnumb(bF,"`vi'")]
            forvalues j=1/`kx' {
                local vj: word `j' of `x'
                matrix D[`i',`j'] = VR[colnumb(bR,"`vi'"),colnumb(bR,"`vj'")] - VF[colnumb(bF,"`vi'"),colnumb(bF,"`vj'")]
            }
        }
        matrix Di = invsym(D)
        matrix H = d*Di*d'
        local chi2 = H[1,1]
        local df = rowsof(D) - diag0cnt(Di)
        local p = chi2tail(`df',`chi2')
        local incF = bF[1,colnumb(bF,"inc")]
        local incR = bR[1,colnumb(bR,"inc")]

        * reported statistic: farm-clustered joint test via suest
        quietly suest R F, vce(cluster farm_id)
        local first = 1
        foreach v of local x {
            if `first' quietly test [R_chosen]`v' = [F_chosen]`v'
            else quietly test [R_chosen]`v' = [F_chosen]`v', accumulate
            local first = 0
        }
        local chi2c = r(chi2)
        local dfc = r(df)
        local pc = r(p)

        post `pp' ("`sys'") ("`sub'") (`nF') (`nR') (`dfc') (`chi2c') (`pc') (`df') (`chi2') (`p') (`incF') (`incR')
        display as result "`sys' `sub': clustered chi2(`dfc')=" %7.2f `chi2c' " p=" %6.3f `pc' "  income " %6.3f `incF' " -> " %6.3f `incR'
    }
}
postclose `pp'
use "`result'", clear
export delimited using "outputs/behaviour_v1/iia_hausman_mcfadden.csv", replace
display as result "IIA_TEST_COMPLETE"
log close
