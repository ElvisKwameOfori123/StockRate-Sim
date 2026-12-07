* Native Stata19 CRE automatically computes estimation-sample means.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
set more off
args root
if `"`root'"'=="" local root "."
capture log close _all
log using "`root'/logs/stata/03_panel_estimators.log", text replace
import delimited using "`root'/outputs/models/estimator_comparison_jobs.csv", varnames(1) clear
local njobs=_N
assert `njobs'==6
local systems
local targets
local forms
forvalues i=1/`njobs' {
    local systems `systems' `=farm_system_h[`i']'
    local targets `targets' `=target[`i']'
    local forms `forms' `=form[`i']'
}
tempname cp dp
tempfile coefs diagnostic
postfile `cp' str6 farm_system_h str8 target str10 form str4 estimator str80 parameter ///
    double coefficient double se_cluster using "`coefs'", replace
postfile `dp' str6 farm_system_h str8 target str10 form str4 estimator long n long farms ///
    double mundlak_chi2 double mundlak_df double mundlak_p using "`diagnostic'", replace
use "`root'/data/processed/nfs_estimator_comparison_v0_8.dta", clear
forvalues i=1/`njobs' {
    local system : word `i' of `systems'
    local target : word `i' of `targets'
    local form : word `i' of `forms'
    preserve
    keep if cmp_sample==1 & farm_system_h=="`system'"
    xtset farm_id year
    local x econ_ln_sr econ_ln_pasture econ_asinh_other
    if "`form'"=="quadratic" local x `x' econ_ln_sr2
    forvalues y=2001/2024 {
        local x `x' econ_y`y'
    }
    foreach estimator in FE RE CRE FD {
        local mc=.
        local md=.
        local mp=.
        if "`estimator'"=="FE" quietly xtreg econ_ln_`target' `x', fe vce(cluster farm_id)
        if "`estimator'"=="RE" quietly xtreg econ_ln_`target' `x', re vce(cluster farm_id)
        if "`estimator'"=="CRE" {
            noisily xtreg econ_ln_`target' `x', cre vce(cluster farm_id)
            local mc=e(chi2_mundlak)
            local md=e(df_mundlak)
            local mp=e(p_mundlak)
        }
        if "`estimator'"=="FD" quietly regress D.econ_ln_`target' D.(`x'), noconstant vce(cluster farm_id)
        local n=e(N)
        local nf=e(N_g)
        if "`estimator'"=="FD" local nf=e(N_clust)
        estimates save "`root'/outputs/models/compare_`system'_`target'_`estimator'.ster", replace
        matrix bb=e(b)
        local params : colfullnames bb
        foreach term of local params {
            post `cp' ("`system'") ("`target'") ("`form'") ("`estimator'") ("`term'") (_b[`term']) (_se[`term'])
        }
        post `dp' ("`system'") ("`target'") ("`form'") ("`estimator'") (`n') (`nf') (`mc') (`md') (`mp')
    }
    restore
}
postclose `cp'
postclose `dp'
use "`coefs'", clear
export delimited using "`root'/outputs/models/panel_estimator_coefficients.csv", replace
use "`diagnostic'", clear
export delimited using "`root'/outputs/tables/panel_estimator_diagnostics.csv", replace
display as result "PANEL_ESTIMATORS_COMPLETE"
log close
