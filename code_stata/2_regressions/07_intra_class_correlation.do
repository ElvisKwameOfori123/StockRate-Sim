* Stata version of code/2_regressions/07_intra_class_correlation.py (same output file).
* Share of residual variance due to persistent farm effects in the six Stage 1 equations:
* rho = sigma_u^2 / (sigma_u^2 + sigma_e^2) from xtreg, fe (sample s1_a, farms with >= 2 years).
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/07_intra_class_correlation.log", text replace

import delimited using "outputs/models/panel_estimator_coefficients.csv", clear varnames(1) asdouble
tempfile ref result
save "`ref'"
tempname pp
postfile `pp' str6 farm_system_h str16 system str8 target double farm_years double farms ///
    double sigma_u double sigma_e double rho using "`result'", replace
foreach s in SO1 SO2A SO2B {
    local name = cond("`s'" == "SO1", "Dairy", cond("`s'" == "SO2A", "Cattle rearing", "Cattle other"))
    foreach t in output cost {
        local x econ_ln_sr
        if "`s'" == "SO1" | ("`s'" == "SO2A" & "`t'" == "output") local x `x' econ_ln_sr2
        local x `x' econ_ln_pasture econ_asinh_other
        use "data/processed/nfs_stage1_review.dta", clear
        keep if farm_system_h == "`s'" & s1_a == 1
        bysort farm_id: keep if _N >= 2
        xtset farm_id year
        quietly xtreg econ_ln_`t' `x' i.year, fe
        * sigma_u as Stata defines it: SD over observations of the estimated farm effects
        predict double u, u
        quietly summarize u
        local su = r(sd)
        local se = e(sigma_e)
        local b = _b[econ_ln_sr]
        local n = e(N)
        local g = e(N_g)
        preserve
        use "`ref'", clear
        keep if farm_system_h == "`s'" & target == "`t'" & estimator == "FE" & parameter == "econ_ln_sr"
        assert abs(coefficient[1] - `b') < 1e-6
        restore
        post `pp' ("`s'") ("`name'") ("`t'") (`n') (`g') (`su') (`se') (`su'^2 / (`su'^2 + `se'^2))
    }
}
postclose `pp'
use "`result'", clear
list, noobs
export delimited using "outputs/stage1_review/stage1_icc.csv", replace
display as result "INTRA_CLASS_CORRELATION_COMPLETE"
log close
