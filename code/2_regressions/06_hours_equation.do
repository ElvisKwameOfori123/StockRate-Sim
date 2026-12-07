* Leisure extension: within-farm response of hours worked to stocking rate.
* Same eligible 2000-2024 panel and regressors as the Stage 1 core equations;
* FE within slope (identical to the CRE within slope); farm-clustered SEs.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
set more off
capture log close _all
log using "logs/stata/06_hours_equation.log", text replace

tempname pp
tempfile result
postfile `pp' str6 farm_system_h double theta double se long n long farms using "`result'", replace
foreach system in SO1 SO2A SO2B {
    use "data/processed/nfs_economic_inputs_v0_7.dta", clear
    keep if econ_full_sample==1 & farm_system_h=="`system'" & work_hours>0 & !missing(work_hours)
    generate double ln_hours=ln(work_hours)
    bysort farm_id: keep if _N>=2
    xtset farm_id year
    xtreg ln_hours econ_ln_sr econ_ln_pasture econ_asinh_other i.year, fe vce(cluster farm_id)
    post `pp' ("`system'") (_b[econ_ln_sr]) (_se[econ_ln_sr]) (e(N)) (e(N_g))
}
postclose `pp'
use "`result'", clear
list
capture mkdir "outputs/behaviour_v1"   // stage 4 also uses this folder
export delimited using "outputs/behaviour_v1/hours_equation.csv", replace
display as result "HOURS_EQUATION_COMPLETE"
log close
