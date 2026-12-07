* Stata version of code/4_behaviour/04_main_model_data.py (same output files).
* Leisure: hours at each alternative = own t-1 hours x exp(theta k), theta from the
* within-farm hours equation (06_hours_equation.do); dhrs = change in hours per inherited LU,
* in 100 hours. Capital: buildings + machinery per inherited LU at t-1 (log, standardised
* within system on main-sample cases) shifts the contraction and expansion frictions.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/04_main_model_data.log", text replace

* theta by system
import delimited using "outputs/behaviour_v1/hours_equation.csv", clear varnames(1) asdouble
keep farm_system_h theta
tempfile theta
save "`theta'"

* previous-year hours and capital
use farm_id year work_hours cap_bld_eur cap_mach_eur using "data/processed/nfs_economic_inputs_v0_7.dta", clear
replace year = year + 1
rename (work_hours cap_bld_eur cap_mach_eur) (hours0 capbld0 capmach0)
tempfile prev
save "`prev'"

import delimited using "data/processed/behaviour_v1/bh_main_J20.csv", clear varnames(1) asdouble
generate long _row = _n
merge m:1 farm_id year using "`prev'", keep(master match) nogenerate
merge m:1 farm_system_h using "`theta'", keep(master match) nogenerate
sort _row
generate double dhrs = hours0 * expm1(theta * k) / lu0 / 100
generate double _raw = ln1p((capbld0 + capmach0) / lu0 / 1000)
generate byte _ok = hours0 > 0 & !missing(hours0) & !missing(_raw)

* reference mean and SD of the capital index on main-sample cases, by system
preserve
keep if sample_main == 1 & _ok
by case_id (_row), sort: keep if _n == 1
collapse (mean) mean = _raw (sd) sd = _raw, by(farm_system_h)
tempfile ref
save "`ref'"
export delimited using "outputs/behaviour_v1/capital_index_reference.csv", replace
restore
merge m:1 farm_system_h using "`ref'", keep(master match) nogenerate
sort _row
generate double capz = (_raw - mean) / sd
generate double kdn2_cap = kdn2 * capz
generate double kup2_cap = kup2 * capz
generate double inc_dhrs = inc * dhrs
generate byte sample_ext = sample_main == 1 & _ok
keep if sample_ext == 1
drop _row _raw _ok mean sd
order case_id farm_id year farm_system_h alt chosen k inc kdn2 kup2 hdn hup trend ///
    outside_stage1_support sample_main sample_hist sample_all lu0 output0 cost0 ffi0 delta_ffi sys ///
    hours0 capbld0 capmach0 theta dhrs capz kdn2_cap kup2_cap inc_dhrs sample_ext
export delimited using "data/processed/behaviour_v1/bh_extension.csv", replace
save "data/processed/behaviour_v1/bh_extension.dta", replace
display as result "MAIN_MODEL_DATA_COMPLETE"
log close
