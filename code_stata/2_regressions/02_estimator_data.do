* Stata version of code/2_regressions/02_estimator_data.py (same output files).
* Exact common estimation sample, Mundlak (farm-by-system) means, first differences,
* and independent manual-CRE and FD OLS checks of the selected equations.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/02_estimator_data.log", text replace

local source "data/processed/nfs_economic_inputs_v0_7.dta"
srs_sha256 "`source'"
local before "`r(sha256)'"

use "`source'", clear
sort farm_id year
generate long _row = _n

* common sample: eligible rows of farm/system cells with at least two eligible rows
bysort farm_id farm_system_h: egen long _n_elig = total(econ_full_sample == 1)
generate byte cmp_sample = econ_full_sample == 1 & _n_elig >= 2
label variable cmp_sample "Exact common FE/RE/CRE sample 2000-2024; >=2 eligible rows per farm/system"

local xvars econ_ln_sr econ_ln_sr2 econ_ln_pasture econ_asinh_other
forvalues y = 2001/2024 {
    local xvars `xvars' econ_y`y'
}
* previous row of the same farm and system
sort farm_id farm_system_h _row
by farm_id farm_system_h: generate byte cmp_fd_pair = cmp_sample == 1 & cmp_sample[_n-1] == 1 & _n > 1 & year - year[_n-1] == 1
label variable cmp_fd_pair "Adjacent-year same-system first difference; missing across gaps"
foreach v of local xvars {
    by farm_id farm_system_h: egen double cm_`v' = mean(cond(cmp_sample == 1, `v', .))
    replace cm_`v' = . if cmp_sample != 1
    label variable cm_`v' `"`=substr("Estimation-sample farm/system mean: `v'", 1, 80)'"'
    by farm_id farm_system_h: generate double fd_`v' = cond(cmp_fd_pair, `v' - `v'[_n-1], .)
    label variable fd_`v' "Adjacent-year same-system first difference; missing across gaps"
}
foreach t in output cost {
    by farm_id farm_system_h: generate double fd_econ_ln_`t' = cond(cmp_fd_pair, econ_ln_`t' - econ_ln_`t'[_n-1], .)
    label variable fd_econ_ln_`t' "Adjacent-year same-system first difference; missing across gaps"
}
sort _row
drop _row _n_elig
compress cmp_sample cmp_fd_pair
quietly count if cmp_sample
local level_rows = r(N)
quietly count if cmp_fd_pair
local fd_rows = r(N)
save "data/processed/nfs_estimator_comparison_v0_8.dta", replace

* independent checks of the selected equations
tempfile specs checks jobs
import delimited using "outputs/tables/economic_model_selection.csv", clear varnames(1) stringcols(_all)
save "`specs'"
local nspec = _N
tempname ck jb
postfile `ck' str6 farm_system_h str8 target str10 form str16 check_model str32 variable double coefficient using "`checks'", replace
postfile `jb' str6 farm_system_h str8 target str10 form using "`jobs'", replace
forvalues i = 1/`nspec' {
    use "`specs'", clear
    local system = farm_system_h[`i']
    local target = target[`i']
    local form = selected_form[`i']
    local cols econ_ln_sr econ_ln_pasture econ_asinh_other
    if "`form'" == "quadratic" local cols `cols' econ_ln_sr2
    forvalues y = 2001/2024 {
        local cols `cols' econ_y`y'
    }
    local means ""
    local fds ""
    foreach c of local cols {
        local means `means' cm_`c'
        local fds `fds' fd_`c'
    }
    use "data/processed/nfs_estimator_comparison_v0_8.dta", clear
    quietly regress econ_ln_`target' `cols' `means' if cmp_sample == 1 & farm_system_h == "`system'"
    foreach c of local cols {
        post `ck' ("`system'") ("`target'") ("`form'") ("manual_CRE_OLS") ("`c'") (_b[`c'])
    }
    quietly regress fd_econ_ln_`target' `fds' if cmp_fd_pair == 1 & farm_system_h == "`system'", noconstant
    foreach c of local cols {
        if _se[fd_`c'] == 0 {
            display as error "FD rank deficiency: `system' `target' (`c')"
            exit 459
        }
        post `ck' ("`system'") ("`target'") ("`form'") ("FD_OLS") ("`c'") (_b[fd_`c'])
    }
    post `jb' ("`system'") ("`target'") ("`form'")
}
postclose `ck'
postclose `jb'
use "`checks'", clear
export delimited using "outputs/models/estimator_independent_coefficients.csv", replace
use "`jobs'", clear
export delimited using "outputs/models/estimator_comparison_jobs.csv", replace

srs_sha256 "`source'"
assert "`r(sha256)'" == "`before'"
tempname fh
file open `fh' using "outputs/checks/estimator_comparison_inputs.json", write text replace
file write `fh' "{" _n `"  "source_unchanged": true,"' _n `"  "input_sha256": "`before'","' _n ///
    `"  "level_rows": `level_rows',"' _n `"  "fd_rows": `fd_rows',"' _n `"  "years": [2000, 2024],"' _n ///
    `"  "means": "exact common estimation sample; nonlinear terms averaged separately; year means included","' _n ///
    `"  "retrospective_means_not_forecast_inputs": true"' _n "}" _n
file close `fh'
display as result "ESTIMATOR_DATA_COMPLETE"
log close
