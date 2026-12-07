* Stata version of code/2_regressions/05_select_cre_models.py (same output files).
* Checks the saved CRE estimates against FE (same within slopes), and exports the six
* selected CRE economic responses that the choice sets use. No new estimation.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/05_select_cre_models.log", text replace

local out "outputs/stage1_review"
local new "`out'/CRE_principal"
srs_mkdir "`new'"

* the coefficient export must come from a completed run of 04_cre_coefficients.do
tempname fh
local found 0
file open `fh' using "logs/stata/04_cre_coefficients.log", read text
file read `fh' line
while r(eof) == 0 {
    if strpos(`"`macval(line)'"', "STAGE1_CRE_PROVENANCE_COMPLETED") local found 1
    file read `fh' line
}
file close `fh'
assert `found'

* --- coefficients: FE next to CRE -------------------------------------------
tempfile c v i cf vf ci
import delimited using "`out'/CRE_FE_native_coefficients.csv", clear varnames(1) asdouble stringcols(1/5)
generate long _row = _n
save "`c'"
keep if estimator == "CRE"
rename (estimator coefficient se) (estimator_CRE coefficient_CRE se_CRE)
drop _row
tempfile cre
save "`cre'"
use "`c'", clear
keep if estimator == "FE"
rename (estimator coefficient se) (estimator_FE coefficient_FE se_FE)
merge 1:1 system target form parameter using "`cre'", assert(match) nogenerate
sort _row
drop _row
generate double coefficient_gap = coefficient_CRE - coefficient_FE
generate double se_gap = se_CRE - se_FE
generate double se_ratio_CRE_FE = se_CRE / se_FE
assert _N == 21
quietly summarize coefficient_gap
local max_coef_gap = max(abs(r(min)), abs(r(max)))
assert `max_coef_gap' < 1e-8
order system target form estimator_FE parameter coefficient_FE se_FE estimator_CRE coefficient_CRE se_CRE
save "`cf'"
export delimited using "`new'/coefficient_SE_comparison.csv", replace

* --- covariances ---------------------------------------------------------------
import delimited using "`out'/CRE_FE_native_covariances.csv", clear varnames(1) asdouble stringcols(1/5)
generate long _row = _n
save "`v'"
keep if estimator == "CRE"
rename (estimator covariance) (estimator_CRE covariance_CRE)
drop _row
save "`cre'", replace
use "`v'", clear
keep if estimator == "FE"
rename (estimator covariance) (estimator_FE covariance_FE)
merge 1:1 system target parameter1 parameter2 using "`cre'", assert(match) nogenerate
sort _row
drop _row
generate double covariance_gap = covariance_CRE - covariance_FE
order system target estimator_FE parameter1 parameter2 covariance_FE estimator_CRE covariance_CRE
save "`vf'"
export delimited using "`new'/covariance_comparison.csv", replace
quietly summarize covariance_gap
local max_cov_gap = max(abs(r(min)), abs(r(max)))

* --- elasticity intervals --------------------------------------------------------
import delimited using "`out'/CRE_FE_native_intervals.csv", clear varnames(1) asdouble stringcols(1/5)
generate long _row = _n
save "`i'"
keep if estimator == "CRE"
drop _row
export delimited using "`new'/principal_elasticity_intervals.csv", replace
rename (estimator elasticity se ci_lo ci_hi df) (estimator_CRE elasticity_CRE se_CRE ci_lo_CRE ci_hi_CRE df_CRE)
save "`cre'", replace
use "`i'", clear
keep if estimator == "FE"
rename (estimator elasticity se ci_lo ci_hi df) (estimator_FE elasticity_FE se_FE ci_lo_FE ci_hi_FE df_FE)
merge 1:1 system target form location sr using "`cre'", assert(match) nogenerate
sort _row
drop _row
assert _N == 264
generate double elasticity_gap = elasticity_CRE - elasticity_FE
generate double se_ratio_CRE_FE = se_CRE / se_FE
generate double lower_bound_gap = ci_lo_CRE - ci_lo_FE
generate double upper_bound_gap = ci_hi_CRE - ci_hi_FE
order system target form estimator_FE location sr elasticity_FE se_FE ci_lo_FE ci_hi_FE df_FE ///
    estimator_CRE elasticity_CRE se_CRE ci_lo_CRE ci_hi_CRE df_CRE
save "`ci'"
export delimited using "`new'/elasticity_interval_comparison.csv", replace
generate double _se_dev = abs(se_ratio_CRE_FE - 1)
generate double _end = max(abs(lower_bound_gap), abs(upper_bound_gap))
quietly summarize _se_dev
local max_se_dev = r(max)
quietly summarize _end
local max_end_gap = r(max)

* --- the six selected CRE responses, as JSON ----------------------------------------
mata: R = srs_json_records("outputs/models/economic_models_python.json")
use "`c'", clear
keep if estimator == "CRE"
sort system target _row
local registry "`new'/economic_models_CRE_selected.json"
file open `fh' using "`registry'", write text replace
file write `fh' "[" _n
local k 0
foreach s in SO1 SO2A SO2B {
    foreach t in cost output {
        local ++k
        * metadata from the full-history fit of 01_functional_forms
        mata: st_local("meta", select(R, (ustrregexm(R, `""stage": "full_history""') :& ///
            ustrregexm(R, `""farm_system_h": "`s'""') :& ustrregexm(R, `""target": "`t'""')))[1])
        local pars ""
        local coefs ""
        preserve
        quietly keep if system == "`s'" & target == "`t'"
        forvalues r = 1/`=_N' {
            local p = parameter[`r']
            mata: st_local("val", srs_num(st_data(`r', "coefficient")))
            local sep = cond(`r' > 1, ", ", "")
            local pars `"`pars'`sep'"`p'""'
            local coefs "`coefs'`sep'`val'"
        }
        restore
        file write `fh' "  {" _n `"    "stage": "full_history","' _n `"    "farm_system_h": "`s'","' _n ///
            `"    "target": "`t'","' _n
        mata: st_local("form", srs_jget(st_local("meta"), "form"))
        file write `fh' `"    "form": "`form'","' _n `"    "estimator": "CRE","' _n ///
            `"    "coefficient_component": "xit_vars within-farm response","' _n ///
            `"    "regressors": [`pars'],"' _n `"    "coefficients": [`coefs'],"' _n ///
            `"    "coefficient_source": "outputs/models/compare_`s'_`t'_CRE.ster","' _n ///
            `"    "covariance_source": "outputs/stage1_review/CRE_FE_native_covariances.csv","' _n
        foreach key in training_rows training_farms {
            mata: st_local("val", srs_jget(st_local("meta"), "`key'"))
            file write `fh' `"    "`key'": `val',"' _n
        }
        file write `fh' `"    "start_year": 2000,"' _n `"    "cutoff": 2024,"' _n
        foreach key in training_sr_min training_sr_max training_sr_p01 training_sr_p99 {
            mata: st_local("val", srs_jget(st_local("meta"), "`key'"))
            file write `fh' `"    "`key'": `val',"' _n
        }
        file write `fh' `"    "prediction": "observed-account anchor; persistent CRE means and correlated effects held fixed; no level intercept or smearing exported""' _n
        file write `fh' "  }`=cond(`k' < 6, ",", "")'" _n
    }
}
file write `fh' "]" _n
file close `fh'

* --- diagnostic: FE and CRE give the same response ratios on 2024 accounts ----------
tempname eq
tempfile equiv
postfile `eq' str6 system str8 target double change_pct double farms double max_response_ratio_gap ///
    double max_account_level_gap_eur using "`equiv'", replace
foreach s in SO1 SO2A SO2B {
    foreach t in cost output {
        use "`cf'", clear
        keep if system == "`s'" & target == "`t'"
        foreach e in FE CRE {
            quietly summarize coefficient_`e' if parameter == "econ_ln_sr"
            local b1_`e' = r(mean)
            local b2_`e' 0
            quietly count if parameter == "econ_ln_sr2"
            if r(N) {
                quietly summarize coefficient_`e' if parameter == "econ_ln_sr2"
                local b2_`e' = r(mean)
            }
        }
        use "data/processed/nfs_economic_inputs_v0_7.dta", clear
        keep if year == 2024 & econ_full_sample == 1 & farm_system_h == "`s'"
        generate double x = ln(sr_bovine_pasture)
        generate double account = cond("`t'" == "output", r24_livestock_output_eur, r24_lstock_costs_eur)
        foreach change in -.30 -.20 -.10 -.05 0 .05 .10 {
            local delta = ln1p(`change')
            capture drop q r_FE r_CRE gap
            generate double q = 2 * x * `delta' + `delta'^2
            foreach e in FE CRE {
                generate double r_`e' = exp(`b1_`e'' * `delta' + `b2_`e'' * q)
            }
            generate double gap = abs(account * (r_CRE - r_FE))
            generate double rgap = abs(r_CRE - r_FE)
            quietly summarize rgap
            local rg = r(max)
            drop rgap
            quietly summarize gap
            post `eq' ("`s'") ("`t'") (100 * `change') (_N) (`rg') (r(max))
        }
    }
}
postclose `eq'
use "`equiv'", clear
export delimited using "`new'/response_ratio_equivalence.csv", replace
quietly summarize max_account_level_gap_eur
local max_acc_gap = r(max)
assert `max_acc_gap' < 1e-5

* --- per-equation summary -------------------------------------------------------------
tempname sm
tempfile summ
postfile `sm' str6 system str8 target double max_abs_slope_gap double max_abs_covariance_gap ///
    double elasticity_se_ratio double max_interval_endpoint_gap double FE_df double CRE_df using "`summ'", replace
foreach s in SO1 SO2A SO2B {
    foreach t in cost output {
        use "`cf'", clear
        keep if system == "`s'" & target == "`t'"
        generate double a = abs(coefficient_gap)
        quietly summarize a
        local slope = r(max)
        use "`vf'", clear
        keep if system == "`s'" & target == "`t'"
        generate double a = abs(covariance_gap)
        quietly summarize a
        local cov = r(max)
        use "`ci'", clear
        keep if system == "`s'" & target == "`t'"
        mata: st_local("ratio", srs_num(srs_quantile(st_data(., "se_ratio_CRE_FE"), .5)))
        generate double a = max(abs(lower_bound_gap), abs(upper_bound_gap))
        quietly summarize a
        local endgap = r(max)
        foreach e in FE CRE {
            mata: v = select(st_data(., "df_`e'"), st_data(., "df_`e'") :< .); ///
                st_local("df_`e'", rows(v) ? srs_num(v[1]) : ".")
        }
        post `sm' ("`s'") ("`t'") (`slope') (`cov') (`ratio') (`endgap') (`df_FE') (`df_CRE')
    }
}
postclose `sm'
use "`summ'", clear
export delimited using "outputs/checks/cre_audit_summary_by_equation.csv", replace

* --- verification record that the choice sets check ------------------------------------
srs_sha256 "`registry'"
local reg_sha "`r(sha256)'"
srs_sha256 "data/processed/nfs_economic_inputs_v0_7.dta"
local in_sha "`r(sha256)'"
foreach m in max_coef_gap max_cov_gap max_se_dev max_end_gap max_acc_gap {
    mata: st_local("`m'", srs_num(``m''))
}
local cov_equal = cond(`max_cov_gap' < 1e-12, "true", "false")
file open `fh' using "`new'/verification.json", write text replace
file write `fh' "{" _n `"  "passed": true,"' _n `"  "saved_models_read_only": true,"' _n ///
    `"  "principal_estimator": "CRE","' _n `"  "economic_equations": 6,"' _n ///
    `"  "new_regressions_estimated": 0,"' _n `"  "max_within_coefficient_gap": `max_coef_gap',"' _n ///
    `"  "covariances_exactly_equal": `cov_equal',"' _n `"  "max_absolute_covariance_gap": `max_cov_gap',"' _n ///
    `"  "max_relative_elasticity_SE_difference": `max_se_dev',"' _n ///
    `"  "max_interval_endpoint_gap": `max_end_gap',"' _n ///
    `"  "max_response_ratio_account_gap_eur": `max_acc_gap',"' _n ///
    `"  "principal_intervals": "native CRE lincom covariance and reference distribution; FE intervals retained as comparison","' _n ///
    `"  "production_counterfactuals_generated": false,"' _n `"  "behaviour_or_policy_run": false,"' _n ///
    `"  "CRE_model_export_sha256": "`reg_sha'","' _n `"  "economic_input_sha256": "`in_sha'""' _n "}" _n
file close `fh'
display as result "SELECT_CRE_MODELS_COMPLETE"
log close
