* Stata version of code/2_regressions/01_functional_forms.py (same output files).
* Within-farm account equations per system and account (output, cost): choose linear or
* quadratic in ln SR on 2020-21, test once on 2022-24, refit on the full 2000-2024 panel.
* Conditional account predictions, not forecasts of stocking choices.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/01_functional_forms.log", text replace

local source "data/processed/nfs_economic_inputs_v0_7.dta"
srs_sha256 "`source'"
local before "`r(sha256)'"

use "`source'", clear
generate long _row = _n
drop econ_y*
tempfile panel
save "`panel'"

* ---------------------------------------------------------------------------
* fit: within (farm fixed effects) regression of ln account on ln SR, ln pasture,
* asinh other LU [, ln SR^2] and year dummies start+1..cutoff.
* Leaves: matrix FIT_b (row vector, named), scalars FIT_*, and the farm effects in `alpha_file'.
capture program drop srs_fit
program define srs_fit
    args panel system target form cutoff stage alpha_file
    local start = cond("`stage'" == "full_history", 2000, 2014)
    local flag  = cond("`stage'" == "full_history", "econ_full_sample", "econ_sample")
    use "`panel'", clear
    keep if `flag' == 1 & farm_system_h == "`system'" & inrange(year, `start', `cutoff')
    bysort farm_id: keep if _N >= 2
    sort _row
    local x econ_ln_sr econ_ln_pasture econ_asinh_other
    if "`form'" == "quadratic" local x `x' econ_ln_sr2
    forvalues y = `=`start'+1'/`cutoff' {
        generate double econ_y`y' = (min(year, `cutoff') == `y')
        local x `x' econ_y`y'
    }
    quietly areg econ_ln_`target' `x', absorb(farm_id)
    matrix b = e(b)
    matrix b = b[1, 1..`: word count `x'']
    foreach v of local x {
        if _se[`v'] == 0 {
            display as error "rank deficiency: `stage' `system' `target' `form' (`v')"
            exit 459
        }
    }
    matrix FIT_b = b
    * farm effect = farm mean of (y - x b); new farms get the training-row mean.
    matrix score double xb = b
    generate double a_i = econ_ln_`target' - xb
    bysort farm_id: egen double alpha = mean(a_i)
    sort _row
    quietly summarize alpha, meanonly
    scalar FIT_intercept = r(mean)
    generate double expres = exp(econ_ln_`target' - (xb + alpha))
    quietly summarize expres, meanonly
    scalar FIT_smearing = r(mean)
    scalar FIT_rows = _N
    tempvar tag
    egen `tag' = tag(farm_id)
    quietly count if `tag'
    scalar FIT_farms = r(N)
    quietly summarize sr_bovine_pasture, meanonly
    scalar FIT_srmin = r(min)
    scalar FIT_srmax = r(max)
    mata: st_numscalar("FIT_p01", srs_quantile(st_data(., "sr_bovine_pasture"), .01))
    mata: st_numscalar("FIT_p99", srs_quantile(st_data(., "sr_bovine_pasture"), .99))
    scalar FIT_start = `start'
    global FIT_x `x'
    keep if `tag'
    keep farm_id alpha
    save "`alpha_file'", replace
end

* predict: conditional prediction for the rows in memory; year effects frozen at the cutoff.
capture program drop srs_predict
program define srs_predict
    args form cutoff start alpha_file
    local x econ_ln_sr econ_ln_pasture econ_asinh_other
    if "`form'" == "quadratic" local x `x' econ_ln_sr2
    forvalues y = `=`start'+1'/`cutoff' {
        generate double econ_y`y' = (min(year, `cutoff') == `y')
    }
    matrix score double loghat = FIT_b
    merge m:1 farm_id using "`alpha_file'", keep(master match) nogenerate
    sort _row
    generate byte seen_training = !missing(alpha)
    replace loghat = loghat + cond(missing(alpha), FIT_intercept, alpha)
    assert !missing(loghat) & abs(loghat) < 700
    generate double predicted = exp(loghat) * FIT_smearing
    drop econ_y* loghat alpha
end

* metric -> matrix SRS_M = (n, mae, rmse, bias, weighted mae, weighted rmse)
capture program drop srs_metric_row
program define srs_metric_row
    args pred
    mata: st_matrix("SRS_M", srs_metric(st_data(., "`pred'"), st_data(., "actual"), st_data(., "survey_weight")))
end

* ---------------------------------------------------------------------------
tempfile predictions models coefs selected alpha
local first_pred 1
tempname mp cp sp
postfile `mp' str14 stage str6 farm_system_h str8 target str10 form int cutoff int start_year ///
    str2045 regressors str2045 coefficients double intercept double smearing double training_rows double training_farms ///
    double training_sr_min double training_sr_max double training_sr_p01 double training_sr_p99 using "`models'", replace
postfile `cp' str14 stage str6 farm_system_h str8 target str10 form int cutoff str32 variable ///
    double coefficient using "`coefs'", replace
postfile `sp' str6 farm_system_h str8 target str10 selected_form str10 selection_years ///
    double validation_rmse double validation_persistence_rmse str5 validation_beats_persistence ///
    str10 test_years using "`selected'", replace

capture program drop srs_store
program define srs_store
    args mp cp stage system target form cutoff
    local names : colnames FIT_b
    local reg ""
    local co ""
    local i 0
    foreach v of local names {
        local ++i
        mata: st_local("val", srs_num(st_matrix("FIT_b")[1, `i']))
        if `i' > 1 {
            local reg `"`reg', "`v'""'
            local co "`co', `val'"
        }
        else {
            local reg `""`v'""'
            local co "`val'"
        }
        post `cp' ("`stage'") ("`system'") ("`target'") ("`form'") (`cutoff') ("`v'") (FIT_b[1, `i'])
    }
    post `cp' ("`stage'") ("`system'") ("`target'") ("`form'") (`cutoff') ("_cons") (FIT_intercept)
    post `mp' ("`stage'") ("`system'") ("`target'") ("`form'") (`cutoff') (FIT_start) (`"`reg'"') ("`co'") ///
        (FIT_intercept) (FIT_smearing) (FIT_rows) (FIT_farms) (FIT_srmin) (FIT_srmax) (FIT_p01) (FIT_p99)
end

foreach system in SO1 SO2A SO2B {
    foreach target in output cost {
        local col = cond("`target'" == "output", "r24_livestock_output_eur", "r24_lstock_costs_eur")
        local best_rmse .
        foreach form in linear quadratic {
            srs_fit "`panel'" `system' `target' `form' 2019 development "`alpha'"
            srs_store `mp' `cp' development `system' `target' `form' 2019
            use "`panel'", clear
            keep if econ_sample == 1 & farm_system_h == "`system'" & inrange(year, 2020, 2021)
            srs_predict `form' 2019 2014 "`alpha'"
            generate str14 stage = "validation"
            generate str8 target = "`target'"
            generate str10 form = "`form'"
            generate double actual = `col'
            rename econ_persist_`target' persistence
            keep _row farm_id year farm_system_h survey_weight persistence stage target form actual predicted seen_training
            tempfile out_`form'
            save "`out_`form''"
            if `first_pred' {
                save "`predictions'"
                local first_pred 0
            }
            else {
                append using "`predictions'"
                save "`predictions'", replace
            }
            use "`out_`form''", clear
            keep if !missing(persistence)
            assert _N > 0
            srs_metric_row predicted
            matrix m = SRS_M
            local rmse_`form' = m[1, 3]
            * exact ties favour the linear form
            if `rmse_`form'' < `best_rmse' {
                local best_rmse = `rmse_`form''
                local chosen `form'
            }
        }
        use "`out_quadratic'", clear
        keep if !missing(persistence)
        srs_metric_row persistence
        matrix m = SRS_M
        local bench = m[1, 3]
        srs_fit "`panel'" `system' `target' `chosen' 2021 final "`alpha'"
        srs_store `mp' `cp' final `system' `target' `chosen' 2021
        post `sp' ("`system'") ("`target'") ("`chosen'") ("2020-2021") (`best_rmse') (`bench') ///
            ("`=cond(`best_rmse' < `bench', "True", "False")'") ("2022-2024")
        use "`panel'", clear
        keep if econ_sample == 1 & farm_system_h == "`system'" & inrange(year, 2022, 2024)
        srs_predict `chosen' 2021 2014 "`alpha'"
        generate str14 stage = "test"
        generate str8 target = "`target'"
        generate str10 form = "`chosen'"
        generate double actual = `col'
        rename econ_persist_`target' persistence
        keep _row farm_id year farm_system_h survey_weight persistence stage target form actual predicted seen_training
        append using "`predictions'"
        save "`predictions'", replace
        * main coefficients: full eligible 2000-2024 panel (refit, not scored)
        srs_fit "`panel'" `system' `target' `chosen' 2024 full_history "`alpha'"
        srs_store `mp' `cp' full_history `system' `target' `chosen' 2024
    }
}
postclose `mp'
postclose `cp'
postclose `sp'

* predictions in the order they were made (append above put newest first)
use "`predictions'", clear
* loop order: system, target, then validation-linear, validation-quadratic, test
generate int _sys = cond(farm_system_h == "SO1", 1, cond(farm_system_h == "SO2A", 2, 3))
generate int _tgt = cond(target == "output", 1, 2)
generate int _stg = cond(stage == "validation" & form == "linear", 1, cond(stage == "validation", 2, 3))
sort _sys _tgt _stg _row
order farm_id year farm_system_h survey_weight persistence stage target form actual predicted seen_training
keep farm_id-seen_training _sys _tgt _stg
tempfile p
save "`p'"
export delimited farm_id-seen_training using "outputs/models/economic_conditional_predictions.csv", replace

use "`coefs'", clear
export delimited using "outputs/models/economic_coefficients_python.csv", replace
use "`selected'", clear
export delimited using "outputs/tables/economic_model_selection.csv", replace
use "`models'", clear
export delimited stage farm_system_h target form cutoff start_year using "outputs/models/economic_fit_jobs.csv", replace

* models as JSON (same layout as the Python version)
tempname fh
file open `fh' using "outputs/models/economic_models_python.json", write text replace
file write `fh' "[" _n
forvalues i = 1/`=_N' {
    local r = regressors[`i']
    local c = coefficients[`i']
    file write `fh' "  {" _n
    foreach v in stage farm_system_h target form {
        file write `fh' `"    "`v'": "`=`v'[`i']'","' _n
    }
    file write `fh' `"    "cutoff": `=cutoff[`i']',"' _n `"    "start_year": `=start_year[`i']',"' _n
    file write `fh' `"    "regressors": [`r'],"' _n `"    "coefficients": [`c'],"' _n
    foreach v in intercept smearing training_rows training_farms training_sr_min training_sr_max training_sr_p01 training_sr_p99 {
        mata: st_local("val", srs_num(st_data(`i', "`v'")))
        file write `fh' `"    "`v'": `val'`=cond("`v'" == "training_sr_p99", "", ",")'"' _n
    }
    file write `fh' "  }`=cond(`i' < _N, ",", "")'" _n
}
file write `fh' "]" _n
file close `fh'

* prediction metrics
use "`p'", clear
tempname mt yt
tempfile metrics yearly
postfile `mt' str14 stage str6 farm_system_h str8 target str10 form str6 scope str40 comparison ///
    str12 method double n double mae double rmse double bias_prediction_minus_actual double weighted_mae double weighted_rmse using "`metrics'", replace
egen long _g = group(stage farm_system_h target form)
quietly summarize _g
forvalues g = 1/`r(max)' {
    use "`p'", clear
    egen long _g = group(stage farm_system_h target form)
    keep if _g == `g'
    foreach v in stage farm_system_h target form {
        local `v' = `v'[1]
    }
    tempfile grp
    save "`grp'"
    foreach scope in all seen new {
        use "`grp'", clear
        if "`scope'" == "seen" keep if seen_training == 1
        if "`scope'" == "new" keep if seen_training == 0
        if _N {
            srs_metric_row predicted
            matrix m = SRS_M
            post `mt' ("`stage'") ("`farm_system_h'") ("`target'") ("`form'") ("`scope'") ///
                ("all_available_conditional_predictions") ("FE_response") (m[1,1]) (m[1,2]) (m[1,3]) (m[1,4]) (m[1,5]) (m[1,6])
        }
    }
    use "`grp'", clear
    keep if !missing(persistence)
    foreach method in FE_response persistence {
        srs_metric_row `=cond("`method'" == "FE_response", "predicted", "persistence")'
        matrix m = SRS_M
        post `mt' ("`stage'") ("`farm_system_h'") ("`target'") ("`form'") ("common") ///
            ("same_adjacent_year_rows") ("`method'") (m[1,1]) (m[1,2]) (m[1,3]) (m[1,4]) (m[1,5]) (m[1,6])
    }
}
postclose `mt'
use "`metrics'", clear
export delimited using "outputs/tables/economic_prediction_metrics.csv", replace

use "`p'", clear
keep if stage == "test"
postfile `yt' int year str6 farm_system_h str8 target str10 form double n double mae double rmse ///
    double bias_prediction_minus_actual double weighted_mae double weighted_rmse using "`yearly'", replace
egen long _g = group(year farm_system_h target form)
tempfile test
save "`test'"
quietly summarize _g
forvalues g = 1/`r(max)' {
    use "`test'", clear
    keep if _g == `g'
    srs_metric_row predicted
    matrix m = SRS_M
    post `yt' (year[1]) (farm_system_h[1]) (target[1]) (form[1]) (m[1,1]) (m[1,2]) (m[1,3]) (m[1,4]) (m[1,5]) (m[1,6])
}
postclose `yt'
use "`yearly'", clear
export delimited using "outputs/tables/economic_test_metrics_by_year.csv", replace

srs_sha256 "`source'"
assert "`r(sha256)'" == "`before'"
file open `fh' using "outputs/checks/economic_fit_audit.json", write text replace
file write `fh' "{" _n `"  "input_sha256": "`before'","' _n `"  "source_unchanged": true,"' _n ///
    `"  "fitted_models": 24,"' _n `"  "primary_period": [2000, 2024],"' _n ///
    `"  "validation_fit_period": [2014, 2021],"' _n `"  "development_end": 2019,"' _n ///
    `"  "selection_years": [2020, 2021],"' _n `"  "final_training_end": 2021,"' _n ///
    `"  "test_years": [2022, 2024],"' _n `"  "test_used_for_selection": false,"' _n ///
    `"  "model": "system-specific farm fixed effects, year effects, SR and area/portfolio controls","' _n ///
    `"  "prediction": "conditional on observed current SR/area/other LU; future year effects frozen at training end","' _n ///
    `"  "retransformation": "training-residual Duan smearing","' _n ///
    `"  "new_farm_effect": "training-row-weighted mean intercept","' _n ///
    `"  "causal_interpretation": false,"' _n `"  "behavioural_choice_estimated": false"' _n "}" _n
file close `fh'
display as result "FUNCTIONAL_FORMS_COMPLETE"
log close
