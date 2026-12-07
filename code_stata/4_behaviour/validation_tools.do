* Shared programs for the behaviour-model validation (Stata version of the CL class, apply,
* pieces and metrics in code/4_behaviour/03_income_only_validation.py).
*   srs_cl_fit     conditional logit on the data in memory; keeps the coefficients
*   srs_cl_apply   choice probabilities for the data in memory, using the kept coefficients
*   srs_cl_metrics fit metrics over predicted cases (one row, posted to a postfile)
*   srs_folds      held-out farm folds (Stata random permutation, or Python's from a file)
* Data layout: one row per case and alternative (case_id, alt, chosen, k, year, lu0, terms).
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available

capture program drop srs_cl_fit
program define srs_cl_fit
    * terms = the model's main terms; timing = year (k x each year) or trend (k and k x (year-2020))
    syntax, terms(string) timing(string)
    sort case_id alt
    if "`timing'" == "year" {
        quietly clogit chosen `terms' ibn.year#c.k, group(case_id)
    }
    else {
        quietly clogit chosen `terms' c.k c.k#c.trend, group(case_id)
    }
    scalar CL_ll = e(ll)
    scalar CL_converged = e(converged)
    global CL_terms `terms'
    global CL_timing `timing'
    foreach t of local terms {
        scalar CL_b_`t' = _b[`t']
    }
    global CL_years ""
    if "`timing'" == "year" {
        quietly levelsof year, local(years)
        global CL_years `years'
        foreach y of local years {
            scalar CL_by_`y' = _b[`y'.year#c.k]
        }
    }
    else {
        scalar CL_b_k = _b[k]
        scalar CL_b_ktrend = _b[c.k#c.trend]
    }
    * share of training cases that chose a contraction beyond the hurdle
    tempvar c
    quietly generate byte `c' = k < ln(1 - .05) if chosen
    quietly summarize `c', meanonly
    scalar CL_contract_freq = r(mean)
end

capture program drop srs_cl_apply
program define srs_cl_apply
    * adds _v _p (probability) _ll (case log-likelihood, on every row of the case)
    syntax [, extrapolate]
    sort case_id alt
    quietly generate double _v = 0
    foreach t of global CL_terms {
        quietly replace _v = _v + CL_b_`t' * `t'
    }
    if "$CL_timing" == "year" {
        * years not seen in training take the mean of the training year terms
        local sum 0
        local n 0
        foreach y of global CL_years {
            local sum = `sum' + CL_by_`y'
            local ++n
        }
        scalar CL_by_mean = `sum' / `n'
        quietly levelsof year, local(years)
        foreach y of local years {
            local seen : list y in global(CL_years)
            if !`seen' & "`extrapolate'" == "" {
                display as error "year `y' not in training data"
                exit 459
            }
            quietly replace _v = _v + cond(`seen', CL_by_`y', CL_by_mean) * k if year == `y'
        }
    }
    else {
        quietly replace _v = _v + CL_b_k * k + CL_b_ktrend * k * (year - 2020)
    }
    tempvar m s
    quietly by case_id: egen double `m' = max(_v)
    quietly by case_id: egen double `s' = total(exp(_v - `m'))
    quietly generate double _p = exp(_v - `m') / `s'
    quietly generate double _lse = `m' + ln(`s')
    quietly by case_id: egen double _ll = total(cond(chosen == 1, _v - _lse, 0))
    drop _lse
end

capture program drop srs_cl_pieces
program define srs_cl_pieces
    * case-level pieces for the metrics (one row per case)
    local C = ln(1 - .05)
    quietly generate double _pek = _p * exp(k)
    quietly generate double _pc = _p * (k < `C')
    quietly generate double _pw = _p * (abs(k) <= .05)
    quietly generate double _kc = cond(chosen == 1, k, .)
    quietly by case_id: generate int _J = _N
    collapse (sum) _pek _pc _pw (max) _kc (first) lu0 _ll _J, by(case_id)
    quietly generate double _freq = CL_contract_freq
end

capture program drop srs_cl_metrics
program define srs_cl_metrics
    * data in memory: case-level pieces of one exercise. Posts one row.
    args handle system model exercise
    local C = ln(1 - .05)
    quietly {
        generate double lu_pred = lu0 * _pek
        generate double lu_obs = lu0 * exp(_kc)
        generate double e1 = (lu_pred - lu_obs)^2
        generate double e2 = (lu0 - lu_obs)^2
        generate double obs_c = _kc < `C'
        generate double e3 = (_pc - obs_c)^2
        generate double e4 = (_freq - obs_c)^2
        generate double obs_w = abs(_kc) <= .05
    }
    mata: X = st_data(., ("_ll", "e1", "e2", "e3", "e4", "_pc", "obs_c", "_pw", "obs_w")); ///
        m = mean(X); st_matrix("CLM", (rows(X), m[1], sqrt(m[2]), sqrt(m[3]), m[4], m[5], m[6], m[7], m[8], m[9]))
    post `handle' ("`system'") ("`model'") ("`exercise'") (CLM[1,1]) (CLM[1,2]) (-ln(_J[1])) (CLM[1,3]) (CLM[1,4]) ///
        (CLM[1,5]) (CLM[1,6]) (CLM[1,7]) (CLM[1,8]) (CLM[1,9]) (CLM[1,10])
end

capture program drop srs_folds
program define srs_folds
    * adds _fold (0..folds-1) by farm. Farms are permuted with Stata's generator, or the
    * fold of each farm is read from `file' (system farm_id fold) to reproduce the Python run.
    syntax, system(string) folds(integer) [file(string)]
    if "`file'" != "" {
        preserve
        quietly import delimited using "`file'", clear varnames(1) stringcols(1)
        quietly keep if system == "`system'"
        keep farm_id fold
        rename fold _fold
        tempfile f
        quietly save "`f'"
        restore
        quietly merge m:1 farm_id using "`f'", keep(master match) assert(match) nogenerate
    }
    else {
        preserve
        * farms in order of first appearance, then a random permutation
        generate long _o = _n
        collapse (min) _o, by(farm_id)
        sort _o
        generate double _u = runiform()
        sort _u
        generate int _fold = mod(_n - 1, `folds')
        keep farm_id _fold
        tempfile f
        quietly save "`f'"
        restore
        quietly merge m:1 farm_id using "`f'", keep(master match) assert(match) nogenerate
    }
    sort case_id alt
end

* srs_validate: held-out-farm or backcast metrics for one model on the data in memory
* (one system). Posts one row (exercise held_out_farms or backcast_2022_2024) to `handle'.
capture program drop srs_validate
program define srs_validate
    syntax, handle(string) system(string) model(string) terms(string) timing(string) folds(integer) ///
        last(integer) exercise(string)
    tempfile all parts one
    quietly save "`all'"
    if "`exercise'" == "held_out_farms" {
    local first 1
    forvalues f = 0/`=`folds'-1' {
        use "`all'", clear
        quietly keep if _fold != `f'
        srs_cl_fit, terms(`terms') timing(`timing')
        use "`all'", clear
        quietly keep if _fold == `f'
        srs_cl_apply
        srs_cl_pieces
        if `first' {
            quietly save "`parts'"
            local first 0
        }
        else {
            append using "`parts'"
            quietly save "`parts'", replace
        }
    }
    use "`parts'", clear
    srs_cl_metrics `handle' `system' `model' held_out_farms
    }
    else {
    use "`all'", clear
    quietly keep if year <= `last'
    srs_cl_fit, terms(`terms') timing(`timing')
    use "`all'", clear
    quietly keep if year > `last'
    srs_cl_apply, extrapolate
    srs_cl_pieces
    srs_cl_metrics `handle' `system' `model' backcast_2022_2024
    }
    use "`all'", clear
end
