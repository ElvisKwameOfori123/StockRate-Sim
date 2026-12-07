* Stata version of code/3_alternatives/01_choice_sets.py (same output files).
* Herd-size choice sets from the selected Stage 1 CRE equations.
*
* Every same-system adjacent farm-year pair is one choice case. Alternatives are herd ratios
* on the t-1 pasture, one per equal-width band in k = ln(LU_t / LU_t-1); the observed k is kept
* exactly in its own band and every other band gets one uniform random point. Output and direct
* cost respond through the CRE within-farm slopes, anchored on t-1 accounts; land, overheads
* and other livestock stay fixed. No behaviour is estimated here.
*
* Random points: Stata's generator (seed from config) by default. Stata and Python generators
* differ, so the points differ from the Python run. To reproduce the Python files exactly, pass
* the folder holding Python's choice_set_*.csv files:
*     do code_stata/3_alternatives/01_choice_sets.do "path/to/python/data/processed/choice_set_v1"
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
args python_draws
do code_stata/common.do
srs_random_file python_draws "`python_draws'" choice_sets/choice_set_main_J20.csv
if "`python_draws'" != "" local python_draws = subinstr("`python_draws'", "/choice_set_main_J20.csv", "", 1)
capture log close _all
log using "logs/stata/01_choice_sets.log", text replace

local source "data/processed/nfs_economic_inputs_v0_7.dta"
local private "data/processed/choice_set_v1"
local out "outputs/choice_set_v1"
srs_mkdir "`private'"
srs_mkdir "`out'"

* settings (config/choice_set_v1.json)
local seed 20261030
local gwp 28
local n_per_lu 85
local min_cell 5
local variants main_J20 J10 J40 narrow_J20
local lo_main_J20 0.5
local hi_main_J20 2.0
local J_main_J20 20
local lo_J10 0.5
local hi_J10 2.0
local J_J10 10
local lo_J40 0.5
local hi_J40 2.0
local J_J40 40
local lo_narrow_J20 0.75
local hi_narrow_J20 1.25
local J_narrow_J20 20
mata: cfg = invtokens(cat("config/choice_set_v1.json")', " ")
mata: st_local("cfg_seed", srs_jget(cfg, "seed"))
assert `cfg_seed' == `seed'

* --- the selected CRE responses, behind the same provenance gate as Python ------------
local folder "outputs/stage1_review/CRE_principal"
local registry "`folder'/economic_models_CRE_selected.json"
mata: V = invtokens(cat("`folder'/verification.json")', " ")
mata: st_local("passed", srs_jget(V, "passed"))
mata: st_local("principal", srs_jget(V, "principal_estimator"))
mata: st_local("reg_sha", srs_jget(V, "CRE_model_export_sha256"))
mata: st_local("in_sha", srs_jget(V, "economic_input_sha256"))
assert "`passed'" == "true" & "`principal'" == "CRE"
srs_sha256 "`registry'"
assert "`r(sha256)'" == "`reg_sha'"
local model_hash "`r(sha256)'"
srs_sha256 "`source'"
assert "`r(sha256)'" == "`in_sha'"
local before "`r(sha256)'"

mata: R = srs_json_records("`registry'")
mata: st_local("nmodels", strofreal(rows(R)))
assert `nmodels' == 6
local models ""
forvalues m = 1/6 {
    mata: r = R[`m']
    mata: st_local("s", srs_jget(r, "farm_system_h")); st_local("t", srs_jget(r, "target"))
    mata: st_local("est", srs_jget(r, "estimator")); st_local("form_`m'", srs_jget(r, "form"))
    assert "`est'" == "CRE"
    mata: regs = tokens(subinstr(subinstr(subinstr(subinstr(srs_jget(r, "regressors"), "[", ""), "]", ""), `"""', ""), ",", " ")); ///
        cof = strtoreal(tokens(subinstr(subinstr(subinstr(srs_jget(r, "coefficients"), "[", ""), "]", ""), ",", " "))); ///
        st_local("b1", srs_num(select(cof, regs :== "econ_ln_sr"))); ///
        st_local("b2", anyof(regs, "econ_ln_sr2") ? srs_num(select(cof, regs :== "econ_ln_sr2")) : "0"); ///
        st_local("p01", srs_num(srs_jnum(r, "training_sr_p01"))); st_local("p99", srs_num(srs_jnum(r, "training_sr_p99")))
    local models `models' `s'_`t'
    foreach v in b1 b2 p01 p99 {
        local `v'_`s'_`t' ``v''
    }
    local form_`s'_`t' `form_`m''
}

* ---------------------------------------------------------------------------------------
* srs_expand: cases in memory -> one row per case and band.
*   mode chosen: random point per band, observed k replaces the draw in its own band
*   mode mid:    band midpoints, no chosen alternative
*   refk:        optional file (case_id alt k) with the random points to use instead
capture program drop srs_expand
program define srs_expand
    syntax, lo(real) hi(real) j(integer) mode(string) models(string) gwp(real) nperlu(real) [refk(string)]
    * kept as scalars: values exactly on a band boundary (unchanged herds) need full precision
    scalar CS_lnlo = ln(`lo')
    scalar CS_width = (ln(`hi') - CS_lnlo) / `j'
    quietly expand `j'
    sort case_id
    by case_id: generate int alt = _n
    if "`mode'" == "chosen" {
        generate double k = CS_lnlo + CS_width * (alt - 1 + runiform())
        if "`refk'" != "" {
            quietly merge 1:1 case_id alt using "`refk'", keep(master match) assert(match) nogenerate
            replace k = k_ref
            drop k_ref
        }
        generate int _obs_band = min(max(floor((k_observed - CS_lnlo) / CS_width), 0), `j' - 1)
        replace k = k_observed if alt - 1 == _obs_band
        generate byte chosen = alt - 1 == _obs_band
        drop _obs_band
        order case_id alt k chosen
    }
    else {
        generate double k = CS_lnlo + CS_width * (alt - 1 + .5)
        order case_id alt k
    }
    sort case_id alt
    generate double lu = lu0 * exp(k)
    generate double sr = lu / area0
    generate double _x = x0 + k
    generate double output = .
    generate double cost = .
    foreach t in cost output {
        generate double `t'_sr_elasticity = .
        generate double outside_`t'_support = .
    }
    order cost_sr_elasticity outside_cost_support output_sr_elasticity outside_output_support, after(cost)
    foreach m of local models {
        gettoken s t : m, parse("_")
        local t = substr("`t'", 2, .)
        local b1 = "${CS_b1_`m'}"
        local b2 = "${CS_b2_`m'}"
        quietly replace `t' = `t'0 * exp(`b1' * (_x - x0) + `b2' * (_x^2 - x0^2)) if farm_system_h == "`s'"
        quietly replace `t'_sr_elasticity = `b1' + 2 * `b2' * _x if farm_system_h == "`s'"
        quietly replace outside_`t'_support = !inrange(sr, ${CS_p01_`m'}, ${CS_p99_`m'}) if farm_system_h == "`s'"
    }
    drop _x
    generate byte outside_stage1_support = outside_output_support > 0 | outside_cost_support > 0
    generate double delta_output = output - output0
    generate double delta_cost = cost - cost0
    generate double delta_ffi = delta_output - delta_cost
    generate double ffi = ffi0 + delta_ffi
    foreach c in natmix lo hi {
        generate double ch4_`c'_kg = ch4_`c'_kg_per_lu0 * lu
    }
    generate double ch4_tco2e = ch4_natmix_kg * `gwp' / 1000
    foreach limit in 170 220 {
        generate byte above_n`limit'_assumed = sr * `nperlu' > `limit'
    }
end

capture program drop srs_check
program define srs_check
    args ncases j chosen
    assert _N == `ncases' * `j'
    isid case_id alt
    foreach v of varlist _all {
        capture confirm numeric variable `v'
        if !_rc & !strmatch("`v'", "*support") assert !missing(`v')
    }
    assert abs((ffi - ffi0) - (delta_output - delta_cost)) <= 1e-6
    if `chosen' {
        by case_id: egen _n_chosen = total(chosen)
        assert _n_chosen == 1
        drop _n_chosen
        assert k == k_observed if chosen
    }
    by case_id (alt): assert k > k[_n-1] if _n > 1
end

capture program drop srs_summaries
program define srs_summaries
    * appends rows to the postfile handle given
    args handle variant mincell
    quietly levelsof farm_system_h, local(systems)
    capture confirm variable chosen
    local has_chosen = !_rc
    foreach s of local systems {
        preserve
        quietly keep if farm_system_h == "`s'"
        tempvar tag
        egen `tag' = tag(case_id)
        quietly count if `tag'
        local nc = r(N)
        if `nc' >= `mincell' {
            quietly levelsof alt, local(alts)
            generate double _pct = delta_ffi / output0
            foreach a of local alts {
                mata: X = st_data(., ("alt", "k", "delta_ffi", "_pct", "outside_stage1_support", "above_n170_assumed", "above_n220_assumed")); ///
                    X = select(X, X[., 1] :== `a'); ///
                    st_local("m1", srs_num(exp(srs_quantile(X[., 2], .5)))); ///
                    st_local("m2", srs_num(srs_quantile(X[., 3], .5))); ///
                    st_local("m3", srs_num(mean(X[., 3]))); ///
                    st_local("m4", srs_num(srs_quantile(X[., 4], .5) * 100)); ///
                    st_local("m5", srs_num(mean(X[., 5]))); ///
                    st_local("m6", srs_num(mean(X[., 6]))); ///
                    st_local("m7", srs_num(mean(X[., 7])))
                local cs .
                if `has_chosen' {
                    quietly summarize chosen if alt == `a', meanonly
                    local cs = r(mean)
                }
                post `handle' ("`variant'") ("`s'") (`a') (`nc') (`m1') (`cs') (`m2') (`m3') (`m4') (`m5') (`m6') (`m7')
            }
        }
        restore
    }
end

foreach m of local models {
    foreach v in b1 b2 p01 p99 {
        global CS_`v'_`m' ``v'_`m''
    }
}

* --- cases ---------------------------------------------------------------------------
use "`source'", clear
generate long _row = _n
tempfile panel
save "`panel'"
sort farm_id year _row
local carry year farm_system_h so_h_source econ_full_sample lu_bovine pasture_ha econ_ln_sr ///
    r24_livestock_output_eur r24_lstock_costs_eur r24_ffi_eur ch4p_inventory_screen ///
    ch4v_total_natmix_kg ch4v_total_lo_kg ch4v_total_hi_kg
foreach v of local carry {
    by farm_id: generate p_`v' = `v'[_n-1]
}
keep if econ_full_sample == 1 & p_econ_full_sample == 1 & year - p_year == 1 & farm_system_h == p_farm_system_h
generate double lu0 = p_lu_bovine
generate double area0 = p_pasture_ha
generate double x0 = p_econ_ln_sr
generate double output0 = p_r24_livestock_output_eur
generate double cost0 = p_r24_lstock_costs_eur
generate double ffi0 = p_r24_ffi_eur
generate double ch4_screen0 = p_ch4p_inventory_screen
foreach c in natmix lo hi {
    generate double ch4_`c'_kg_per_lu0 = p_ch4v_total_`c'_kg / lu0
}
generate double lu1 = lu_bovine
generate double k_observed = ln(lu1 / lu0)
generate double area_change = pasture_ha / area0 - 1
generate byte both_reference_labels = so_h_source == "OBS_REF" & p_so_h_source == "OBS_REF"
generate byte land_within_5pct = abs(area_change) <= .05
generate long case_id = _n
keep case_id farm_id year farm_system_h survey_weight lu0 area0 x0 output0 cost0 ffi0 ch4_screen0 ///
    ch4_natmix_kg_per_lu0 ch4_lo_kg_per_lu0 ch4_hi_kg_per_lu0 lu1 k_observed area_change ///
    both_reference_labels land_within_5pct
order case_id farm_id year farm_system_h survey_weight lu0 area0 x0 output0 cost0 ffi0 ch4_screen0 ///
    ch4_natmix_kg_per_lu0 ch4_lo_kg_per_lu0 ch4_hi_kg_per_lu0 lu1 k_observed area_change ///
    both_reference_labels land_within_5pct
assert reldif(x0, ln(lu0 / area0)) < 1e-8
local ncases_all = _N
tempfile cases
save "`cases'"

* a zero herd change must reproduce the t-1 accounts
replace k_observed = 0
srs_expand, lo(1) hi(1) j(1) mode(mid) models(`models') gwp(`gwp') nperlu(`n_per_lu')
foreach t in output cost ffi {
    assert abs(`t' - `t'0) <= 1e-8 + 1e-13 * abs(`t'0)
}

* --- the four choice-set variants -------------------------------------------------------
set rng mt64
set seed `seed'
tempname tb fl
tempfile table flow
postfile `tb' str32 variant str6 farm_system_h int alt double cases double median_herd_ratio ///
    double chosen_share double median_delta_ffi_eur double mean_delta_ffi_eur ///
    double median_delta_ffi_pct_of_output0 double share_outside_stage1_support ///
    double share_above_n170_assumed double share_above_n220_assumed using "`table'", replace
postfile `fl' str32 variant str6 farm_system_h double adjacent_same_system_pairs double inside_ratio_bounds ///
    double inside_and_reference_labels double inside_and_land_within_5pct ///
    double inside_reference_land5_from_2015 double farms str9 years using "`flow'", replace
local audit ""
foreach variant of local variants {
    local lo `lo_`variant''
    local hi `hi_`variant''
    local J `J_`variant''
    use "`cases'", clear
    generate byte inside = k_observed >= ln(`lo') & k_observed <= ln(`hi')
    * sample flow by system
    quietly levelsof farm_system_h, local(systems)
    foreach s of local systems {
        preserve
        quietly keep if farm_system_h == "`s'"
        quietly count
        local n1 = r(N)
        quietly count if inside
        local n2 = r(N)
        quietly count if inside & both_reference_labels
        local n3 = r(N)
        quietly count if inside & land_within_5pct
        local n4 = r(N)
        quietly count if inside & both_reference_labels & land_within_5pct & year >= 2015
        local n5 = r(N)
        egen _tag = tag(farm_id)
        quietly count if _tag
        local n6 = r(N)
        quietly summarize year
        post `fl' ("`variant'") ("`s'") (`n1') (`n2') (`n3') (`n4') (`n5') (`n6') ("`r(min)'-`r(max)'")
        restore
    }
    keep if inside
    drop inside
    local n_inside = _N
    local refk ""
    if "`python_draws'" != "" {
        preserve
        import delimited using "`python_draws'/choice_set_`variant'.csv", clear varnames(1) asdouble colrange(1:3)
        keep case_id alt k
        rename k k_ref
        tempfile refk_file
        save "`refk_file'"
        restore
        local refk refk("`refk_file'")
    }
    srs_expand, lo(`lo') hi(`hi') j(`J') mode(chosen) models(`models') gwp(`gwp') nperlu(`n_per_lu') `refk'
    srs_check `n_inside' `J' 1
    export delimited using "`private'/choice_set_`variant'.csv", replace
    if "`variant'" == "main_J20" save "`private'/choice_set_`variant'.dta", replace
    srs_summaries `tb' `variant' `min_cell'
    quietly summarize outside_stage1_support, meanonly
    mata: st_local("o1", srs_num(st_numscalar("r(mean)")))
    quietly summarize outside_stage1_support if chosen, meanonly
    mata: st_local("o2", srs_num(st_numscalar("r(mean)")))
    local audit `"`audit'`=cond("`audit'" == "", "", ",")' "`variant'": {"cases": `n_inside', "rows": `=_N', "one_chosen_per_case": true, "chosen_equals_observed_k": true, "share_rows_outside_stage1_support": `o1', "share_chosen_outside_stage1_support": `o2'}"'
    if "`variant'" == "main_J20" local main_rows = _N
}
use "`cases'", clear
export delimited using "`private'/choice_cases.csv", replace

* --- simulation set for the 2024 policy year: same bounds, band midpoints, 2024 anchors --
use "`panel'", clear
keep if year == 2024 & econ_full_sample == 1 & ch4p_inventory_screen == 1
sort _row
generate long case_id = _n
replace year = 2025
generate double lu0 = lu_bovine
generate double area0 = pasture_ha
generate double x0 = econ_ln_sr
generate double output0 = r24_livestock_output_eur
generate double cost0 = r24_lstock_costs_eur
generate double ffi0 = r24_ffi_eur
foreach c in natmix lo hi {
    generate double ch4_`c'_kg_per_lu0 = ch4v_total_`c'_kg / lu0
}
keep case_id farm_id year farm_system_h survey_weight lu0 area0 x0 output0 cost0 ffi0 ch4_*_kg_per_lu0
order case_id farm_id year farm_system_h survey_weight lu0 area0 x0 output0 cost0 ffi0 ///
    ch4_natmix_kg_per_lu0 ch4_lo_kg_per_lu0 ch4_hi_kg_per_lu0
local nsim = _N
srs_expand, lo(`lo_main_J20') hi(`hi_main_J20') j(`J_main_J20') mode(mid) models(`models') gwp(`gwp') nperlu(`n_per_lu')
srs_check `nsim' `J_main_J20' 0
export delimited using "`private'/simulation_2024_alternatives.csv", replace
srs_summaries `tb' simulation_2024_midpoints `min_cell'
postclose `tb'
postclose `fl'
use "`flow'", clear
export delimited using "`out'/sample_flow.csv", replace
use "`table'", clear
export delimited using "`out'/alternatives_by_system_and_band.csv", replace

* --- marginal economic signal near the inherited herd: does +/-10% raise FFI? ------------
tempname sg
tempfile signal
postfile `sg' str6 farm_system_h double herd_ratio double cases double share_ffi_higher ///
    double median_delta_ffi_eur double median_delta_ffi_per_lu0_eur using "`signal'", replace
foreach s in SO1 SO2A SO2B {
    foreach r in 0.9 1.1 {
        use "`cases'", clear
        keep if farm_system_h == "`s'"
        local n = _N
        replace k_observed = 0
        srs_expand, lo(`r') hi(`r') j(1) mode(mid) models(`models') gwp(`gwp') nperlu(`n_per_lu')
        generate double per_lu = delta_ffi / lu0
        generate byte higher = delta_ffi > 0
        quietly summarize higher, meanonly
        local sh = r(mean)
        mata: st_local("m1", srs_num(srs_quantile(st_data(., "delta_ffi"), .5))); ///
            st_local("m2", srs_num(srs_quantile(st_data(., "per_lu"), .5)))
        post `sg' ("`s'") (`r') (`n') (`sh') (`m1') (`m2')
    }
}
postclose `sg'
use "`signal'", clear
export delimited using "`out'/marginal_income_signal.csv", replace

srs_sha256 "`source'"
assert "`r(sha256)'" == "`before'"
local forms ""
foreach m of local models {
    local forms `"`forms'`=cond(`"`forms'"' == "", "", ", ")'"`m'": "`form_`m''""'
}
tempname fh
file open `fh' using "outputs/checks/choice_set_audit.json", write text replace
file write `fh' "{" _n `"  "version": "choice_set_v1","' _n `"  "source_sha256": "`before'","' _n ///
    `"  "stage1_model_export_sha256": "`model_hash'","' _n `"  "stage1_forms": {`forms'},"' _n ///
    `"  "adjacent_same_system_cases": `ncases_all',"' _n `"  "zero_change_reproduces_accounts": true,"' _n ///
    `"  "variants": {`audit'},"' _n `"  "simulation_2024_farms": `nsim',"' _n `"  "seed": `seed',"' _n ///
    `"  "source_unchanged": true,"' _n `"  "anchor": "t-1 observed accounts, real 2024 euros","' _n ///
    `"  "held_fixed": "pasture (t-1), overheads, other livestock, system","' _n ///
    `"  "note": "Stage 1 coefficients use the full panel, including each case farm; a cross-fitted sensitivity is a later option.","' _n ///
    `"  "behaviour_estimated": false"' _n "}" _n
file close `fh'
display as result "Choice cases `ncases_all'; main J20 rows `main_rows'; 2024 simulation farms `nsim'."
display as result "CHOICE_SETS_COMPLETE"
log close
