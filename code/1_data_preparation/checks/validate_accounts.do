* Independently check Python account/transition calculations in native Stata.
version 17
clear all
set more off
args root
if `"`root'"' == "" local root "."
capture log close _all
log using "`root'/logs/stata/01_accounts_and_adjustment.log", text replace
use "`root'/data/processed/nfs_accounts_adjustment_v0_2.dta", clear
isid farm_id year
xtset farm_id year
assert _N == 25448
assert reldif(acct_farm_gm_gap,farm_output_eur-farm_direct_cost_eur-gross_margin_eur) < 1e-10
assert reldif(acct_ffi_oh_gap,gross_margin_eur-overheads_eur-ffi_eur) < 1e-10
assert reldif(acct_lstock_gm_gap,livestock_output_eur-lstock_costs_eur-lstock_margin_eur) < 1e-10
gen byte stata_pair = sample_activity == 1 & L.sample_activity == 1 & !missing(L.year)
assert stata_pair == pair_activity
* Stata time-series operators cannot lag strings: encode the system first.
encode farm_system_h, gen(system_code)
gen byte stata_stable_pair = stata_pair == 1 & system_code == L.system_code
assert stata_stable_pair == pair_same_system
assert reldif(delta_bovine_lu,lu_bovine-L.lu_bovine) < 1e-10 if pair_activity == 1
assert reldif(delta_sr_pasture,sr_bovine_pasture-L.sr_bovine_pasture) < 1e-10 if pair_activity == 1
assert abs(delta_bovine_lu-lu_change_sr_component-lu_change_area_component) < 1e-8 if pair_activity == 1
assert sr_contract + sr_stable + sr_expand == 1 if pair_activity == 1
assert split_train + split_holdout == pair_same_system
gen double abs_change_sr = abs(delta_sr_pasture)
gen double sq_change_sr = delta_sr_pasture^2
gen double stata_bias = -delta_sr_pasture
tabstat acct_farm_gm_gap acct_ffi_oh_gap acct_ffi_tc_gap acct_lstock_gm_gap, stat(n p50 min max)
tab farm_system_h if sample_activity == 1
tab year pair_same_system
preserve
    keep if pair_same_system == 1
    collapse (count) n=farm_id (mean) sr_contract sr_stable sr_expand destock_1lu ///
        delta_sr_pasture delta_bovine_lu lu_change_sr_component lu_change_area_component, ///
        by(period farm_system_h)
    export delimited using "`root'/outputs/tables/observed_adjustment_stata.csv", replace
restore
preserve
    keep if pair_same_system == 1
    gen str10 split = "train" if split_train == 1
    replace split = "holdout" if split_holdout == 1
    collapse (count) n=farm_id (mean) mae=abs_change_sr mse=sq_change_sr bias=stata_bias, by(split farm_system_h)
    gen double rmse = sqrt(mse)
    export delimited using "`root'/outputs/tables/persistence_benchmark_stata.csv", replace
restore
display as result "ACCOUNTS_AND_ADJUSTMENT_VALIDATED"
log close
