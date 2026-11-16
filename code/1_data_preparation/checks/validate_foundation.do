* Independent checks of the additive foundation; no model or policy estimates.
version 17
clear all
set more off
args root
if `"`root'"' == "" local root "."
capture log close _all
log using "`root'/logs/stata/02_validate_foundation.log", text replace
use "`root'/data/processed/nfs_model_foundation_v0_3.dta", clear
isid farm_id year
xtset farm_id year
assert _N == 25448
assert abs(acct_totalcost_alt_gap) < .051
assert reldif(acct_directcost_diff,direct_costs_alt_eur-farm_direct_cost_eur) < 1e-10
assert reldif(farm_output_exsupport_eur,farm_output_eur-sub_total_eur) < 1e-10
assert reldif(fixed_asset_stock_eur,cap_mach_eur+cap_bld_eur) < 1e-10
assert reldif(purchased_feed_eur,feed_conc_eur+feed_bulk_eur) < 1e-10
assert female_gt2_source_rule == 0 if year < 2023
assert female_gt2_inventory_n == female_cattle_gt2y_n if year < 2023
assert reldif(female_gt2_inventory_n,female_gt2yrs_breedng_avg_no+female_gt2yrs_fattening_avg_no) < 1e-10 if year >= 2023
assert sample_fdn_strict == (sample_activity == 1 & flag_pasture_above_uaa == 0 & flag_bovine_above_total == 0 & flag_account_gap == 0)
assert sample_fdn_econ == (sample_fdn_strict == 1 & livestock_output_eur > 0 & livestock_output_eur < . & lstock_costs_eur > 0 & lstock_costs_eur < .)
assert pair_fdn_econ == (pair_same_system == 1 & sample_fdn_econ == 1 & L.sample_fdn_econ == 1)
gen byte observed = so_h_source == "OBS_REF"
assert pair_fdn_observed == (pair_fdn_econ == 1 & year >= 2015 & observed == 1 & L.observed == 1)
assert fdn_train_observed == (pair_fdn_observed == 1 & year <= 2021)
assert fdn_holdout_observed == (pair_fdn_observed == 1 & inrange(year,2022,2024))
assert fdn_train_observed + fdn_holdout_observed == pair_fdn_observed
assert fdn_mean_training_row == (sample_fdn_econ == 1 & observed == 1 & inrange(year,2014,2021))
foreach v in ln_sr_fdn ln_uaa_fdn ln_lsout_r24_fdn ln_lscost_r24_fdn {
    assert missing(l1_`v') if missing(L.year)
    assert reldif(l1_`v',L.`v') < 1e-10
    gen double source_mean = `v' if fdn_mean_training_row == 1
    bysort farm_id: egen double calculated_mean = mean(source_mean)
    assert reldif(trmean_`v',calculated_mean) < 1e-10
    drop source_mean calculated_mean
}
* Export counts independently; Python verifies every system/sample count.
preserve
    collapse (sum) sample_activity sample_fdn_strict sample_fdn_econ sample_fdn_controls ///
        pair_fdn_econ pair_fdn_observed fdn_train_observed fdn_holdout_observed ///
        pair_fdn_landstable, by(farm_system_h)
    export delimited using "`root'/outputs/tables/foundation_counts_stata.csv", replace
restore
* Descriptive scientific figure; no estimated response curves.
preserve
    keep if sample_fdn_strict == 1
    collapse (mean) sr_bovine_pasture [aw=survey_weight], by(year farm_system_h)
    twoway (line sr_bovine_pasture year if farm_system_h == "SO1") ///
        (line sr_bovine_pasture year if farm_system_h == "SO2A") ///
        (line sr_bovine_pasture year if farm_system_h == "SO2B"), ///
        legend(order(1 "Dairy" 2 "Cattle rearing" 3 "Cattle other") position(6) rows(1) size(small)) ///
        ytitle("Bovine LU per pasture hectare") xtitle("Accounting year") ///
        title("Observed stocking intensity") ///
        note("Survey-weighted annual means; changing samples; 2012 population break." ///
        "Historical system labels harmonised. Descriptive, not causal.", size(vsmall)) ///
        graphregion(color(white))
    graph export "`root'/outputs/figures/observed_stocking_intensity.png", width(1800) replace
restore
display as result "FOUNDATION_VALIDATED"
log close
