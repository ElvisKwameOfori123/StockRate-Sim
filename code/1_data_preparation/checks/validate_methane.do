* Arithmetic validation only. Does not approve exposure/category assumptions.
version 17
clear all
set more off
args root
if `"`root'"' == "" local root "."
capture log close _all
log using "`root'/logs/stata/03_validate_methane_proxy.log", text replace
import delimited using "`root'/data/external/methane_factors_2026_transcribed.csv", varnames(1) asdouble clear
isid year category
assert _N == 275
assert inrange(year,2000,2024)
rename enteric_kg_ch4_head_year e
rename manure_kg_ch4_head_year m
rename total_kg_ch4_head_year t
assert abs(e+m-t) < 1e-10
keep year category e m t
reshape wide e m t, i(year) j(category) string
tempfile factors
save "`factors'"
use "`root'/data/processed/nfs_bovine_ch4_proxy_v0_4.dta", clear
isid farm_id year
assert _N == 25448
merge m:1 year using "`factors'", assert(match) nogen
local countvars dairy_cows_n cattle_cows_n male_cattle_1_2y_n female_cattle_1_2y_n ///
    male_cattle_gt2y_n female_gt2_inventory_n beef_bulls_n calf_lt6m_n calf_6_12m_n heifer_incalf_n
egen missing_counts = rowmiss(`countvars')
egen smallest_count = rowmin(`countvars')
assert ch4p_counts_complete == (missing_counts == 0 & smallest_count >= 0 & smallest_count < .)
gen double calves = calf_lt6m_n + calf_6_12m_n
foreach c in e m t {
    local component enteric
    if "`c'" == "m" local component manure
    if "`c'" == "t" local component total
    gen double base = dairy_cows_n*`c'dairy_cow + cattle_cows_n*`c'suckler_cow ///
        + male_cattle_1_2y_n*`c'male_1_2 + female_cattle_1_2y_n*`c'female_1_2 ///
        + male_cattle_gt2y_n*`c'male_gt2 + female_gt2_inventory_n*`c'female_gt2 ///
        + beef_bulls_n*`c'breeding_bull
    gen double low = base + calves*min(`c'male_lt1,`c'female_lt1) ///
        + heifer_incalf_n*min(`c'dairy_incalf,`c'beef_incalf) if ch4p_counts_complete == 1
    gen double high = base + calves*max(`c'male_lt1,`c'female_lt1) ///
        + heifer_incalf_n*max(`c'dairy_incalf,`c'beef_incalf) if ch4p_counts_complete == 1
    assert reldif(ch4p_`component'_lo_kg,low) < 1e-10
    assert reldif(ch4p_`component'_hi_kg,high) < 1e-10
    drop base low high
}
assert ch4p_inventory_screen == (sample_fdn_strict == 1 & ch4p_counts_complete == 1 & abs(cattle_inventory_h_gap) <= 1.000001)
assert ch4p_exposure_approved == 0 & ch4p_mapping_approved == 0
keep if ch4p_inventory_screen == 1
collapse (count) screened_n=farm_id (mean) ch4p_enteric_lo_kg ch4p_enteric_hi_kg ///
    ch4p_manure_lo_kg ch4p_manure_hi_kg ch4p_total_lo_kg ch4p_total_hi_kg, by(year farm_system_h)
export delimited using "`root'/outputs/tables/bovine_ch4_proxy_stata.csv", replace
display as result "METHANE_PROXY_ARITHMETIC_VALIDATED"
display as text "Exposure/category interpretation remains provisional; not policy-ready."
log close
