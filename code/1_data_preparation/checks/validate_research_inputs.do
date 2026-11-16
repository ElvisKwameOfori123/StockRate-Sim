* Rebuild price links from raw CSO observations and validate enriched farm inputs.
version 17
clear all
set more off
args root
if `"`root'"' == "" local root "."
capture log close _all
log using "`root'/logs/stata/04_validate_research_inputs.log", text replace
import delimited using "`root'/data/external/cso_agricultural_raw_observations.csv", varnames(1) asdouble clear
isid year series_id source_id
reshape wide raw_index, i(year series_id) j(source_id) string
bysort series_id: egen double a0520 = max(cond(year==2020,raw_indexAHA05,.))
bysort series_id: egen double a0420 = max(cond(year==2020,raw_indexAHA04,.))
bysort series_id: egen double a0415 = max(cond(year==2015,raw_indexAHA04,.))
bysort series_id: egen double a0315 = max(cond(year==2015,raw_indexAHA03,.))
bysort series_id: egen double a0310 = max(cond(year==2010,raw_indexAHA03,.))
bysort series_id: egen double a0210 = max(cond(year==2010,raw_indexAHA02,.))
gen double linked = raw_indexAHA05*100/a0520 if inrange(year,2020,2024)
replace linked = raw_indexAHA04*100/a0420 if inrange(year,2015,2019)
replace linked = raw_indexAHA03*100/a0420*a0415/a0315 if inrange(year,2010,2014)
replace linked = raw_indexAHA02*100/a0420*a0415/a0315*a0310/a0210 if inrange(year,2000,2009)
keep if inrange(year,2000,2024)
keep year series_id linked
assert _N == 275
assert linked > 0 & linked < .
assert abs(linked-100)<1e-8 if year==2020
export delimited using "`root'/outputs/tables/cso_price_links_stata.csv", replace
reshape wide linked, i(year) j(series_id) string
tsset year
foreach s in agri_output animal_output milk cattle cattle_excalves calves agri_input feed fertiliser energy veterinary {
    gen double prior_`s' = L.linked`s'
}
tempfile independently_linked
save "`independently_linked'"
use "`root'/data/processed/nfs_research_inputs_v0_6.dta", clear
isid farm_id year
assert _N == 25448
merge m:1 year using "`independently_linked'", assert(match) nogen
foreach s in agri_output animal_output milk cattle cattle_excalves calves agri_input feed fertiliser energy veterinary {
    assert reldif(pidx_`s',linked`s')<1e-10
    assert reldif(lpidx_`s',prior_`s')<1e-10
    assert missing(lpidx_`s') if year==2000
    assert lpidx_`s'>0 & lpidx_`s'<. if year>2000
}
assert abs(cpi_dec2016_100-cpi_cso_dec2016_100)<1e-10
assert reldif(cpi_factor_2024,cpi_cso_factor_2024)<1e-10
assert cpi_source_verified==1
assert abs(cpi_cso_factor_2024-1)<1e-10 if year==2024
gen double c2024 = 121.9
assert reldif(cpi_cso_factor_2024,c2024/cpi_cso_dec2016_100)<1e-10
egen double feed2024 = max(cond(year==2024,pidx_feed,.))
egen double fert2024 = max(cond(year==2024,pidx_fertiliser,.))
assert reldif(cv24_feed_eur,purchased_feed_eur*feed2024/pidx_feed)<1e-10
assert reldif(cv24_fertiliser_eur,fert_cost_eur*fert2024/pidx_fertiliser)<1e-10
foreach v of varlist r24_* {
    local nominal = substr("`v'",5,.)
    capture confirm variable `nominal'
    if !_rc assert reldif(`v',`nominal'*cpi_cso_factor_2024)<1e-10
}
preserve
    import delimited using "`root'/data/external/methane_factors_2026_official_precision.csv", varnames(1) asdouble clear
    keep year category enteric_kg_ch4_head_year manure_kg_ch4_head_year
    rename enteric_kg_ch4_head_year e
    rename manure_kg_ch4_head_year m
    reshape wide e m, i(year) j(category) string
    tempfile cowfactors
    save "`cowfactors'"
restore
merge m:1 year using "`cowfactors'", assert(match) nogen
assert reldif(ch4_cows_enteric_kg,dairy_cows_n*edairy_cow+cattle_cows_n*esuckler_cow)<1e-10 if ch4_cow_basis_supported==1
assert reldif(ch4_cows_manure_kg,dairy_cows_n*mdairy_cow+cattle_cows_n*msuckler_cow)<1e-10 if ch4_cow_basis_supported==1
assert reldif(ch4_cows_total_kg,ch4_cows_enteric_kg+ch4_cows_manure_kg)<1e-10
assert ch4_cows_total_kg<=ch4v_total_lo_kg+1e-7 if ch4p_counts_complete==1
assert reldif(ch4_cow_share_lo,ch4_cows_total_kg/ch4v_total_hi_kg)<1e-10 if ch4v_total_hi_kg>0 & ch4v_total_hi_kg<.
foreach cat in dairy_cow suckler_cow male_lt1 female_lt1 male_1_2 female_1_2 male_gt2 female_gt2 breeding_bull dairy_incalf beef_incalf {
    gen double t`cat' = e`cat' + m`cat'
}
gen double calves_n = calf_lt6m_n + calf_6_12m_n
foreach prefix in e m t {
    local comp enteric
    if "`prefix'"=="m" local comp manure
    if "`prefix'"=="t" local comp total
    gen double base = dairy_cows_n*`prefix'dairy_cow + cattle_cows_n*`prefix'suckler_cow ///
        + male_cattle_1_2y_n*`prefix'male_1_2 + female_cattle_1_2y_n*`prefix'female_1_2 ///
        + male_cattle_gt2y_n*`prefix'male_gt2 + female_gt2_inventory_n*`prefix'female_gt2 ///
        + beef_bulls_n*`prefix'breeding_bull
    gen double central = base + calves_n*(national_calf_male_share*`prefix'male_lt1 ///
        +(1-national_calf_male_share)*`prefix'female_lt1) ///
        +heifer_incalf_n*(national_incalf_dairy_share*`prefix'dairy_incalf ///
        +(1-national_incalf_dairy_share)*`prefix'beef_incalf) if ch4p_counts_complete==1
    assert reldif(ch4v_`comp'_natmix_kg,central)<1e-10
    assert ch4v_`comp'_natmix_kg>=ch4v_`comp'_lo_kg-1e-7 if ch4p_counts_complete==1
    assert ch4v_`comp'_natmix_kg<=ch4v_`comp'_hi_kg+1e-7 if ch4p_counts_complete==1
    drop base central
}
preserve
    keep if year==2024 & ch4p_inventory_screen==1
    collapse (count) n=farm_id (mean) ch4_cows_total_kg ch4_cow_share_lo ch4_cow_share_hi, by(farm_system_h)
    export delimited using "`root'/outputs/tables/cow_component_coverage_stata.csv", replace
restore
display as result "RESEARCH_INPUTS_VALIDATED"
log close
