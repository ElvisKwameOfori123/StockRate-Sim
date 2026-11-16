* Run from the project root: do code/1_data_preparation/checks/validate_prepared.do
* Optional first argument: absolute project root.
version 17
clear all
set more off
args root
if `"`root'"' == "" local root "."
capture log close _all
log using "`root'/logs/stata/00_validate_prepared.log", text replace
use "`root'/data/processed/nfs_prepared_v0_1.dta", clear
assert _N == 25448
isid farm_id year
assert inrange(year,2000,2024)
xtset farm_id year
assert adjacent_previous == !missing(L.year)
assert missing(sr_bovine_pasture_l1) if adjacent_previous == 0
assert reldif(sr_bovine_pasture_l1,L.sr_bovine_pasture) < 1e-12 if adjacent_previous == 1 & !missing(L.sr_bovine_pasture)
assert sample_core2014 <= sample_candidate
assert sample_highconf <= sample_candidate
assert inlist(farm_system_h,"SO1","SO2A","SO2B") if sample_candidate == 1
assert survey_weight > 0 & pasture_ha > 0 & uaa_ha > 0 if sample_candidate == 1
assert cpi_factor_2024 > 0 & !missing(cpi_factor_2024)
assert abs(cpi_factor_2024-1) < 1e-12 if year == 2024
assert missing(r24_ffi_eur) == missing(ffi_eur)
assert reldif(r24_ffi_eur,ffi_eur*cpi_factor_2024) < 1e-12 if !missing(ffi_eur)
tab year sample_candidate
tab farm_system_h sample_core2014, missing
summarize sr_bovine_pasture sr_bovine_change ffi_eur r24_ffi_eur labour_days
display as result "PREPARATION VALIDATED. Prices, emissions and model identification remain pending."
log close
