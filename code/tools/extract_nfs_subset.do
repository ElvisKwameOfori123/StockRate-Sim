* Extract from the harmonised NFS panel only the variables StockRate-Sim uses.
* Keeps every farm and every year (2000-2024): the model needs the panel (see
* docs/nfs_subset_used.md). Run from the StockRate-Sim folder:
*     do code/tools/extract_nfs_subset.do
* Optional: give another input and output file:
*     do code/tools/extract_nfs_subset.do "path/to/panel.dta" "path/to/subset.dta"
version `=min(19, c(stata_version))'
args infile outfile
if `"`infile'"' == "" local infile "inputs/nfs/NFS_2000_2024_harmonised_nfs_so_h14_v1.0_PANEL.dta"
if `"`outfile'"' == "" local outfile "data/nfs_subset_used_by_model.dta"

use `"`infile'"', clear

* Keys: farm (text code and number) and year
local keys FARM_CODE farm_code farm_id YE_AR year

* Farm system (as used by the model) and how it was assigned; flag for blank accounts
local system so_h so_h_source so_h_conf_tier so_observed empty_record

* Land, soil, farmer
local land UAA_SIZE TOTAL_PASTURE_HA TOTAL_TILLAGE_CROPS_HA SOIL_CODE D_SOIL_GROUP ///
    FARM_MD_AGE holder_age_h FARM_MD_FORMAL_AGRI_TRAINING_YN

* Livestock units and animal numbers by category
local stock D_TOTAL_LIVESTOCK_UNITS D_DAIRY_LSTOCK_UNITS_INCL_BULLS D_CATTLE_LIVESTOCK_UNITS ///
    D_HERD_SIZE_AVG_NO D_TOTAL_CATTLE_NO D_COWS_AVG_NO D_HEIFER_IN_CALF_AVG_NO ///
    D_CALVES_LT6MTHS_AVG_NO D_CALVES_6_12MTHS_AVG_NO D_MALE_CATTLE_1_2YRS_AVG_NO ///
    D_FEMALE_CATTLE_1_2YRS_AVG_NO D_MALE_CATTLE_GT2YRS_AVG_NO D_FEMALE_CATTLE_GT2YRS_AVG_NO ///
    FEMALE_GT2YRS_BREEDNG_AVG_NO FEMALE_GT2YRS_FATTENING_AVG_NO D_BEEF_STOCK_BULLS_AVG_NO

* Output, costs, margins and income (EUR, current prices)
local money D_FARM_GROSS_OUTPUT D_TOTAL_LIVESTOCK_GROSS_OUTPUT D_FARM_DIRECT_COSTS ///
    D_TOTAL_LIVESTOCK_DIRECT_COSTS D_TOTAL_DIRECT_COSTS_EU D_FARM_TOTAL_OVERHEAD_COSTS_EU ///
    D_TOTAL_COSTS_EU D_FARM_GROSS_MARGIN_EU D_TOTAL_LIVESTOCK_GROSS_MARGIN D_FARM_FAMILY_INCOME ///
    D_PURCHASED_CONCENTRATES_EU D_PURCHASED_BULKY_FEED_EU FERT_USED_VALUE_EU ///
    D_DEPRECIATION_OF_MACHINERY_EU D_DEPRECIATION_OF_BUILDINGS_EU D_DEPRECIATION_OF_LAND_IMPS_EU

* Capital stock
local capital D_INVESTMENT_IN_MACHINERY D_INVESTMENT_IN_BUILDINGS

* Subsidies and payments
local subsidies TOTAL_GRANTS_AND_SUBSIDIES LIVESTOCK_DIRECT_PAYMENTS DIS_AREA_CMP_ALLOW_TOT_PAY_TY_EU ///
    TILLAGE_SUBSIDIES ORGANIC_SCHEME_TOTAL_PAYMENT_EU ENVIR_PAYMENTS_h MISCELLANEOUS_h ///
    DECOUP_FOREST_DISEASE_h

* Labour
local labour D_LABOUR_UNITS_TOTAL D_LABOUR_UNITS_UNPAID HOURS_WORKED D_STANDARD_MAN_DAYS

* Survey weight
local weight UAA_WEIGHT

keep `keys' `system' `land' `stock' `money' `capital' `subsidies' `labour' `weight'
order `keys' `system' `land' `stock' `money' `capital' `subsidies' `labour' `weight'
isid farm_code year
sort farm_code year
compress
label data "NFS 2000-2024 harmonised panel: the variables StockRate-Sim uses"
save `"`outfile'"', replace
describe, short
display as result "NFS_SUBSET_COMPLETE"
