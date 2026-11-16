* Available validation/accounting stages only; no fitted policy model yet.
* Run from project root, or pass the absolute root as the first argument.
version 17
clear all
set more off
args root
if `"`root'"' == "" local root "."
capture confirm file "`root'/data/processed/nfs_prepared_v0_1.dta"
if _rc {
    display as error "Prepared panel missing. Run code/1_data_preparation (run_all.ps1 -Stage data) first."
    exit 601
}
capture mkdir "`root'/logs"
capture mkdir "`root'/logs/stata"
capture erase "`root'/logs/stata/pipeline_complete.txt"
do "`root'/code/1_data_preparation/checks/validate_prepared.do" "`root'"
capture confirm file "`root'/data/processed/nfs_accounts_adjustment_v0_2.dta"
if !_rc {
    do "`root'/code/1_data_preparation/checks/validate_accounts.do" "`root'"
}
else {
    display as text "Accounting dataset not yet built; run code/1_data_preparation/03_farm_accounts.py."
}
capture confirm file "`root'/data/processed/nfs_model_foundation_v0_3.dta"
if !_rc {
    do "`root'/code/1_data_preparation/checks/validate_foundation.do" "`root'"
}
capture confirm file "`root'/data/processed/nfs_bovine_ch4_proxy_v0_4.dta"
if !_rc {
    do "`root'/code/1_data_preparation/checks/validate_methane.do" "`root'"
}
capture confirm file "`root'/data/processed/nfs_research_inputs_v0_6.dta"
if !_rc {
    do "`root'/code/1_data_preparation/checks/validate_research_inputs.do" "`root'"
}
display as result "Available validation stage completed."
display as text "Next: accounting/definition review, prices and methane factors."
display as text "No behavioural estimation or policy simulation was run. Methane proxy is provisional."
tempname completed
file open `completed' using "`root'/logs/stata/pipeline_complete.txt", write replace
file write `completed' "Available Stata stages completed on `c(current_date)' `c(current_time)'" _n
file close `completed'
