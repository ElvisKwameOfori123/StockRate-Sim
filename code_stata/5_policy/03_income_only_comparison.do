* Stata version of code/5_policy/03_income_only_comparison.py (same output files).
* Policy headline under the income-only comparison model and under the leisure/capital
* extension (adopted terms per system: dairy = hours, cattle = capital-shifted frictions).
* Cattle rearing keeps the central income scenario. Same 2024 farms for both.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
do code_stata/5_policy/policy_engine.do
capture log close _all
log using "logs/stata/03_income_only_comparison.log", text replace
local out "outputs/robustness_v1"
srs_mkdir "`out'"
mata: st_local("central", srs_jget(invtokens(cat("config/policy_v2.json")', " "), "central"))
mata: D = invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " ")

pe_economics
pe_behaviour, rearing(`central') model(A_hurdle) variant(main_J20) sample(main)
matrix B_inc = PE_B
pe_behaviour, rearing(`central') spec(extension)
matrix B_ext = PE_B
pe_prepare_base
quietly count if hours_imputed
local imputed = r(N)
quietly count if capz == 0
local capz0 = r(N)

mata:
string matrix ic_rows(string scalar label, real matrix H)
{
    return((J(3, 1, label), ("LU_tax_100" \ "LU_cap_10" \ "CH4_cap_10"), srs_cells(H)))
}
E = pe_new(., st_matrix("B_inc"), st_matrix("PE_EC"), "ch4_natmix_kg_per_lu0")
CELLS = ic_rows("income-only model", pe_headline(E, J(0, 3, .)))
E = pe_new(., st_matrix("B_ext"), st_matrix("PE_EC"), "ch4_natmix_kg_per_lu0")
CELLS = CELLS \ ic_rows("leisure/capital extension", pe_headline(E, J(0, 3, .)))
srs_write_csv("`out'/policy_extension_2030.csv", ("label", "instrument", "price_2030", "lu_vs_bau_pct", "ch4_vs_bau_pct",
    "destocking_loss_per_farm", "retained_change_pct", "grandfathered_change_pct", "lu_vs_bau_pct_SO1",
    "lu_vs_bau_pct_SO2A", "lu_vs_bau_pct_SO2B"), CELLS)
// the coefficients used, as JSON
B = st_matrix("B_ext")
terms = ("inc", "kdn2", "kup2", "hdn", "hup", "dhrs", "kdn2_cap", "kup2_cap")
sysn = ("SO1", "SO2A", "SO2B")
fh = fopen("outputs/checks/policy_extension_audit.json.tmp", "w")
fput(fh, "{")
fput(fh, `"  "adopted": {"')
for (s = 1; s <= 3; s++) fput(fh, `"    ""' + sysn[s] + `"": ""' + srs_jget(D, sysn[s]) + `"""' + (s < 3 ? "," : ""))
fput(fh, "  },")
fput(fh, `"  "coefficients": {"')
for (s = 1; s <= 3; s++) {
    fput(fh, `"    ""' + sysn[s] + `"": {"')
    for (j = 1; j <= 8; j++) fput(fh, `"      ""' + terms[j] + `"": "' + srs_num(B[s, j]) + (j < 8 ? "," : ""))
    fput(fh, "    }" + (s < 3 ? "," : ""))
}
fput(fh, "  },")
fput(fh, `"  "hours_imputed_farms": `imputed',"')
fput(fh, `"  "capital_index_missing_set_to_mean": `capz0'"')
fput(fh, "}")
fclose(fh)
end
copy "outputs/checks/policy_extension_audit.json.tmp" "outputs/checks/policy_extension_audit.json", replace
erase "outputs/checks/policy_extension_audit.json.tmp"
display as result "INCOME_ONLY_COMPARISON_COMPLETE"
log close
