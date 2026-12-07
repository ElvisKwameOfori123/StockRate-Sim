* Stata version of code/4_behaviour/08_taste_shifters.py (same output files).
* Taste shifters: which farmers respond differently to income and to herd contraction
* (for targeting only; not used in the policy simulations). The selected model of each system
* is re-estimated with farm and holder characteristics (previous year, NFS codebook
* definitions) interacted with income and with contraction resistance (k^2 if k<0).
* Continuous shifters are standardised within system (coefficient = effect of +1 SD).
* Optional argument: a file with Python's farm folds, to reproduce the Python run exactly.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
args python_folds
do code_stata/common.do
srs_random_file python_folds "`python_folds'" folds_08_taste_shifters.csv
do code_stata/4_behaviour/validation_tools.do
capture log close _all
log using "logs/stata/08_taste_shifters.log", text replace

local out "outputs/behaviour_v1"
local tab "outputs/tables_v2"
srs_mkdir "`tab'"
local seed 20261031
local folds 5
local last 2021
local core inc kdn2 kup2 hdn hup
local terms_L `core' dhrs
local terms_C `core' kdn2_cap kup2_cap
local shifters age poor_soil size other_grazing tillage training family_labour
local cont age size other_grazing tillage family_labour
local lab_age "Holder age (+1 SD)"
local lab_poor_soil "Poor soil (NFS soil group 3)"
local lab_size "Farm size, log UAA (+1 SD)"
local lab_other_grazing "Share of non-bovine grazing LU (+1 SD)"
local lab_tillage "Tillage share of UAA (+1 SD)"
local lab_training "Formal agricultural training"
local lab_family_labour "Unpaid family labour units (+1 SD)"
local inc ""
local res ""
foreach s of local shifters {
    local inc `inc' inc_`s'
    local res `res' kdn2_`s'
}
mata: D = invtokens(cat("`out'/extension_decision.json")', " ")

* --- previous year's characteristics ----------------------------------------------
use farm_id year holder_age soil_code uaa_ha tillage_ha lu_total lu_dairy lu_cattle ///
    farm_md_formal_agri_training_yn awu_unpaid using "data/processed/nfs_economic_inputs_v0_7.dta", clear
replace year = year + 1
generate double age = holder_age if inrange(holder_age, 18, 100)
generate double _sg = floor(soil_code / 100)
generate double poor_soil = cond(inrange(_sg, 1, 4), 0, cond(inlist(_sg, 5, 6), 1, .))
generate double size = ln(uaa_ha) if uaa_ha > 0 & !missing(uaa_ha)
generate double other_grazing = min(max(1 - (lu_dairy + lu_cattle) / lu_total, 0), 1) if lu_total > 0 & !missing(lu_total)
replace other_grazing = . if missing(lu_dairy + lu_cattle)
generate double tillage = min(max(tillage_ha / uaa_ha, 0), 1) if uaa_ha > 0 & !missing(uaa_ha) & !missing(tillage_ha)
generate double training = cond(inlist(farm_md_formal_agri_training_yn, 1, 3), 1, cond(farm_md_formal_agri_training_yn == 2, 0, .))
generate double family_labour = awu_unpaid if awu_unpaid >= 0 & !missing(awu_unpaid)
keep farm_id year `shifters'
tempfile chars
save "`chars'"

use "data/processed/behaviour_v1/bh_extension.dta", clear
generate long _row = _n
merge m:1 farm_id year using "`chars'", keep(master match) nogenerate
sort _row
egen byte _miss = rowmiss(`shifters')
by case_id, sort: egen byte _anymiss = max(_miss > 0)
keep if !_anymiss
sort _row
drop _miss _anymiss
* standardise continuous shifters within system, on one row per case
foreach v of local cont {
    by case_id (_row), sort: generate double _c = `v' if _n == 1
    by farm_system_h, sort: egen double _mu = mean(_c)
    by farm_system_h: egen double _sd = sd(_c)
    replace `v' = (`v' - _mu) / _sd
    drop _c _mu _sd
}
sort _row
foreach s of local shifters {
    generate double inc_`s' = inc * `s'
    generate double kdn2_`s' = kdn2 * `s'
}
drop _row
tempfile d
save "`d'"

* --- estimates and validation ---------------------------------------------------------
tempname cf vl
tempfile coef val
postfile `cf' str6 farm_system_h str8 model str32 term double b double se double p double ll double cases using "`coef'", replace
postfile `vl' str6 farm_system_h str8 model str20 exercise double cases double mean_loglik double uniform_loglik ///
    double rmse_lu double rmse_lu_unchanged double brier_contract double brier_contract_train_freq ///
    double predicted_contract_share double observed_contract_share double predicted_within_5pct ///
    double observed_within_5pct using "`val'", replace
set rng mt64
foreach s in SO1 SO2A SO2B {
    mata: st_local("sel", srs_jget(D, "`s'"))
    use "`d'", clear
    keep if farm_system_h == "`s'"
    set seed `seed'
    if "`python_folds'" != "" srs_folds, system(`s') folds(`folds') file("`python_folds'")
    else srs_folds, system(`s') folds(`folds')
    tempfile ds
    save "`ds'"
    foreach tag in "" "+inc" "+res" "+both" {
        local terms `terms_`sel''
        if "`tag'" == "+inc" local terms `terms' `inc'
        if "`tag'" == "+res" local terms `terms' `res'
        if "`tag'" == "+both" local terms `terms' `inc' `res'
        use "`ds'", clear
        quietly clogit chosen `terms' ibn.year#c.k, group(case_id) vce(cluster farm_id)
        local ll = e(ll)
        quietly levelsof case_id
        local n = r(r)
        foreach t of local terms {
            local z = _b[`t'] / _se[`t']
            post `cf' ("`s'") ("`sel'`tag'") ("`t'") (_b[`t']) (_se[`t']) (2 * normal(-abs(`z'))) (`ll') (`n')
        }
        foreach ex in held_out_farms backcast_2022_2024 {
            use "`ds'", clear
            srs_validate, handle(`vl') system(`s') model(`sel'`tag') terms(`terms') timing(year) ///
                folds(`folds') last(`last') exercise(`ex')
        }
    }
}
postclose `cf'
postclose `vl'
use "`coef'", clear
export delimited using "`out'/taste_shifter_coefficients.csv", replace
tempfile C
save "`C'"
use "`val'", clear
srs_export using "`out'/taste_shifter_validation.csv", names(brier_contract_train_freq brier_contract_training_frequency)
tempfile V
save "`V'"

* --- Supplementary Table S14 (csv and markdown) ------------------------------------------
capture program drop srs_cell
program define srs_cell
    * "b*** (se)" for one coefficient of the model in memory (rows of taste_shifter_coefficients)
    args model term
    quietly summarize b if model == "`model'" & term == "`term'"
    local b = r(mean)
    quietly summarize se if model == "`model'" & term == "`term'"
    local se = r(mean)
    quietly summarize p if model == "`model'" & term == "`term'"
    local p = r(mean)
    local stars = cond(`p' < .001, "***", cond(`p' < .01, "**", cond(`p' < .05, "*", "")))
    c_local cell "`=strtrim(string(`b', "%12.3f"))'`stars' (`=strtrim(string(`se', "%12.3f"))')"
end

local names Dairy "Cattle rearing" "Cattle other"
local header "Taste shifter"
foreach nm in "Dairy" "Cattle rearing" "Cattle other" {
    local header `"`header'|`nm': × income|`nm': × contraction resistance"'
}
local nrow 0
foreach k of local shifters {
    local ++nrow
    local row_`nrow' "`lab_`k''"
    foreach s in SO1 SO2A SO2B {
        use "`C'", clear
        keep if farm_system_h == "`s'"
        mata: st_local("sel", srs_jget(D, "`s'"))
        srs_cell `sel'+both inc_`k'
        local c1 "`cell'"
        srs_cell `sel'+both kdn2_`k'
        local row_`nrow' `"`row_`nrow''|`c1'|`cell'"'
    }
}
foreach tag in "" "+inc" "+res" "+both" {
    local lab = cond("`tag'" == "", "selected model", cond("`tag'" == "+inc", "shifters on income", ///
        cond("`tag'" == "+res", "shifters on contraction resistance", "shifters on both")))
    local ++nrow
    local row_`nrow' "Held-out / backcast log-lik., `lab'"
    foreach s in SO1 SO2A SO2B {
        mata: st_local("sel", srs_jget(D, "`s'"))
        use "`V'", clear
        quietly summarize mean_loglik if farm_system_h == "`s'" & model == "`sel'`tag'" & exercise == "held_out_farms"
        local h = strtrim(string(r(mean), "%12.4f"))
        quietly summarize mean_loglik if farm_system_h == "`s'" & model == "`sel'`tag'" & exercise == "backcast_2022_2024"
        local bk = strtrim(string(r(mean), "%12.4f"))
        local row_`nrow' `"`row_`nrow''|`h' / `bk'|"'
    }
}
use "`C'", clear
foreach s in SO1 SO2A SO2B {
    quietly summarize cases if farm_system_h == "`s'"
    local n_`s' = strtrim(string(r(min), "%12.0fc"))
}
tempname fh fm
file open `fh' using "`tab'/S_T14_taste_shifters.csv", write text replace
file open `fm' using "`tab'/S_T14_taste_shifters.md", write text replace
mata: st_local("csvline", invtokens(srs_csvq(srs_split(st_local("header"))), ","))
file write `fh' `"`csvline'"' _n
local mdh = subinstr(`"`header'"', "|", " | ", .)
file write `fm' "# Taste shifters in the selected behavioural models, 2015–2024" _n _n
file write `fm' `"| `mdh' |"' _n "| --- | --- | --- | --- | --- | --- | --- |" _n
forvalues r = 1/`nrow' {
    mata: st_local("csvline", invtokens(srs_csvq(srs_split(st_local("row_`r'"))), ","))
    file write `fh' `"`csvline'"' _n
    local mdr = subinstr(`"`row_`r''"', "|", " | ", .)
    file write `fm' `"| `mdr' |"' _n
}
file close `fh'
file write `fm' _n "Each system's selected model re-estimated with all shifters interacted with income and with contraction resistance (k² if k < 0), jointly; other terms as in Table 3. " ///
    "Positive income interactions: stronger response to income; positive contraction-resistance interactions: weaker resistance to herd cuts (the base term is negative). " ///
    "Characteristics from the previous year, NFS codebook definitions; continuous shifters standardised within system. Poor soil: soil group 3 (soil codes 5xx–6xx). " ///
    "Cases: dairy `n_SO1', cattle rearing `n_SO2A', cattle other `n_SO2B'. Farm-clustered SEs in parentheses. *** p<0.001, ** p<0.01, * p<0.05. " ///
    "Descriptive heterogeneity for targeting; not used in the policy simulations." _n
file close `fm'
display as result "TASTE_SHIFTERS_COMPLETE"
log close
