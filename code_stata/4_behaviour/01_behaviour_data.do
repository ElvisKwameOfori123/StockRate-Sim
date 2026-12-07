* Stata version of code/4_behaviour/01_behaviour_data.py (same output files).
* Behaviour variables on the Step 3 choice sets. Income = FFI change per inherited bovine LU
* in EUR 100; frictions = squared proportional herd change split by direction, plus fixed
* hurdles beyond +/-5%. No coefficient is estimated here.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/01_behaviour_data.log", text replace

local hurdle 0.05
mata: cfg = invtokens(cat("config/behaviour_v1.json")', " ")
mata: st_local("cfg_hurdle", srs_jget(cfg, "hurdle_threshold"))
assert `cfg_hurdle' == `hurdle'
srs_mkdir "data/processed/behaviour_v1"
srs_mkdir "outputs/behaviour_v1"

tempname pp
tempfile counts
postfile `pp' str12 variant str6 farm_system_h str12 sample double cases using "`counts'", replace
local hashes ""
foreach v in main_J20 J10 J40 narrow_J20 {
    local src "data/processed/choice_set_v1/choice_set_`v'.csv"
    srs_sha256 "`src'"
    local hashes `"`hashes'`=cond(`"`hashes'"' == "", "", ", ")'"`v'": "`r(sha256)'""'
    import delimited using "`src'", clear varnames(1) asdouble
    confirm numeric variable case_id farm_id year alt chosen k
    confirm string variable farm_system_h
    generate double inc = delta_ffi / lu0 / 100
    generate double kdn2 = cond(k < 0, k^2, 0)
    generate double kup2 = cond(k > 0, k^2, 0)
    generate byte hdn = k < ln(1 - `hurdle')
    generate byte hup = k > ln1p(`hurdle')
    generate double trend = year - 2020
    generate byte sample_main = year >= 2015 & both_reference_labels == 1 & land_within_5pct == 1
    generate byte sample_hist = year <= 2014 & land_within_5pct == 1
    generate byte sample_all = land_within_5pct == 1
    keep if sample_all == 1
    keep case_id farm_id year farm_system_h alt chosen k inc kdn2 kup2 hdn hup trend ///
        outside_stage1_support sample_main sample_hist sample_all lu0 output0 cost0 ffi0 delta_ffi
    order case_id farm_id year farm_system_h alt chosen k inc kdn2 kup2 hdn hup trend ///
        outside_stage1_support sample_main sample_hist sample_all lu0 output0 cost0 ffi0 delta_ffi
    generate byte sys = cond(farm_system_h == "SO1", 1, cond(farm_system_h == "SO2A", 2, 3))
    save "data/processed/behaviour_v1/bh_`v'.dta", replace
    export delimited using "data/processed/behaviour_v1/bh_`v'.csv", replace
    foreach s in SO1 SO2A SO2B {
        foreach flag in sample_all sample_hist sample_main {
            quietly levelsof case_id if farm_system_h == "`s'" & `flag' == 1
            local n = r(r)
            if `n' > 0 post `pp' ("`v'") ("`s'") ("`flag'") (`n')
        }
    }
}
postclose `pp'
use "`counts'", clear
export delimited using "outputs/behaviour_v1/estimation_samples.csv", replace
tempname fh
file open `fh' using "outputs/checks/behaviour_data_audit.json", write text replace
file write `fh' "{" _n `"  "version": "behaviour_v1","' _n `"  "choice_set_sha256": {`hashes'},"' _n ///
    `"  "income_unit": "change in FFI per inherited bovine LU, in EUR 100 (real 2024)","' _n ///
    `"  "hurdle_threshold": `hurdle'"' _n "}" _n
file close `fh'
display as result "BEHAVIOUR_DATA_COMPLETE"
log close
