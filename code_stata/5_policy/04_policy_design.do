* Stata version of code/5_policy/04_policy_design.py (same output files).
* Aggregate facts for the destocking-design results: revenue, real cost vs transfers,
* allowance trade. Central cattle-rearing scenario, flat BAU, no HalfD. The farm-level file
* is only aggregated here; the outputs are system totals.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
capture log close _all
log using "logs/stata/04_policy_design.log", text replace
local out "outputs/policy_v2"

import delimited using "`out'/policy_paths.csv", clear varnames(1) asdouble stringcols(1 3 17/20)
keep if rearing == "central" & halfd == "False" & bau == "flat"
tempfile P
save "`P'"
import delimited using "`out'/incidence_2030.csv", clear varnames(1) asdouble stringcols(1/4 6 7)
keep if rearing == "central" & halfd == "False" & bau == "flat" & farm_system_h == "ALL"
tempfile I
save "`I'"

tempname ag
tempfile agg
postfile `ag' str12 instrument double level double price_2030 double revenue_2030_eur_m ///
    double revenue_2025_2030_eur_m double operating_loss_2030_eur_m double payment_2030_eur_m using "`agg'", replace
foreach x in "LU_tax 25" "LU_tax 50" "LU_tax 100" "LU_tax 200" "LU_tax 300" "LU_cap .05" "LU_cap .10" "LU_cap .20" ///
    "CH4_charge 50" "CH4_charge 100" "CH4_cap .10" "CH4_cap .20" {
    gettoken inst level : x
    local level = trim("`level'")
    use "`P'", clear
    keep if instrument == "`inst'" & reldif(level, `level') < 1e-12
    sort year
    local price = price[_N]
    local rev = revenue[_N] / 1e6
    quietly summarize revenue
    local revsum = r(sum) / 1e6
    use "`I'", clear
    keep if instrument == "`inst'" & reldif(level, `level') < 1e-12
    local W = represented_farms[1]
    post `ag' ("`inst'") (`level') (`price') (`rev') (`revsum') (destocking_loss_per_farm[1] * `W' / 1e6) ///
        (payment_per_farm[1] * `W' / 1e6)
}
postclose `ag'
use "`agg'", clear
export delimited using "`out'/design_aggregates_2030.csv", replace
quietly summarize price_2030 if instrument == "LU_cap" & reldif(level, .1) < 1e-12
local p10 = r(mean)
quietly summarize price_2030 if instrument == "LU_cap" & reldif(level, .2) < 1e-12
local p20 = r(mean)

import delimited using "data/processed/policy_v2/farm_results_2030_PRIVATE.csv", clear varnames(1) asdouble stringcols(2 15/18)
keep if rearing == "central" & halfd == "False" & bau == "flat" & instrument == "LU_cap"
tempfile F
save "`F'"
tempname tr
tempfile trade
postfile `tr' str8 instrument double level str6 farm_system_h double represented_farms double lu_2024 ///
    double allowances_2030 double lu_2030 double net_allowances_sold double net_sales_eur_m ///
    double share_net_sellers double share_net_buyers using "`trade'", replace
foreach level in .1 .2 {
    local price = cond(`level' == .1, `p10', `p20')
    foreach s in SO1 SO2A SO2B ALL {
        use "`F'", clear
        keep if reldif(level, `level') < 1e-12
        if "`s'" != "ALL" keep if farm_system_h == "`s'"
        mata: w = st_data(., "weight"); a = st_data(., "allocation"); l = st_data(., "lu"); l24 = st_data(., "lu24"); ///
            net = w' * (a - l); W = sum(w); ///
            st_matrix("T", (W, w' * l24, w' * a, w' * l, net, net * `price' / 1e6, ///
            (w' * (a :> l :+ 1e-8)) / W, (w' * (a :< l :- 1e-8)) / W))
        post `tr' ("LU_cap") (`level') ("`s'") (T[1,1]) (T[1,2]) (T[1,3]) (T[1,4]) (T[1,5]) (T[1,6]) (T[1,7]) (T[1,8])
    }
}
postclose `tr'
use "`trade'", clear
export delimited using "`out'/allowance_trade_2030.csv", replace
quietly summarize net_allowances_sold if farm_system_h != "ALL" & reldif(level, .1) < 1e-12
mata: st_local("bal", srs_num(st_numscalar("r(sum)")))
tempname fh
file open `fh' using "`out'/design_facts.json", write text replace
file write `fh' "{" _n `"  "note": "central cattle-rearing scenario, flat BAU, 2030","' _n ///
    `"  "trade_balances": `bal'"' _n "}" _n
file close `fh'
display as result "POLICY_DESIGN_COMPLETE"
log close
