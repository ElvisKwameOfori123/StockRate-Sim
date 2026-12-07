* Stata version of code/6_results/04_distribution_tables.py (same output files).
* Within-system distribution of farm-income changes, destocking and allowance trade under the
* 10% LU cap, 2030. Reruns BAU and the 10% LU cap (central cattle-rearing scenario, flat BAU,
* no HalfD) with the adopted model, checks the farm results against the private farm file and
* the incidence table, and writes weighted aggregates only (S_T9, S_T10, S_T12).
* Survey weights throughout; quantiles are weighted and linearly interpolated.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
do code_stata/5_policy/policy_engine.do
do code_stata/6_results/table_tools.do
capture log close _all
log using "logs/stata/04_distribution_tables.log", text replace
mata: st_local("central", srs_jget(invtokens(cat("config/policy_v2.json")', " "), "central"))
pe_behaviour, rearing(`central') spec(extension)
pe_economics
* the 10% LU cap rows of the private farm file, for the check below
frame create farmchk
frame farmchk {
    import delimited using "data/processed/policy_v2/farm_results_2030_PRIVATE.csv", clear varnames(1) asdouble stringcols(2 15/18)
    keep if instrument == "LU_cap" & reldif(level, .1) < 1e-12 & rearing == "central" & halfd == "False" & bau == "flat"
    mata: PF = st_data(., ("farm_id", "lu", "payment", "allocation", "p1_retained", "p2_recycled", "p4_grandfathered"))
}
pe_prepare_base

mata:
// weighted quantile, linear interpolation on (cumsum(w) - w/2) / sum(w)
real scalar wq(real colvector x, real colvector w, real scalar q)
{
    real colvector o, xs, ws, c
    real scalar i
    o = order(x, 1)
    xs = x[o]
    ws = w[o]
    c = (runningsum(ws) - .5 * ws) / sum(ws)
    if (q <= c[1]) return(xs[1])
    if (q >= c[rows(c)]) return(xs[rows(xs)])
    for (i = 2; i <= rows(c); i++) {
        if (q <= c[i]) return(xs[i - 1] + (q - c[i - 1]) / (c[i] - c[i - 1]) * (xs[i] - xs[i - 1]))
    }
}

SYS = ("SO1", "SO2A", "SO2B", "ALL")
NAMES = ("Dairy", "Cattle rearing", "Cattle other", "All farms")
E = pe_new(., st_matrix("PE_B"), st_matrix("PE_EC"), "ch4_natmix_kg_per_lu0")
bau = pe_calibrate(E, (0, 0, 0), 0)
b = pe_run(E, bau, 0, 0, ., 0, J(0, 1, .))
f = pe_run(E, bau, 0, 0, .10, 0, J(0, 1, .))
F = f.farms
bf = b.farms[., 3]
blu = b.farms[., 1]
// columns of F: lu ch4_kg preinstrument_ffi payment allocation within_5pct P1 P2 P4

// check against the private farm file and the incidence table
pid = PF[., 1]
pos = J(rows(pid), 1, .)
for (i = 1; i <= rows(pid); i++) pos[i] = selectindex(E.farm_id :== pid[i])[1]
chk = ("lu", "payment", "allocation", "P1_retained", "P2_recycled", "P4_grandfathered")
chkc = (1, 4, 5, 7, 8, 9)
for (k = 1; k <= 6; k++) {
    a = F[pos, chkc[k]]
    bb = PF[., k + 1]
    if (any(abs(a - bb) :> 1e-6 :+ 1e-9 * abs(bb))) _error("farm check failed: " + chk[k])
}
I = srs_read_csv("outputs/policy_v2/incidence_2030.csv")
ii = ts(I, "instrument") :== "LU_cap" :& teq(I, "level", .1) :& ts(I, "rearing") :== "central" :& ts(I, "halfD") :== "False" :& ts(I, "bau") :== "flat"
rules = ("P1_retained", "P2_recycled", "P4_grandfathered")
rcol = (7, 8, 9)
for (s = 1; s <= 4; s++) {
    idx = (s == 4 ? (1::E.n) : selectindex(E.sid :== s))
    w = E.w[idx]
    for (k = 1; k <= 3; k++) {
        pct = (w' * (F[idx, rcol[k]] - bf[idx])) / (w' * bf[idx]) * 100
        if (abs(pct - tv(I, ii :& ts(I, "farm_system_h") :== SYS[s], rules[k] + "_change_pct_of_bau_ffi")) >= 1e-6) _error("incidence check failed")
    }
}
printf("checked %f farms against the private farm file and the incidence table\n", rows(pid))

// S9 and S10
rlab = ("Revenue retained", "Equal per-farm recycling", "Grandfathered allowances")
inc = J(0, 12, "")
dst = J(0, 11, "")
for (s = 1; s <= 4; s++) {
    idx = (s == 4 ? (1::E.n) : selectindex(E.sid :== s))
    w = E.w[idx]
    W = sum(w)
    posb = bf[idx] :> 0
    pi = selectindex(posb)
    for (k = 1; k <= 3; k++) {
        d = F[idx, rcol[k]] - bf[idx]
        pc = ((d :/ bf[idx]) * 100)[pi]
        inc = inc \ (NAMES[s], rlab[k], srs_fmt(rows(idx), ",.0f"), srs_fmt(W, ",.0f"), srs_fmt((w' * d) / W, ",.0f"),
            srs_fmt(wq(d, w, .5), ",.0f"), srs_fmt(wq(d, w, .1), ",.0f"), srs_fmt(wq(d, w, .9), ",.0f"),
            srs_fmt(sum(w :* (d :< 0)) / W * 100, ".0f"), srs_fmt(wq(pc, w[pi], .5), ".1f"), srs_fmt(wq(pc, w[pi], .1), ".1f"),
            srs_fmt(wq(pc, w[pi], .9), ".1f"))
    }
    kk = (F[idx, 1] :/ blu[idx] :- 1) * 100
    net = F[idx, 5] - F[idx, 1]
    dst = dst \ (NAMES[s], srs_fmt(rows(idx), ",.0f"), srs_fmt(W, ",.0f"), srs_fmt(sum(w :* !posb) / W * 100, ".0f"),
        srs_fmt(wq(kk, w, .5), ".1f"), srs_fmt(wq(kk, w, .1), ".1f"), srs_fmt(wq(kk, w, .9), ".1f"),
        srs_fmt(sum(w :* (kk :< -5)) / W * 100, ".0f"), srs_fmt(sum(w :* (net :> 0)) / W * 100, ".0f"),
        srs_fmt(sum(w :* (net :< 0)) / W * 100, ".0f"), srs_fmt(wq(net, w, .5), ".1f"))
}

// S12: the 2024 starting population
pub = srs_read_csv("outputs/figures_v2/F1_baseline_validation_source.csv")
area = st_data(., "area0")
base = J(0, 11, "")
gw = E.w' * (E.ch4_lu :* E.l24)
glu = E.w' * E.l24
for (s = 1; s <= 4; s++) {
    idx = (s == 4 ? (1::E.n) : selectindex(E.sid :== s))
    w = E.w[idx]
    W = sum(w)
    ch4 = w' * (E.ch4_lu[idx] :* E.l24[idx])
    hp = ts(pub, "system") :== NAMES[s]
    base = base \ (NAMES[s], srs_fmt(rows(idx), ",.0f"), srs_fmt(W, ",.0f"), srs_fmt((w' * E.l24[idx]) / W, ".1f"),
        srs_fmt((w' * area[idx]) / W, ".1f"), srs_fmt((w' * E.l24[idx]) / (w' * area[idx]), ".2f"),
        srs_fmt((w' * E.f24[idx]) / W / 1000, ".1f"), (tany(hp) ? srs_fmt(tv(pub, hp, "teagasc_nfs_2024_ffi_k"), ".1f") : "–"),
        srs_fmt(ch4 / (w' * E.l24[idx]) * 28 / 1000, ".2f"), srs_fmt((w' * E.l24[idx]) / glu * 100, ".1f"), srs_fmt(ch4 / gw * 100, ".1f"))
}
srs_table_write("S_T12_baseline_2024", "The 2024 starting population by farm system",
    "Covered farms observed in the 2024 NFS, weighted by survey weights. Pasture: area0 used in the economic equations. FFI: family farm income from observed 2024 accounts (real 2024 EUR); " +
    "published values from the Teagasc National Farm Survey 2024 report (Dillon et al., 2025). Methane: bovine enteric and manure methane from farm-specific inventory factors, GWP100 = 28.",
    ("System", "Sample farms", "Represented farms", "Bovine LU per farm", "Pasture ha per farm", "LU per ha", "FFI per farm, model (EUR 000)",
     "FFI per farm, NFS 2024 report (EUR 000)", "Methane per LU (t CO2e)", "Share of covered LU (%)", "Share of covered methane (%)"), base)
srs_table_write("S_T9_income_distribution", "Distribution of farm-income changes under a 10% LU cap, 2030, by system and allocation rule",
    "Change in family farm income (FFI) relative to the same farm's same-year BAU. Weighted by survey weights; P10 and P90 are weighted, interpolated percentiles. " +
    "EUR statistics include all farms; percentage statistics use farms with positive BAU FFI only (shares with BAU FFI ≤ 0 in Table S10). " +
    "Revenue retained: auction payments not returned. Equal recycling: total payments returned as an equal amount per represented farm. " +
    "Grandfathered: allowances allocated on 2024 herds, reduced linearly to the cap. Central cattle-rearing scenario, flat BAU, real 2024 EUR.",
    ("System", "Allocation", "Sample farms", "Represented farms", "Mean change (EUR/farm)", "Median change (EUR/farm)", "P10 (EUR/farm)",
     "P90 (EUR/farm)", "Farms losing income (%)", "Median change (% of BAU FFI)", "P10 (%)", "P90 (%)"), inc)
srs_table_write("S_T10_destocking_trade_distribution", "Distribution of destocking and allowance trade under a 10% LU cap, 2030, by system",
    "Herd change: 2030 herd relative to the same farm's BAU herd. Net allowance position under grandfathering: 2030 allocation minus 2030 herd (LU); " +
    "positive values are net sellers. Weighted by survey weights; percentiles weighted and interpolated. Central cattle-rearing scenario, flat BAU.",
    ("System", "Sample farms", "Represented farms", "BAU FFI ≤ 0 (% of farms)", "Median herd change (%)", "P10 herd change (%)",
     "P90 herd change (%)", "Farms cutting herd > 5% (%)", "Net allowance sellers (%)", "Net allowance buyers (%)", "Median net position (LU/farm)"), dst)
end
display as result "DISTRIBUTION_TABLES_COMPLETE"
log close
