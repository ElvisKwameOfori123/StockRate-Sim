* Stata version of code/5_policy/01_policy_simulation.py (same output files).
* Step 5: BAU first, then LU tax, LU cap-and-trade, methane-based comparisons and HalfD.
* Behaviour is the main (leisure/capital) model. Every scenario is compared with the same-year
* BAU of the same behavioural setting. Cattle rearing runs under low/central/high income
* scenarios. Farm results stay private; aggregate tables go to outputs/policy_v2/.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
do code_stata/5_policy/policy_engine.do
capture log close _all
log using "logs/stata/01_policy_simulation.log", text replace
srs_mkdir "outputs/policy_v2"
srs_mkdir "data/processed/policy_v2"

* historical-trend BAU: mean chosen k per system in the 2015-2024 behaviour sample
use farm_system_h k chosen sample_main using "data/processed/behaviour_v1/bh_main_J20.dta", clear
keep if sample_main == 1 & chosen == 1
matrix PE_TREND = J(1, 3, .)
local i 0
foreach s in SO1 SO2A SO2B {
    local ++i
    quietly summarize k if farm_system_h == "`s'"
    matrix PE_TREND[1, `i'] = r(mean)
}

srs_sha256 "data/processed/choice_set_v1/simulation_2024_alternatives.csv"
local base_hash "`r(sha256)'"
pe_behaviour, rearing(0) spec(extension)
pe_economics
pe_prepare_base

mata:
string scalar pe_lev(string scalar instrument, real scalar level)
{
    // the level as Python prints it in a scenario name
    if (instrument == "none") return("0.0")
    if (level == round(level)) return(strofreal(level, "%12.0f"))
    return("0" + strtrim(strofreal(level, "%12.0g")))
}

real matrix pe_incidence(struct pe_engine scalar E, real matrix farms, real matrix ref)
{
    real matrix out
    real colvector idx, w, bf, pre
    real scalar s, W, bau, j
    real rowvector row
    out = J(0, 12, .)
    for (s = 1; s <= 4; s++) {
        idx = (s == 4 ? (1::E.n) : selectindex(E.sid :== s))
        w = E.w[idx]
        W = sum(w)
        bf = ref[idx, 3]
        pre = farms[idx, 3]
        bau = w' * bf
        row = (W, bau / W, (w' * (bf - pre)) / W, (w' * farms[idx, 4]) / W,
            (w' * (farms[idx, 9] - farms[idx, 7])) / W, ((w' * farms[idx, 1]) / (w' * ref[idx, 1]) - 1) * 100)
        for (j = 7; j <= 9; j++) row = row, (w' * (farms[idx, j] - bf)) / W, (w' * (farms[idx, j] - bf)) / bau * 100
        out = out \ row
    }
    return(out)
}

void pe_policy_main(string scalar base_hash)
{
    struct pe_engine scalar E, E2
    struct pe_result scalar b, r, m, z, tr, r2, goal_res
    struct pe_ctx scalar c
    string scalar cfg, rearing, halfs, inst, name, tagbau
    string rowvector rearings, sysn, sysl, ckeys
    string matrix PS, IS, FS, tagf
    real matrix PN, IN, B0, B, EC, bau, bau_used, ref, nohalf_bf, last_farms, runs, inc, tb
    real rowvector rvals, ckv, growth
    real scalar ri, h, i, basis, price, cap, level, d, goal, W, s, nrun
    real colvector all
    cfg = invtokens(cat("config/policy_v2.json")', " ")
    rearings = ("low", "central", "high")
    rvals = (strtoreal(srs_jget(cfg, "low")), strtoreal(srs_jget(cfg, "central")), strtoreal(srs_jget(cfg, "high")))
    sysn = ("SO1", "SO2A", "SO2B", "ALL")
    sysl = ("Dairy", "Cattle rearing", "Cattle other", "All")
    // runs: instrument code (1 LU_tax 2 CH4_charge 3 LU_cap 4 CH4_cap), level
    runs = J(0, 2, .)
    for (i = 1; i <= cols(srs_jlist(cfg, "lu_tax_eur_per_lu")); i++) runs = runs \ (1, srs_jlist(cfg, "lu_tax_eur_per_lu")[i])
    for (i = 1; i <= cols(srs_jlist(cfg, "methane_charge_eur_per_tco2e")); i++) runs = runs \ (2, srs_jlist(cfg, "methane_charge_eur_per_tco2e")[i])
    for (i = 1; i <= cols(srs_jlist(cfg, "cap_reductions_2030_vs_2024")); i++) runs = runs \ (3, srs_jlist(cfg, "cap_reductions_2030_vs_2024")[i])
    for (i = 1; i <= cols(srs_jlist(cfg, "cap_reductions_2030_vs_2024")); i++) runs = runs \ (4, srs_jlist(cfg, "cap_reductions_2030_vs_2024")[i])
    B0 = st_matrix("PE_B")
    EC = st_matrix("PE_EC")
    growth = st_matrix("PE_TREND")
    PS = J(0, 6, "")
    PN = J(0, 16, .)
    IS = J(0, 6, "")
    IN = J(0, 13, .)
    FS = J(0, 19, "")
    ckeys = J(1, 0, "")
    ckv = J(1, 0, .)
    for (ri = 1; ri <= 3; ri++) {
        rearing = rearings[ri]
        B = B0
        B[2, 1] = rvals[ri]
        E = pe_new(., B, EC, "ch4_natmix_kg_per_lu0")
        all = (1::E.n)
        bau = pe_calibrate(E, (0, 0, 0), 0)
        for (h = 0; h <= 1; h++) {
            halfs = (h ? "True" : "False")
            // HalfD gets its own flat BAU: it eases policy-induced destocking, not spontaneous destocking
            bau_used = (h ? pe_calibrate(E, (0, 0, 0), 1) : bau)
            b = pe_run(E, bau_used, 0, 0, ., h, J(0, 1, .))
            if (!h) nohalf_bf = b.farms
            ref = b.farms
            pe_add_path(PS, PN, b, "BAU", rearing, halfs, "flat", "none", 0)
            for (i = 1; i <= rows(runs); i++) {
                inst = ("LU_tax", "CH4_charge", "LU_cap", "CH4_cap")[runs[i, 1]]
                level = runs[i, 2]
                basis = (runs[i, 1] == 2 | runs[i, 1] == 4)
                price = (runs[i, 1] <= 2 ? level : 0)
                cap = (runs[i, 1] >= 3 ? level : .)
                r = pe_run(E, bau_used, basis, price, cap, h, J(0, 1, .))
                pe_add_path(PS, PN, r, inst + "_" + pe_lev(inst, level), rearing, halfs, "flat", inst, level)
                pe_add_inc(IS, IN, pe_incidence(E, r.farms, ref), rearing, halfs, "flat", inst, level, sysn, sysl)
                pe_add_farms(FS, E, r.farms, rearing, halfs, "flat", inst, level)
                last_farms = r.farms
                if (rearing == "central" & !h & runs[i, 1] >= 3 & level == .10) {
                    m = pe_run(E, bau, basis, 0, ., 0, r.rows[., 3])
                    ckeys = ckeys, "matched_tax_equals_" + inst + "_10pct_max_rel_diff", inst + "_10pct_allocation_equals_target", inst + "_10pct_cleared_rel_gap"
                    ckv = ckv, max(abs(m.rows[., 5] - r.rows[., 5]) :/ r.rows[., 5]), max(abs(r.rows[., 9] - r.rows[., 4])), max(abs(r.rows[., 5] - r.rows[., 4]) :/ r.rows[., 4])
                    if (runs[i, 1] == 4) goal_res = r
                }
            }
            if (rearing == "central" & !h) {
                ckeys = ckeys, "flat_bau_max_rel_drift"
                ckv = ckv, max(abs(b.rows[., 10..12] :/ b.rows[1, 10..12] :- 1))
                z = pe_run(E, bau, 0, 0, ., 0, J(0, 1, .))
                ckeys = ckeys, "zero_tax_equals_bau_max_abs_lu"
                ckv = ckv, max(abs(z.rows[., 6] - b.rows[., 6]))
                ckeys = ckeys, "recycling_identity_max_abs"
                ckv = ckv, abs(E.w' * (last_farms[., 8] - last_farms[., 7]) - E.w' * last_farms[., 4])
            }
        }
        if (rearing == "central") {
            // HalfD sensitivity without recalibration: easing frictions also releases the BAU year terms
            r = pe_run(E, bau, 0, 0, ., 1, J(0, 1, .))
            pe_add_path(PS, PN, r, "none_0.0", rearing, "True", "flat_halfD_release", "none", 0)
            pe_add_inc(IS, IN, pe_incidence(E, r.farms, nohalf_bf), rearing, "True", "flat_halfD_release", "none", 0, sysn, sysl)
            r = pe_run(E, bau, 1, 0, .10, 1, J(0, 1, .))
            pe_add_path(PS, PN, r, "CH4_cap_0.1", rearing, "True", "flat_halfD_release", "CH4_cap", .10)
            pe_add_inc(IS, IN, pe_incidence(E, r.farms, nohalf_bf), rearing, "True", "flat_halfD_release", "CH4_cap", .10, sysn, sysl)
            // common methane target: the LU cap that cuts 2030 methane as much as the 10% methane cap
            goal = goal_res.rows[rows(goal_res.rows), 7]
            c.E = &E
            c.mode = 3
            c.bau = bau
            c.goal = goal
            d = pe_brentq(&pe_gap(), .05, .30, 1e-7, PE_EPS4(), c)
            r = pe_run(E, bau, 0, 0, d, 0, J(0, 1, .))
            pe_add_path(PS, PN, r, "LU_cap_same_CH4_" + strtrim(strofreal(d, "%9.4f")), rearing, "False", "flat", "LU_cap_same_CH4", d)
            pe_add_inc(IS, IN, pe_incidence(E, r.farms, nohalf_bf), rearing, "False", "flat", "LU_cap_same_CH4", d, sysn, sysl)
            ckeys = ckeys, "common_methane_target_lu_cap_reduction", "common_methane_target_ch4_gap_t"
            ckv = ckv, d, r.rows[rows(r.rows), 7] - goal
            // BAU sensitivity: historical-trend reference for two headline instruments
            tb = pe_calibrate(E, growth, 0)
            tr = pe_run(E, tb, 0, 0, ., 0, J(0, 1, .))
            pe_add_path(PS, PN, tr, "BAU_trend", rearing, "False", "historical_trend", "none", 0)
            r = pe_run(E, tb, 0, 100, ., 0, J(0, 1, .))
            pe_add_path(PS, PN, r, "LU_tax_100", rearing, "False", "historical_trend", "LU_tax", 100)
            pe_add_inc(IS, IN, pe_incidence(E, r.farms, tr.farms), rearing, "False", "historical_trend", "LU_tax", 100, sysn, sysl)
            r = pe_run(E, tb, 1, 0, .10, 0, J(0, 1, .))
            pe_add_path(PS, PN, r, "CH4_cap_0.1", rearing, "False", "historical_trend", "CH4_cap", .10)
            pe_add_inc(IS, IN, pe_incidence(E, r.farms, tr.farms), rearing, "False", "historical_trend", "CH4_cap", .10, sysn, sysl)
            // grid check on the headline methane cap
            E2 = pe_new(2 * E.N, B, EC, "ch4_natmix_kg_per_lu0")
            r2 = pe_run(E2, pe_calibrate(E2, (0, 0, 0), 0), 1, 0, .10, 0, J(0, 1, .))
            ckeys = ckeys, "grid_doubling_CH4_cap_10pct_max_rel_price_diff"
            ckv = ckv, max(abs(r2.rows[., 3] - goal_res.rows[., 3]) :/ rowmax((goal_res.rows[., 3], J(rows(goal_res.rows), 1, 1))))
        }
        printf("rearing %s done\n", rearing)
        displayflush()
    }
    // policy paths
    srs_write_csv("outputs/policy_v2/policy_paths.csv",
        ("scenario", "year", "status", "price", "target", "quantity", "lu", "ch4_t", "revenue", "allocation",
         "lu_SO1", "lu_SO2A", "lu_SO2B", "ch4_t_SO1", "ch4_t_SO2A", "ch4_t_SO2B", "rearing", "halfD", "bau", "instrument", "level"),
        (PS[., 1], srs_cells(PN[., 1]), PS[., 2], srs_cells(PN[., 3..15]), PS[., 3..6], srs_cells(PN[., 16])))
    srs_write_csv("outputs/policy_v2/incidence_2030.csv",
        ("rearing", "halfD", "bau", "instrument", "level", "farm_system_h", "system", "represented_farms", "bau_ffi_per_farm",
         "destocking_loss_per_farm", "payment_per_farm", "allocation_value_per_farm", "herd_change_vs_bau_pct",
         "P1_retained_change_per_farm", "P1_retained_change_pct_of_bau_ffi", "P2_recycled_change_per_farm",
         "P2_recycled_change_pct_of_bau_ffi", "P4_grandfathered_change_per_farm", "P4_grandfathered_change_pct_of_bau_ffi"),
        (IS[., 1..4], srs_cells(IN[., 1]), IS[., 5..6], srs_cells(IN[., 2..13])))
    srs_write_csv("data/processed/policy_v2/farm_results_2030_PRIVATE.csv",
        ("farm_id", "farm_system_h", "weight", "lu24", "lu", "ch4_kg", "ffi24", "preinstrument_ffi", "payment", "allocation",
         "within_5pct", "P1_retained", "P2_recycled", "P4_grandfathered", "rearing", "halfD", "bau", "instrument", "level"), FS)
    // checks
    W = sum(E.w)
    fh = fopen("outputs/policy_v2/engine_checks.json.tmp", "w")
    fput(fh, "{")
    fput(fh, `"  "base_sha256": ""' + base_hash + `"","')
    fput(fh, `"  "farms": "' + strofreal(E.n) + ",")
    fput(fh, `"  "represented_farms": "' + srs_num(W) + ",")
    for (i = 1; i <= cols(ckeys); i++) fput(fh, `"  ""' + ckeys[i] + `"": "' + srs_num(ckv[i]) + (i < cols(ckeys) ? "," : ""))
    fput(fh, "}")
    fclose(fh)
}

void pe_add_path(string matrix PS, real matrix PN, struct pe_result scalar r, string scalar scenario,
    string scalar rearing, string scalar halfD, string scalar bau, string scalar inst, real scalar level)
{
    real scalar t
    string scalar status
    for (t = 1; t <= rows(r.rows); t++) {
        status = ("fixed_price", "slack", "binding")[r.rows[t, 2]]
        PS = PS \ (scenario, status, rearing, halfD, bau, inst)
        PN = PN \ (r.rows[t, .], level)
    }
}

void pe_add_inc(string matrix IS, real matrix IN, real matrix inc, string scalar rearing, string scalar halfD,
    string scalar bau, string scalar inst, real scalar level, string rowvector sysn, string rowvector sysl)
{
    real scalar s
    for (s = 1; s <= 4; s++) {
        IS = IS \ (rearing, halfD, bau, inst, sysn[s], sysl[s])
        IN = IN \ (level, inc[s, .])
    }
}

void pe_add_farms(string matrix FS, struct pe_engine scalar E, real matrix f, string scalar rearing,
    string scalar halfD, string scalar bau, string scalar inst, real scalar level)
{
    string colvector sysn
    sysn = ("SO1" \ "SO2A" \ "SO2B")[E.sid]
    FS = FS \ (srs_cells(E.farm_id), sysn, srs_cells((E.w, E.l24, f[., 1], f[., 2], E.f24, f[., 3], f[., 4], f[., 5], f[., 6], f[., 7], f[., 8], f[., 9])),
        J(E.n, 1, rearing), J(E.n, 1, halfD), J(E.n, 1, bau), J(E.n, 1, inst), J(E.n, 1, srs_num(level)))
}
end

mata: pe_policy_main("`base_hash'")
* write the checks file through Stata (keeps the line endings consistent)
copy "outputs/policy_v2/engine_checks.json.tmp" "outputs/policy_v2/engine_checks.json", replace
erase "outputs/policy_v2/engine_checks.json.tmp"
display as result "POLICY_SIMULATION_COMPLETE"
log close
