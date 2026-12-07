* Stata version of code/5_policy/02_robustness.py (same output files).
* Robustness of the Step 5 policy results (central cattle-rearing case).
*   quick: behaviour variants carried into policy, methane-composition bounds, expected-state vs
*          particle recursion, frictionless least-cost benchmark.
*   draws: parameter uncertainty from the Step 4 cluster-robust covariance and the Stage 1 CRE
*          covariances (independent equations), conditional on the specification. Percentile
*          ranges are not policy confidence intervals.
* Usage:  do code_stata/5_policy/02_robustness.do quick [python_uniforms.csv]
*         do code_stata/5_policy/02_robustness.do draws [n] [python_draws.csv]
* Random numbers: Stata's generator by default (seed 7 for particles, 20261031 for draws). The
* optional files hold Python's random numbers, to reproduce the Python run exactly.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
args mode arg2 arg3
do code_stata/common.do
do code_stata/5_policy/policy_engine.do
capture log close _all
log using "logs/stata/02_robustness.log", text replace
srs_mkdir "outputs/robustness_v1"
local out "outputs/robustness_v1"
mata: st_local("central", srs_jget(invtokens(cat("config/policy_v2.json")', " "), "central"))

mata:
string matrix rb_rows(string scalar label, real matrix H)
{
    // headline matrix -> CSV cells with label and instrument names
    return((J(3, 1, label), ("LU_tax_100" \ "LU_cap_10" \ "CH4_cap_10"), srs_cells(H)))
}

string rowvector rb_header()
{
    return(("label", "instrument", "price_2030", "lu_vs_bau_pct", "ch4_vs_bau_pct", "destocking_loss_per_farm",
        "retained_change_pct", "grandfathered_change_pct", "lu_vs_bau_pct_SO1", "lu_vs_bau_pct_SO2A", "lu_vs_bau_pct_SO2B"))
}

// expected-state recursion vs simulated individual farm paths (R particles)
real matrix rb_particles(struct pe_engine scalar E, real scalar R, real matrix U)
{
    struct pe_result scalar r
    struct pe_sr scalar st
    real matrix bau, state, cdf, out
    real colvector u, ix, wc
    real scalar sc, t, j, i, a, basis, cap, ch4, row
    bau = pe_calibrate(E, (0, 0, 0), 0)
    out = J(0, 5, .)
    wc = E.w :* E.ch4_lu
    row = 0
    for (sc = 1; sc <= 2; sc++) {
        basis = (sc == 2)
        cap = (sc == 2 ? .10 : .)
        r = pe_run(E, bau, basis, 0, cap, 0, J(0, 1, .))
        state = J(R, 1, E.l24')
        for (t = 1; t <= cols(E.years); t++) {
            for (j = 1; j <= R; j++) {
                st = pe_step(E, state[j, .]', bau[t, .], r.rows[t, 3], basis, 1, (1::E.n), 1)
                cdf = st.prob
                for (a = 2; a <= cols(cdf); a++) cdf[., a] = cdf[., a - 1] + st.prob[., a]
                row++
                u = (rows(U) ? U[row, .]' : runiform(E.n, 1))
                ix = rowmin((rowsum(cdf :< u) :+ 1, J(E.n, 1, cols(cdf))))
                for (i = 1; i <= E.n; i++) state[j, i] = st.lugrid[i, ix[i]]
            }
            ch4 = mean(state * wc) / 1000
            out = out \ (sc, E.years[t], r.rows[t, 7], ch4, R)
        }
    }
    return(out)
}

// frictionless destocking-only benchmark: each farm maximises FFI - p*CH4 over r in [0.25, 1]
void rb_least_cost(struct pe_engine scalar E, real matrix curve, real rowvector point, real matrix share)
{
    struct pe_ctx scalar c
    real rowvector r, prices
    real matrix lu, f, out, cost, q
    real colvector j, m, fp, fm, op, cp, idx
    real scalar q24, i, p10, s, W, nodes, step
    nodes = 400
    step = (1 - E.abb[1]) / (nodes - 1)
    r = E.abb[1] :+ (0..nodes-1) * step
    r[nodes] = 1
    lu = E.l24 * r
    pe_ffi(E, (1::E.n), lu, f, out, cost)
    q = lu :* E.tco2e_lu
    q24 = E.w' * (E.l24 :* E.tco2e_lu)
    prices = (0, 10, 25, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000)
    curve = J(0, 3, .)
    for (i = 1; i <= cols(prices); i++) curve = curve \ (prices[i], rb_at(E, f, q, prices[i], q24))
    c.E = &E
    c.mode = 4
    c.lcf = f
    c.lcq = q
    c.target = .9 * q24
    p10 = pe_brentq(&pe_gap(), 0, 1e5, 1e-6, PE_EPS4(), c)
    point = (p10, rb_at(E, f, q, p10, q24)[2])
    // marginal margin per LU at the 2024 herd (numerical derivative of FFI)
    pe_ffi(E, (1::E.n), E.l24 * (1 + 1e-4), fp, op, cp)
    pe_ffi(E, (1::E.n), E.l24 * (1 - 1e-4), fm, op, cp)
    m = (fp - fm) :/ (2 * 1e-4 * E.l24)
    share = J(0, 3, .)
    for (s = 1; s <= 3; s++) {
        idx = selectindex(E.sid :== s)
        W = sum(E.w[idx])
        share = share \ (srs_quantile(m[idx], .5), (E.w[idx]' * (m[idx] :< 100)) / W, srs_quantile(m[idx] :/ E.tco2e_lu[idx], .5))
    }
}

// MU<i>, V<i>, POS<i>: drawn terms' coefficients, covariance and positions among the engine terms
void rb_pick(real scalar i, string scalar keep, string scalar terms)
{
    string rowvector nm, kp, tm
    real rowvector ix, ps
    real scalar a
    nm = st_matrixcolstripe("EB")[., 2]'
    kp = tokens(keep)
    tm = tokens(terms)
    ix = J(1, cols(kp), .)
    ps = J(1, cols(kp), .)
    for (a = 1; a <= cols(kp); a++) {
        ix[a] = selectindex(nm :== kp[a])[1]
        ps[a] = selectindex(tm :== kp[a])[1]
    }
    st_matrix("MU" + strofreal(i), st_matrix("EB")[ix])
    st_matrix("V" + strofreal(i), st_matrix("EV")[ix, ix])
    st_matrix("POS" + strofreal(i), ps)
}

string colvector rb_names(real colvector code)
{
    string colvector s
    real scalar i
    s = J(rows(code), 1, "BAU")
    for (i = 1; i <= rows(code); i++) if (code[i] == 2) s[i] = "CH4_cap_10"
    return(s)
}

// multivariate normal draw (Stata generator)
real colvector rb_mvn(real rowvector mu, real matrix V)
{
    return(mu' + cholesky(V) * rnormal(cols(mu), 1, 0, 1))
}

// parameter draws: behaviour (cluster-robust) and CRE responses, n engines on 200 nodes
void rb_draws(real scalar n, real matrix B0, real matrix EC0, real matrix PD, string scalar out)
{
    struct pe_engine scalar E
    real matrix B, EC, H, V, ROWS
    real rowvector mu, pos
    real colvector x
    real scalar i, s, a, t, col, linear
    string matrix CELLS
    ROWS = J(0, 10, .)
    CELLS = J(0, 12, "")
    for (i = 1; i <= n; i++) {
        if (rows(PD)) {
            B = rowshape(PD[i, 1..24], 3)
            EC = rowshape(PD[i, 25..36], 3)
        }
        else {
            B = J(3, 8, 0)
            for (s = 1; s <= 3; s++) {
                mu = st_matrix("MU" + strofreal(s))
                pos = st_matrix("POS" + strofreal(s))
                x = rb_mvn(mu, st_matrix("V" + strofreal(s)))
                for (a = 1; a <= cols(pos); a++) B[s, pos[a]] = x[a]
                for (a = 2; a <= 5; a++) B[s, a] = min((B[s, a], 0))
                B[s, 1] = max((B[s, 1], 0))
            }
            EC = J(3, 4, 0)
            for (s = 1; s <= 3; s++) {
                for (t = 1; t <= 2; t++) {
                    // registry order: cost then output
                    col = (t == 1 ? 3 : 1)
                    linear = (EC0[s, col + 1] == 0)
                    V = st_matrix("CV_" + ("SO1", "SO2A", "SO2B")[s] + "_" + ("cost", "output")[t])
                    if (linear) EC[s, col] = rb_mvn(EC0[s, col], V[1, 1])
                    else EC[s, col..col + 1] = rb_mvn(EC0[s, col..col + 1], V)'
                }
            }
        }
        B[2, 1] = B0[2, 1]
        E = pe_new(200, B, EC, "ch4_natmix_kg_per_lu0")
        H = pe_headline(E, J(0, 3, .))
        ROWS = ROWS \ (J(3, 1, i - 1), H)
        CELLS = CELLS \ (srs_cells(J(3, 1, i - 1)), rb_rows("draw", H))
        printf("draw %f\n", i - 1)
        displayflush()
        if (mod(i, 10) == 0 | i == n) srs_write_csv(out + "/parameter_draws_2030.csv", ("draw", rb_header()), CELLS)
    }
    rb_summary(ROWS, out)
}

// 5th, 50th and 95th percentiles by instrument (pandas groupby().quantile layout)
void rb_summary(real matrix ROWS, string scalar out)
{
    string matrix S
    real scalar g, q, j
    real rowvector qs, row
    real colvector take
    string rowvector names
    qs = (.05, .5, .95)
    names = ("CH4_cap_10", "LU_cap_10", "LU_tax_100")
    S = J(0, 11, "")
    for (g = 1; g <= 3; g++) {
        // instrument rows: 1 LU_tax_100, 2 LU_cap_10, 3 CH4_cap_10 within each draw
        take = selectindex(mod((0::rows(ROWS)-1), 3) :== (g == 1 ? 2 : (g == 2 ? 1 : 0)))
        for (q = 1; q <= 3; q++) {
            row = J(1, 9, .)
            for (j = 1; j <= 9; j++) row[j] = srs_quantile(ROWS[take, j + 1], qs[q])
            S = S \ (names[g], srs_num(qs[q]), srs_cells(row))
        }
    }
    srs_write_csv(out + "/parameter_draws_summary.csv", ("instrument", "", rb_header()[3..11]), S)
}

// (methane cut %, FFI loss per farm) at price p
real rowvector rb_at(struct pe_engine scalar E, real matrix f, real matrix q, real scalar p, real scalar q24)
{
    real colvector j
    real scalar i, Q, L
    j = pe_argmax(f - p * q)
    Q = 0
    L = 0
    for (i = 1; i <= rows(j); i++) {
        Q = Q + E.w[i] * q[i, j[i]]
        L = L + E.w[i] * (E.f24[i] - f[i, j[i]])
    }
    return(((1 - Q / q24) * 100, L / sum(E.w)))
}
end

pe_economics
* ======================================================================================
if "`mode'" == "quick" {
    srs_random_file arg2 "`arg2'" particle_uniforms.csv
    pe_prepare_base
    tempfile base
    save "`base'"
    pe_behaviour, rearing(`central') spec(extension)
    mata: B_ext = st_matrix("PE_B"); EC = st_matrix("PE_EC"); E = pe_new(., B_ext, EC, "ch4_natmix_kg_per_lu0"); ///
        CELLS = rb_rows("main: leisure/capital model", pe_headline(E, J(0, 3, .)))
    foreach v in "income-only (A, J20, 2015-24)|A_hurdle|main_J20|main" "10 alternatives|A_hurdle|J10|main" ///
        "40 alternatives|A_hurdle|J40|main" "narrow range 0.75-1.25|A_hurdle|narrow_J20|main" ///
        "in-support alternatives|A_hurdle_insupport|main_J20|main" "trend instead of year terms|B_hurdle_trend|main_J20|main" ///
        "estimated 2001-2014|A_hurdle|main_J20|hist" "estimated 2001-2024|A_hurdle|main_J20|all" {
        mata: st_local("label", srs_split(st_local("v"))[1]); st_local("m", srs_split(st_local("v"))[2]); ///
            st_local("var", srs_split(st_local("v"))[3]); st_local("smp", srs_split(st_local("v"))[4])
        pe_behaviour, rearing(`central') model(`m') variant(`var') sample(`smp')
        * the variants use the core terms only
        matrix PE_B[1, 6] = J(3, 3, 0)
        mata: E = pe_new(., st_matrix("PE_B"), EC, "ch4_natmix_kg_per_lu0"); ///
            CELLS = CELLS \ rb_rows(st_local("label"), pe_headline(E, J(0, 3, .)))
        display as text "variant `label'"
    }
    foreach comp in lo hi {
        mata: E = pe_new(., B_ext, EC, "ch4_`comp'_kg_per_lu0"); ///
            CELLS = CELLS \ rb_rows("methane composition `comp'", pe_headline(E, J(0, 3, .)))
        display as text "composition `comp'"
    }
    mata: srs_write_csv("`out'/policy_variants_2030.csv", rb_header(), CELLS)
    mata: w = st_data(., "survey_weight"); l = st_data(., "lu0"); ///
        T = (w' * (st_data(., "ch4_natmix_kg_per_lu0") :* l), w' * (st_data(., "ch4_lo_kg_per_lu0") :* l), ///
        w' * (st_data(., "ch4_hi_kg_per_lu0") :* l)) / 1000; ///
        srs_write_csv("`out'/methane_composition_totals_2024.csv", ("composition", "covered_ch4_t_2024"), ///
        (("natmix" \ "lo" \ "hi"), srs_cells(T')))
    * particle check
    if "`arg2'" != "" {
        preserve
        import delimited using "`arg2'", clear varnames(1) asdouble
        mata: U = st_data(., .)
        restore
    }
    else mata: U = J(0, 0, .)
    set rng mt64
    set seed 7
    mata: E = pe_new(., B_ext, EC, "ch4_natmix_kg_per_lu0"); P = rb_particles(E, 100, U); ///
        gap = (P[., 4] :/ P[., 3] :- 1) * 100; ///
        srs_write_csv("`out'/particle_check.csv", ("scenario", "year", "expected_state_ch4_t", "particle_mean_ch4_t", ///
        "particles", "relative_gap_pct"), (rb_names(P[., 1]), srs_cells((P[., 2..5], gap))))
    display as text "particles done"
    mata: curve = .; point = .; share = .; rb_least_cost(E, curve, point, share); ///
        srs_write_csv("`out'/least_cost_curve.csv", ("price_eur_per_tco2e", "ch4_cut_pct", "ffi_loss_per_farm"), srs_cells(curve)); ///
        srs_write_csv("`out'/marginal_margin_2024.csv", ("farm_system_h", "marginal_margin_per_lu_median", ///
        "share_margin_below_eur100_per_lu", "marginal_margin_per_tco2e_median"), (("SO1" \ "SO2A" \ "SO2B"), srs_cells(share))); ///
        st_local("p10", srs_num(point[1])); st_local("l10", srs_num(point[2])); st_local("mg", srs_num(max(abs(gap))))
    tempname fh
    file open `fh' using "`out'/quick_audit.json", write text replace
    file write `fh' "{" _n `"  "least_cost_10pct": {"' _n `"    "price_for_10pct_cut": `p10',"' _n ///
        `"    "ffi_loss_per_farm_10pct": `l10'"' _n "  }," _n `"  "max_particle_gap_pct": `mg',"' _n ///
        `"  "note": "Least-cost benchmark is frictionless and destocking-only; it bounds the farm-income cost of a 10% methane cut from below.""' _n "}" _n
    file close `fh'
}
* ======================================================================================
else if "`mode'" == "draws" {
    local n = cond("`arg2'" == "", 100, real("`arg2'"))
    srs_random_file arg3 "`arg3'" draws.csv
    pe_behaviour, rearing(`central') spec(extension)
    matrix B0 = PE_B
    * cluster-robust covariance of the main model per system (clogit, vce(cluster farm_id))
    mata: D = invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " ")
    local terms inc kdn2 kup2 hdn hup dhrs kdn2_cap kup2_cap
    tempname se
    tempfile ses
    postfile `se' str6 farm_system_h str12 term double python_se using "`ses'", replace
    local i 0
    foreach s in SO1 SO2A SO2B {
        local ++i
        mata: st_local("m", srs_jget(D, "`s'"))
        local x inc kdn2 kup2 hdn hup
        if inlist("`m'", "L", "LI", "LC") local x `x' dhrs
        if "`m'" == "LI" local x `x' inc_dhrs
        if inlist("`m'", "C", "LC") local x `x' kdn2_cap kup2_cap
        use "data/processed/behaviour_v1/bh_extension.dta", clear
        keep if farm_system_h == "`s'"
        quietly clogit chosen `x' ibn.year#c.k, group(case_id) vce(cluster farm_id)
        local keep ""
        foreach t of local terms {
            if strpos(" `x' ", " `t' ") local keep `keep' `t'
        }
        * coefficients and covariance of the drawn terms; their positions among the 8 engine terms
        matrix EB = e(b)
        matrix EV = e(V)
        mata: rb_pick(`i', "`keep'", "`terms'")
        foreach t of local keep {
            post `se' ("`s'") ("`t'") (_se[`t'])
        }
    }
    postclose `se'
    use "`ses'", clear
    export delimited using "`out'/cluster_se_reproduction.csv", replace
    * CRE covariances of the economic responses (registry order)
    import delimited using "outputs/stage1_review/CRE_FE_native_covariances.csv", clear varnames(1) asdouble stringcols(1/5)
    keep if estimator == "CRE"
    tempfile cov
    save "`cov'"
    pe_prepare_base
    if "`arg3'" != "" {
        preserve
        import delimited using "`arg3'", clear varnames(1) asdouble
        mata: PD = st_data(., .)
        restore
    }
    else mata: PD = J(0, 0, .)
    preserve
    use "`cov'", clear
    mata: CV = J(0, 0, .)
    foreach s in SO1 SO2A SO2B {
        foreach t in cost output {
            local i1 0
            foreach p1 in econ_ln_sr econ_ln_sr2 {
                local ++i1
                local i2 0
                foreach p2 in econ_ln_sr econ_ln_sr2 {
                    local ++i2
                    quietly summarize covariance if system == "`s'" & target == "`t'" & parameter1 == "`p1'" & parameter2 == "`p2'"
                    local v`i1'`i2' = cond(r(N), r(mean), 0)
                }
            }
            matrix CV_`s'_`t' = (`v11', `v12' \ `v21', `v22')
        }
    }
    restore
    set rng mt64
    set seed 20261031
    mata: rb_draws(`n', st_matrix("B0"), st_matrix("PE_EC"), PD, "`out'")
}
display as result "ROBUSTNESS_`=upper("`mode'")'_COMPLETE"
log close
