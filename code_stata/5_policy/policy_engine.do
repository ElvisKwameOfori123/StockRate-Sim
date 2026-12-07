* Stata (Mata) version of code/policy_engine.py: Step 3 economics + Step 4 conditional-logit
* behaviour. Each year every 2024 farm chooses a herd change k = ln(LU/LU_current) on its fixed
* 2024 pasture. Utility follows the selected Step 4 model:
*   beta * dFFI per current LU (EUR 100) - charge per current LU (EUR 100) + hours term
*   + contraction/expansion k^2 frictions + hurdles beyond +/-5% + delta_t * k.
* The choice density over k is integrated on a dense equal-width grid; the state advances by the
* expected herd. Economics use the selected Stage 1 CRE equations anchored on 2024 accounts.
* Real 2024 euros. Root finding uses the same Brent method as scipy.optimize.brentq.
*
* Use: do code_stata/5_policy/policy_engine.do, then
*   pe_prepare_base      (Stata program) builds the 2024 farm population in memory
*   pe_behaviour         (Stata program) loads behaviour coefficients into matrix PE_B
*   pe_economics         (Stata program) loads the CRE responses into matrix PE_EC
*   mata: E = pe_new(nodes, st_matrix("PE_B"), st_matrix("PE_EC"), "ch4_natmix_kg_per_lu0")
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available

* ---------------------------------------------------------------------------------------
capture program drop pe_prepare_base
program define pe_prepare_base
    * The 2024 simulation farms (one row per farm, in case order) with 2024 hours, the hours
    * elasticity and the capital index used by the leisure/capital model.
    import delimited using "data/processed/choice_set_v1/simulation_2024_alternatives.csv", clear varnames(1) asdouble
    bysort case_id (alt): keep if _n == 1
    sort case_id
    keep case_id farm_id year farm_system_h survey_weight lu0 area0 x0 output0 cost0 ffi0 ch4_*_kg_per_lu0
    generate long _row = _n
    preserve
    use farm_id year work_hours cap_bld_eur cap_mach_eur using "data/processed/nfs_economic_inputs_v0_7.dta", clear
    keep if year == 2024
    drop year
    tempfile y24
    save "`y24'"
    import delimited using "outputs/behaviour_v1/hours_equation.csv", clear varnames(1) asdouble
    keep farm_system_h theta
    tempfile th
    save "`th'"
    import delimited using "outputs/behaviour_v1/capital_index_reference.csv", clear varnames(1) asdouble
    rename (mean sd) (_ref_mean _ref_sd)
    tempfile ref
    save "`ref'"
    restore
    merge 1:1 farm_id using "`y24'", keep(master match) nogenerate
    merge m:1 farm_system_h using "`th'", keep(master match) nogenerate
    merge m:1 farm_system_h using "`ref'", keep(master match) nogenerate
    sort _row
    * missing 2024 hours: system median hours per LU times the farm's LU (flagged)
    generate double _hpl = work_hours / lu0
    bysort farm_system_h: egen double _med = median(_hpl)
    sort _row
    generate byte hours_imputed = !(work_hours > 0 & !missing(work_hours))
    generate double hours0 = cond(hours_imputed, _med * lu0, work_hours)
    generate double capz = (ln1p((cap_bld_eur + cap_mach_eur) / lu0 / 1000) - _ref_mean) / _ref_sd
    replace capz = 0 if missing(capz)
    generate byte sid = cond(farm_system_h == "SO1", 1, cond(farm_system_h == "SO2A", 2, 3))
    drop _hpl _med _ref_mean _ref_sd
end

capture program drop pe_behaviour
program define pe_behaviour
    * Matrix PE_B (3 systems x 8 terms: inc kdn2 kup2 hdn hup dhrs kdn2_cap kup2_cap).
    *   spec extension: adopted leisure/capital model per system (extension_decision.json)
    *   spec income_only, or model()/variant()/sample(): a model of stata_clogit_coefficients.csv
    * Cattle rearing's income coefficient is set by the rearing scenario.
    syntax, rearing(real) [spec(string) model(string) variant(string) sample(string)]
    preserve
    if "`spec'" == "extension" {
        mata: st_local("a1", srs_jget(invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " "), "SO1")); ///
            st_local("a2", srs_jget(invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " "), "SO2A")); ///
            st_local("a3", srs_jget(invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " "), "SO2B"))
        import delimited using "outputs/behaviour_v1/extension_clogit_coefficients.csv", clear varnames(1) asdouble stringcols(1/3)
        keep if (farm_system_h == "SO1" & model == "`a1'") | (farm_system_h == "SO2A" & model == "`a2'") | ///
            (farm_system_h == "SO2B" & model == "`a3'")
    }
    else {
        if "`model'" == "" local model A_hurdle
        if "`variant'" == "" local variant main_J20
        if "`sample'" == "" local sample main
        import delimited using "outputs/behaviour_v1/stata_clogit_coefficients.csv", clear varnames(1) asdouble stringcols(1/5)
        keep if model == "`model'" & variant == "`variant'" & sample == "`sample'"
    }
    replace term = subinstr(term, "chosen:", "", 1)
    matrix PE_B = J(3, 8, 0)
    local terms inc kdn2 kup2 hdn hup dhrs kdn2_cap kup2_cap
    local i 0
    foreach s in SO1 SO2A SO2B {
        local ++i
        local j 0
        foreach t of local terms {
            local ++j
            quietly count if farm_system_h == "`s'" & term == "`t'"
            if r(N) {
                quietly summarize b if farm_system_h == "`s'" & term == "`t'"
                matrix PE_B[`i', `j'] = r(mean)
            }
        }
    }
    matrix PE_B[2, 1] = `rearing'
    matrix colnames PE_B = `terms'
    matrix rownames PE_B = SO1 SO2A SO2B
    restore
end

capture program drop pe_economics
program define pe_economics
    * Matrix PE_EC (3 systems x 4: output b1 b2, cost b1 b2) from the selected CRE responses.
    mata: pe_load_economics("outputs/stage1_review/CRE_principal/economic_models_CRE_selected.json")
end

mata:
mata set matastrict off

struct pe_engine {
    real scalar n, N, gwp, base_year, last_year, cap_max, hurdle
    real rowvector years, arb, abb
    real colvector farm_id, sid, w, l24, area, x24, o24, c24, f24, ch4_lu, tco2e_lu
    real colvector beta, gdn, gup, hdn, hup, bhrs, h24, theta, bo1, bo2, bc1, bc2
}

struct pe_sr {
    real colvector lu, ffi, out, cost, q, w5, contract
    real matrix prob, lugrid
}

struct pe_result {
    real matrix rows, farms
}

struct pe_ctx {
    pointer(struct pe_engine scalar) scalar E
    real scalar mode, s, lam, target, basis, goal
    real colvector cur
    real rowvector delta
    real matrix bau, lcf, lcq
}

// ---- configuration -----------------------------------------------------------------
real rowvector srs_jlist(string scalar rec, string scalar key)
{
    string scalar s
    s = subinstr(subinstr(subinstr(srs_jget(rec, key), "[", ""), "]", ""), ",", " ")
    return(strtoreal(tokens(s)))
}

void pe_load_economics(string scalar file)
{
    string colvector R
    string rowvector regs
    real rowvector cof
    real matrix EC
    real scalar i, s, col
    R = srs_json_records(file)
    EC = J(3, 4, 0)
    for (i = 1; i <= rows(R); i++) {
        s = (srs_jget(R[i], "farm_system_h") == "SO1" ? 1 : (srs_jget(R[i], "farm_system_h") == "SO2A" ? 2 : 3))
        col = (srs_jget(R[i], "target") == "output" ? 1 : 3)
        regs = tokens(subinstr(subinstr(subinstr(subinstr(srs_jget(R[i], "regressors"), "[", ""), "]", ""), `"""', ""), ",", " "))
        cof = strtoreal(tokens(subinstr(subinstr(subinstr(srs_jget(R[i], "coefficients"), "[", ""), "]", ""), ",", " ")))
        EC[s, col] = select(cof, regs :== "econ_ln_sr")
        if (anyof(regs, "econ_ln_sr2")) EC[s, col + 1] = select(cof, regs :== "econ_ln_sr2")
    }
    st_matrix("PE_EC", EC)
}

// ---- the engine --------------------------------------------------------------------
struct pe_engine scalar pe_new(real scalar nodes, real matrix B, real matrix EC, string scalar ch4var)
{
    struct pe_engine scalar E
    string scalar cfg
    real colvector capz
    cfg = invtokens(cat("config/policy_v2.json")', " ")
    E.N = (nodes < . ? nodes : strtoreal(srs_jget(cfg, "grid_nodes")))
    E.years = srs_jlist(cfg, "years")
    E.base_year = strtoreal(srs_jget(cfg, "baseline_year"))
    E.last_year = E.years[cols(E.years)]
    E.arb = srs_jlist(cfg, "annual_ratio_bounds")
    E.abb = srs_jlist(cfg, "absolute_ratio_bounds")
    E.gwp = strtoreal(srs_jget(cfg, "gwp100_ch4"))
    E.cap_max = strtoreal(srs_jget(cfg, "cap_max_price"))
    E.hurdle = strtoreal(srs_jget(invtokens(cat("config/behaviour_v1.json")', " "), "hurdle_threshold"))
    E.farm_id = st_data(., "farm_id")
    E.sid = st_data(., "sid")
    E.n = rows(E.sid)
    E.w = st_data(., "survey_weight")
    E.l24 = st_data(., "lu0")
    E.area = st_data(., "area0")
    E.x24 = ln(E.l24 :/ E.area)
    E.o24 = st_data(., "output0")
    E.c24 = st_data(., "cost0")
    E.f24 = st_data(., "ffi0")
    E.ch4_lu = st_data(., ch4var)
    E.tco2e_lu = E.ch4_lu * E.gwp / 1000
    E.beta = B[E.sid, 1]
    E.hdn = B[E.sid, 4]
    E.hup = B[E.sid, 5]
    E.bhrs = B[E.sid, 6]
    capz = st_data(., "capz")
    E.gdn = B[E.sid, 2] + B[E.sid, 7] :* capz
    E.gup = B[E.sid, 3] + B[E.sid, 8] :* capz
    E.h24 = st_data(., "hours0")
    E.theta = st_data(., "theta")
    E.bo1 = EC[E.sid, 1]
    E.bo2 = EC[E.sid, 2]
    E.bc1 = EC[E.sid, 3]
    E.bc2 = EC[E.sid, 4]
    if (missing((E.l24, E.area, E.o24, E.c24, E.f24, E.ch4_lu, E.w))) _error("pe_new: missing base values")
    return(E)
}

// pre-instrument FFI, output and cost at herd L (rows idx; L is rows(idx) x m)
void pe_ffi(struct pe_engine scalar E, real colvector idx, real matrix L, real matrix f, real matrix out, real matrix cost)
{
    real matrix x
    real colvector x0
    x = ln(L :/ E.area[idx])
    x0 = E.x24[idx]
    out = E.o24[idx] :* exp(E.bo1[idx] :* (x :- x0) + E.bo2[idx] :* (x:^2 :- x0:^2))
    cost = E.c24[idx] :* exp(E.bc1[idx] :* (x :- x0) + E.bc2[idx] :* (x:^2 :- x0:^2))
    f = E.f24[idx] :+ (out :- E.o24[idx]) - (cost :- E.c24[idx])
}

struct pe_sr scalar pe_step(struct pe_engine scalar E, real colvector current, real rowvector delta,
    real scalar price, real scalar basis, real scalar lam, real colvector idx, real scalar keep)
{
    struct pe_sr scalar r
    real colvector cur, l24, lo, hi, f0, hours, dd, lse, m, o0, c0
    real rowvector u
    real matrix k, lu, f, out, cost, q, inc, charge, dhrs, v, p
    cur = current[idx]
    l24 = E.l24[idx]
    lo = rowmax((J(rows(idx), 1, ln(E.arb[1])), ln(E.abb[1] * l24 :/ cur)))
    hi = rowmin((J(rows(idx), 1, ln(E.arb[2])), ln(E.abb[2] * l24 :/ cur)))
    lo = rowmin((lo, J(rows(idx), 1, 0)))
    hi = rowmax((hi, J(rows(idx), 1, 0)))
    u = ((0..E.N-1) :+ .5) / E.N
    k = lo :+ (hi - lo) * u
    lu = cur :* exp(k)
    pe_ffi(E, idx, lu, f, out, cost)
    pe_ffi(E, idx, cur, f0, o0, c0)
    q = (basis == 0 ? lu : lu :* E.tco2e_lu[idx])
    // note: in Mata a plain / or * binds tighter than :/ and :*, hence the brackets
    inc = ((f :- f0) :/ cur) / 100
    charge = (price * q :/ cur) / 100
    hours = E.h24[idx] :* (cur :/ l24) :^ E.theta[idx]
    dhrs = (hours :* expm1(E.theta[idx] :* k) :/ cur) / 100
    dd = (delta')[E.sid[idx]]
    // utility of each alternative (built in three statements)
    v = E.beta[idx] :* (inc - charge) + E.bhrs[idx] :* dhrs + lam * E.gdn[idx] :* ((k :< 0) :* k:^2)
    v = v + E.gup[idx] :* ((k :> 0) :* k:^2) + lam * E.hdn[idx] :* (k :< ln(1 - E.hurdle))
    v = v + E.hup[idx] :* (k :> ln1p(E.hurdle)) + dd :* k
    m = rowmax(v)
    lse = m + ln(rowsum(exp(v :- m)))
    p = exp(v :- lse)
    r.lu = rowsum(p :* lu)
    r.ffi = rowsum(p :* f)
    r.out = rowsum(p :* out)
    r.cost = rowsum(p :* cost)
    r.q = rowsum(p :* q)
    r.w5 = rowsum(p :* (abs(k) :<= E.hurdle))
    r.contract = rowsum(p :* (k :< ln(1 - E.hurdle)))
    if (keep) {
        r.prob = p
        r.lugrid = lu
    }
    return(r)
}

real scalar pe_lam(struct pe_engine scalar E, real scalar year, real scalar halfD)
{
    return(halfD ? 1 - .5 * (year - E.base_year) / (E.last_year - E.base_year) : 1)
}

// objective functions for the root finder
real scalar pe_gap(real scalar x, struct pe_ctx scalar c)
{
    struct pe_sr scalar st
    struct pe_result scalar res
    real rowvector d
    real colvector idx, j
    real scalar i, Q
    if (c.mode == 1) {           // BAU calibration: system herd at its target
        d = c.delta
        d[c.s] = x
        idx = selectindex((*c.E).sid :== c.s)
        st = pe_step(*c.E, c.cur, d, 0, 0, c.lam, idx, 0)
        return((*c.E).w[idx]' * st.lu - c.target)
    }
    if (c.mode == 2) {           // cap: covered quantity at price x minus the cap
        st = pe_step(*c.E, c.cur, c.delta, x, c.basis, c.lam, (1::(*c.E).n), 0)
        return((*c.E).w' * st.q - c.target)
    }
    if (c.mode == 3) {           // common methane target: LU cap x gives the goal 2030 methane
        res = pe_run(*c.E, c.bau, 0, 0, x, 0, J(0, 1, .))
        return(res.rows[rows(res.rows), 7] - c.goal)
    }
    if (c.mode == 4) {           // least-cost benchmark: covered methane at price x minus 90% of 2024
        j = pe_argmax(c.lcf - x * c.lcq)
        Q = 0
        for (i = 1; i <= rows(j); i++) Q = Q + (*c.E).w[i] * c.lcq[i, j[i]]
        return(Q - c.target)
    }
    _error("pe_gap: unknown mode")
}

real colvector pe_argmax(real matrix A)
{
    real colvector j
    real scalar i, m, a
    j = J(rows(A), 1, 1)
    for (i = 1; i <= rows(A); i++) {
        m = A[i, 1]
        for (a = 2; a <= cols(A); a++) {
            if (A[i, a] > m) {
                m = A[i, a]
                j[i] = a
            }
        }
    }
    return(j)
}

// scipy.optimize.brentq (scipy/optimize/Zeros/brentq.c), maxiter 100
real scalar pe_brentq(pointer(real scalar function) scalar f, real scalar xa, real scalar xb,
    real scalar xtol, real scalar rtol, struct pe_ctx scalar c)
{
    real scalar xpre, xcur, xblk, fpre, fcur, fblk, spre, scur, sbis, delta, stry, dpre, dblk, i
    xpre = xa
    xcur = xb
    xblk = 0
    fblk = 0
    spre = 0
    scur = 0
    fpre = (*f)(xpre, c)
    fcur = (*f)(xcur, c)
    if (fpre == 0) return(xpre)
    if (fcur == 0) return(xcur)
    if ((fpre < 0) == (fcur < 0)) _error("brentq: f(a) and f(b) must have different signs")
    for (i = 1; i <= 100; i++) {
        if (fpre != 0 & fcur != 0 & ((fpre < 0) != (fcur < 0))) {
            xblk = xpre
            fblk = fpre
            spre = xcur - xpre
            scur = spre
        }
        if (abs(fblk) < abs(fcur)) {
            xpre = xcur
            xcur = xblk
            xblk = xpre
            fpre = fcur
            fcur = fblk
            fblk = fpre
        }
        delta = (xtol + rtol * abs(xcur)) / 2
        sbis = (xblk - xcur) / 2
        if (fcur == 0 | abs(sbis) < delta) return(xcur)
        if (abs(spre) > delta & abs(fcur) < abs(fpre)) {
            if (xpre == xblk) {
                stry = -fcur * (xcur - xpre) / (fcur - fpre)
            }
            else {
                dpre = (fpre - fcur) / (xpre - xcur)
                dblk = (fblk - fcur) / (xblk - xcur)
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre))
            }
            if (2 * abs(stry) < min((abs(spre), 3 * abs(sbis) - delta))) {
                spre = scur
                scur = stry
            }
            else {
                spre = sbis
                scur = sbis
            }
        }
        else {
            spre = sbis
            scur = sbis
        }
        xpre = xcur
        fpre = fcur
        if (abs(scur) > delta) xcur = xcur + scur
        else xcur = xcur + (sbis > 0 ? delta : -delta)
        fcur = (*f)(xcur, c)
    }
    return(xcur)
}

real scalar PE_EPS4() return(4 * epsilon(1))

// year terms so each system's weighted no-policy herd grows at the target rate (6 x 3)
real matrix pe_calibrate(struct pe_engine scalar E, real rowvector growth, real scalar halfD)
{
    struct pe_ctx scalar c
    struct pe_sr scalar st
    real matrix path
    real colvector current, idx
    real rowvector delta
    real scalar t, s, a, b
    current = E.l24
    path = J(cols(E.years), 3, 0)
    c.E = &E
    c.mode = 1
    for (t = 1; t <= cols(E.years); t++) {
        delta = J(1, 3, 0)
        c.lam = pe_lam(E, E.years[t], halfD)
        c.cur = current
        for (s = 1; s <= 3; s++) {
            idx = selectindex(E.sid :== s)
            c.s = s
            c.delta = delta
            c.target = E.w[idx]' * current[idx] * exp(growth[s])
            a = -5
            while (pe_gap(a, c) > 0) a = a * 2
            b = 5
            while (pe_gap(b, c) < 0) b = b * 2
            delta[s] = pe_brentq(&pe_gap(), a, b, 1e-12, PE_EPS4(), c)
        }
        path[t, .] = delta
        st = pe_step(E, current, delta, 0, 0, c.lam, (1::E.n), 0)
        current = st.lu
    }
    return(path)
}

// one scenario, 2025-2030. rows: year status price target quantity lu ch4_t revenue allocation
// lu_SO1 lu_SO2A lu_SO2B ch4_t_SO1 ch4_t_SO2A ch4_t_SO2B (status 1 fixed_price, 2 slack, 3 binding).
// farms (2030): lu ch4_kg preinstrument_ffi payment allocation within_5pct P1 P2 P4
struct pe_result scalar pe_run(struct pe_engine scalar E, real matrix bau, real scalar basis,
    real scalar price, real scalar cap, real scalar halfD, real colvector price_path)
{
    struct pe_result scalar res
    struct pe_ctx scalar c
    struct pe_sr scalar st
    real colvector current, q24, pay, alloc, P1, P2, P4, ch4, all, idx
    real scalar Q24, t, year, lam, status, target, p, hi, revenue, s
    real rowvector row
    current = E.l24
    q24 = (basis == 0 ? E.l24 : E.l24 :* E.tco2e_lu)
    Q24 = E.w' * q24
    all = (1::E.n)
    res.rows = J(0, 15, .)
    c.E = &E
    c.mode = 2
    c.basis = basis
    for (t = 1; t <= cols(E.years); t++) {
        year = E.years[t]
        lam = pe_lam(E, year, halfD)
        status = 1
        target = .
        p = (rows(price_path) ? price_path[t] : price)
        if (cap < .) {
            target = Q24 * (1 - cap * (year - E.base_year) / (E.last_year - E.base_year))
            c.cur = current
            c.delta = bau[t, .]
            c.lam = lam
            c.target = target
            if (pe_gap(0, c) <= 0) {
                p = 0
                status = 2
            }
            else {
                hi = 10
                while (pe_gap(hi, c) > 0 & hi < E.cap_max) hi = hi * 2
                if (pe_gap(hi, c) > 0) _error("cap infeasible below price ceiling")
                p = pe_brentq(&pe_gap(), 0, hi, 1e-9, 1e-13, c)
                status = 3
            }
        }
        st = pe_step(E, current, bau[t, .], p, basis, lam, all, 0)
        pay = p * st.q
        revenue = E.w' * pay
        alloc = (cap < . ? target * q24 / Q24 : J(E.n, 1, 0))
        P1 = st.ffi - pay
        P2 = st.ffi - pay :+ revenue / sum(E.w)
        P4 = st.ffi - pay + p * alloc
        ch4 = st.lu :* E.ch4_lu
        row = (year, status, p, target, E.w' * st.q, E.w' * st.lu, (E.w' * ch4) / 1000, revenue, E.w' * alloc)
        for (s = 1; s <= 3; s++) {
            idx = selectindex(E.sid :== s)
            row = row, E.w[idx]' * st.lu[idx]
        }
        for (s = 1; s <= 3; s++) {
            idx = selectindex(E.sid :== s)
            row = row, (E.w[idx]' * ch4[idx]) / 1000
        }
        res.rows = res.rows \ row
        if (t == cols(E.years)) res.farms = (st.lu, ch4, st.ffi, pay, alloc, st.w5, P1, P2, P4)
        current = st.lu
    }
    return(res)
}

// 2030 headline for the EUR 100/LU tax and the two 10% caps (rows: LU_tax_100 LU_cap_10 CH4_cap_10).
// columns: price_2030 lu_vs_bau_pct ch4_vs_bau_pct destocking_loss_per_farm retained_change_pct
//          grandfathered_change_pct lu_vs_bau_pct_SO1 lu_vs_bau_pct_SO2A lu_vs_bau_pct_SO2B
real matrix pe_headline(struct pe_engine scalar E, real matrix bau)
{
    struct pe_result scalar b, r
    real matrix out
    real scalar i, W, T, basis, price, cap, s
    real rowvector row
    if (rows(bau) == 0) bau = pe_calibrate(E, (0, 0, 0), 0)
    b = pe_run(E, bau, 0, 0, ., 0, J(0, 1, .))
    W = sum(E.w)
    T = rows(b.rows)
    out = J(0, 9, .)
    for (i = 1; i <= 3; i++) {
        basis = (i == 3)
        price = (i == 1 ? 100 : 0)
        cap = (i == 1 ? . : .10)
        r = pe_run(E, bau, basis, price, cap, 0, J(0, 1, .))
        row = (r.rows[T, 3], (r.rows[T, 6] / b.rows[T, 6] - 1) * 100, (r.rows[T, 7] / b.rows[T, 7] - 1) * 100,
            (E.w' * (b.farms[., 3] - r.farms[., 3])) / W,
            (E.w' * (r.farms[., 7] - b.farms[., 3])) / (E.w' * b.farms[., 3]) * 100,
            (E.w' * (r.farms[., 9] - b.farms[., 3])) / (E.w' * b.farms[., 3]) * 100)
        for (s = 1; s <= 3; s++) row = row, (r.rows[T, 9 + s] / b.rows[T, 9 + s] - 1) * 100
        out = out \ row
    }
    return(out)
}

end
