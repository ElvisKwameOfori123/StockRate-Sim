* Stata version of code/6_results/02_tables.py (same output files).
* Paper tables (markdown + CSV) from aggregate Stage 1, Step 4 and Step 5 outputs,
* written to outputs/tables_v2/.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
do code_stata/6_results/table_tools.do
capture log close _all
log using "logs/stata/02_tables.log", text replace
srs_mkdir "outputs/tables_v2"

* choice cases per system in the leisure/capital sample (for Table 2b)
use farm_system_h case_id using "data/processed/behaviour_v1/bh_extension.dta", clear
bysort farm_system_h case_id: keep if _n == 1
matrix EXT_CASES = J(1, 3, .)
local i 0
foreach s in SO1 SO2A SO2B {
    local ++i
    quietly count if farm_system_h == "`s'"
    matrix EXT_CASES[1, `i'] = r(N)
}

mata:
SYS = ("SO1", "SO2A", "SO2B")
NAMES = ("Dairy", "Cattle rearing", "Cattle other")

// ---- Table 1: Stage 1 CRE equations --------------------------------------------------
c = srs_read_csv("outputs/stage1_review/CRE_FE_native_coefficients.csv")
e = srs_read_csv("outputs/stage1_review/CRE_principal/principal_elasticity_intervals.csv")
pars = ("econ_ln_sr", "econ_ln_sr2", "econ_ln_pasture", "econ_asinh_other")
labs = ("ln stocking rate", "(ln stocking rate)^2", "ln pasture ha", "asinh other grazing LU")
header = "Term"
for (s = 1; s <= 3; s++) for (t = 1; t <= 2; t++) header = header, NAMES[s] + " " + ("output", "cost")[t]
cells = J(0, 7, "")
for (p = 1; p <= 4; p++) {
    row = labs[p]
    for (s = 1; s <= 3; s++) {
        for (t = 1; t <= 2; t++) {
            sel = ts(c, "estimator") :== "CRE" :& ts(c, "system") :== SYS[s] :& ts(c, "target") :== ("output", "cost")[t] :& ts(c, "parameter") :== pars[p]
            row = row, (tany(sel) ? tcell(tv(c, sel, "coefficient"), tv(c, sel, "se")) : "")
        }
    }
    cells = cells \ row
}
row = "SR elasticity at median [95% CI]"
for (s = 1; s <= 3; s++) {
    for (t = 1; t <= 2; t++) {
        sel = ts(e, "system") :== SYS[s] :& ts(e, "target") :== ("output", "cost")[t] :& ts(e, "location") :== "p50"
        row = row, srs_fmt(tv(e, sel, "elasticity"), ".3f") + " [" + srs_fmt(tv(e, sel, "ci_lo"), ".3f") + ", " + srs_fmt(tv(e, sel, "ci_hi"), ".3f") + "]"
    }
}
cells = cells \ row
srs_table_write("T1_stage1_CRE", "Stage 1: livestock output and direct-cost equations (Mundlak CRE, 2000-2024)",
    "Dependent variables: log livestock gross output and log livestock direct costs (real 2024 EUR). Within-farm (CRE) coefficients; farm and year effects and Mundlak means not shown. Farm-clustered SEs in parentheses. *** p<0.001, ** p<0.01, * p<0.05.",
    header, cells)

// ---- Tables 2-4: income-only behaviour model ---------------------------------------------
sc = srs_read_csv("outputs/behaviour_v1/stata_clogit_coefficients.csv")
sc[., tc(sc, "term")] = subinstr(sc[., tc(sc, "term")], "chosen:", "")
mm = ts(sc, "model") :== "A_hurdle" :& ts(sc, "variant") :== "main_J20" :& ts(sc, "sample") :== "main"
terms = ("inc", "kdn2", "kup2", "hdn", "hup")
labs = ("Income change per inherited LU (EUR 100)", "Contraction friction (k^2, k<0)", "Expansion friction (k^2, k>0)",
    "Contraction hurdle (>5% cut)", "Expansion hurdle (>5% rise)")
cells = J(0, 4, "")
for (k = 1; k <= 5; k++) {
    row = labs[k]
    for (s = 1; s <= 3; s++) {
        sel = mm :& ts(sc, "farm_system_h") :== SYS[s] :& ts(sc, "term") :== terms[k]
        row = row, tcell(tv(sc, sel, "b"), tv(sc, sel, "se"))
    }
    cells = cells \ row
}
ns = srs_read_csv("outputs/behaviour_v1/estimation_samples.csv")
row1 = "Choice cases"
row2 = "Farms (clusters)"
row3 = "Log-likelihood"
for (s = 1; s <= 3; s++) {
    row1 = row1, srs_fmt(tv(ns, ts(ns, "variant") :== "main_J20" :& ts(ns, "sample") :== "sample_main" :& ts(ns, "farm_system_h") :== SYS[s], "cases"), ",.0f")
    row2 = row2, srs_fmt(tv(sc, mm :& ts(sc, "farm_system_h") :== SYS[s], "farms"), ",.0f")
    row3 = row3, srs_fmt(tv(sc, mm :& ts(sc, "farm_system_h") :== SYS[s], "ll"), ".1f")
}
cells = cells \ row1 \ row2 \ row3
srs_table_write("T2_behaviour_clogit", "Farmer herd adjustment: conditional logit over 20 herd-change alternatives, 2015-2024",
    "Income-only comparison model, estimated on the main 2015-2024 sample. Year-specific terms on k not shown. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.",
    ("Term", NAMES), cells)

is = srs_read_csv("outputs/behaviour_v1/interpretable_summary.csv")
qlabs = ("Money-equivalent friction, 10% cut (EUR/LU)", "Money-equivalent friction, 10% expansion (EUR/LU)", "One-year herd response to EUR 100/LU (%)")
qcols = ("money_equivalent_friction_cut_10pct_eur_per_lu", "money_equivalent_friction_expand_10pct_eur_per_lu", "one_year_herd_response_pct_to_eur100_per_lu")
cells = J(0, 4, "")
for (k = 1; k <= 3; k++) {
    row = qlabs[k]
    for (s = 1; s <= 3; s++) {
        v = tv(is, ts(is, "model") :== "A_hurdle" :& ts(is, "farm_system_h") :== SYS[s], qcols[k])
        row = row, ((v >= . | SYS[s] == "SO2A") ? "–" : srs_fmt(v, (k <= 2 ? ".0f" : ".2f")))
    }
    cells = cells \ row
}
srs_table_write("T3_behaviour_interpretation", "Behavioural results in comparable units",
    "Income-only model. Money equivalents are model-implied monetary equivalents of reduced-form adjustment resistance (friction and hurdle utility divided by the income coefficient), not costs farmers pay. –: not reported because the cattle-rearing income coefficient is negative.",
    ("Quantity", NAMES), cells)

specs = ("A_hurdle", "main_J20", "main", "Main (20 alternatives)" \ "A_hurdle", "J10", "main", "10 alternatives" \
    "A_hurdle", "J40", "main", "40 alternatives" \ "A_hurdle", "narrow_J20", "main", "Narrow range 0.75-1.25" \
    "A_hurdle_insupport", "main_J20", "main", "In-support alternatives only" \
    "B_hurdle_trend", "main_J20", "main", "Trend instead of year terms" \
    "A_hurdle", "main_J20", "hist", "Estimated 2001-2014" \ "A_hurdle", "main_J20", "all", "Estimated 2001-2024")
cells = J(0, 4, "")
for (k = 1; k <= rows(specs); k++) {
    row = specs[k, 4]
    for (s = 1; s <= 3; s++) {
        sel = ts(sc, "term") :== "inc" :& ts(sc, "farm_system_h") :== SYS[s] :& ts(sc, "model") :== specs[k, 1] :&
            ts(sc, "variant") :== specs[k, 2] :& ts(sc, "sample") :== specs[k, 3]
        row = row, tcell(tv(sc, sel, "b"), tv(sc, sel, "se"))
    }
    cells = cells \ row
}
mx = srs_read_csv("outputs/behaviour_v1/stata_mixed_logit_income.csv")
mx[., tc(mx, "term")] = subinstr(mx[., tc(mx, "term")], "alt:", "")
row1 = "Mixed logit: mean income"
row2 = "Mixed logit: SD income"
for (s = 1; s <= 3; s++) {
    sel = ts(mx, "farm_system_h") :== SYS[s] :& ts(mx, "term") :== "inc"
    row1 = row1, tcell(tv(mx, sel, "b"), tv(mx, sel, "se"))
    sel = ts(mx, "farm_system_h") :== SYS[s] :& strpos(ts(mx, "term"), "sd") :> 0
    row2 = row2, tcell(tv(mx, sel, "b"), tv(mx, sel, "se"))
}
cells = cells \ row1 \ row2
srs_table_write("T4_behaviour_robustness", "Income coefficient across specifications",
    "Each row re-estimates the conditional logit. Farm-clustered SEs in parentheses.", ("Specification", NAMES), cells)

// ---- Tables 2b and 3b: selected leisure/capital models -------------------------------------
xs = srs_read_csv("outputs/behaviour_v1/extension_clogit_coefficients.csv")
xs[., tc(xs, "term")] = subinstr(xs[., tc(xs, "term")], "chosen:", "")
D = invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " ")
adopted = (srs_jget(D, "SO1"), srs_jget(D, "SO2A"), srs_jget(D, "SO2B"))
terms = ("inc", "dhrs", "kdn2", "kup2", "kdn2_cap", "kup2_cap", "hdn", "hup")
labs = ("Income change per inherited LU (EUR 100)", "Farmer's hours per inherited LU (100 h)", "Contraction resistance (k² if k < 0)",
    "Expansion resistance (k² if k > 0)", "Capital × contraction resistance", "Capital × expansion resistance",
    "Contraction hurdle (cut > 5%)", "Expansion hurdle (rise > 5%)")
cells = J(0, 4, "")
for (k = 1; k <= 8; k++) {
    row = labs[k]
    for (s = 1; s <= 3; s++) {
        sel = ts(xs, "farm_system_h") :== SYS[s] :& ts(xs, "model") :== adopted[s] :& ts(xs, "term") :== terms[k]
        row = row, (tany(sel) ? tcell(tv(xs, sel, "b"), tv(xs, sel, "se")) : "–")
    }
    cells = cells \ row
}
row1 = "Choice cases"
row2 = "Farms"
row3 = "Log-likelihood"
ec = st_matrix("EXT_CASES")
for (s = 1; s <= 3; s++) {
    sel = ts(xs, "farm_system_h") :== SYS[s] :& ts(xs, "model") :== adopted[s]
    row1 = row1, srs_fmt(ec[s], ",.0f")
    row2 = row2, srs_fmt(tv(xs, sel, "farms"), ",.0f")
    row3 = row3, srs_fmt(tv(xs, sel, "ll"), ".1f")
}
cells = cells \ row1 \ row2 \ row3
he = srs_read_csv("outputs/behaviour_v1/hours_equation.csv")
theta1 = tv(he, ts(he, "farm_system_h") :== "SO1", "theta")
srs_table_write("T2b_behaviour_main_leisure_capital", "Selected behavioural models: conditional logit over 20 herd-change alternatives, 2015-2024",
    "Specifications selected by held-out-farm and 2022-2024 backcast performance: dairy includes the principal farmer's hours; cattle rearing and cattle other include capital-dependent adjustment resistance. –: term not in the selected specification. " +
    "Hours change from a within-farm hours elasticity of " + srs_fmt(theta1, ".3f") + " (dairy). Capital: buildings and machinery replacement value per inherited LU, log, standardised within system. " +
    "The contemporary cattle-rearing income coefficient is not used in policy simulations; scenario values are applied. Year-specific terms on k not shown. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.",
    ("Variable", NAMES), cells)

P = srs_read_csv("outputs/policy_v2/policy_paths.csv")
y = teq(P, "year", 2025) :& ts(P, "rearing") :== "central" :& ts(P, "bau") :== "flat" :& ts(P, "halfD") :== "False"
b0 = y :& ts(P, "instrument") :== "none"
t1 = y :& ts(P, "instrument") :== "LU_tax" :& teq(P, "level", 100)
cells = J(0, 4, "")
qd = ("10% herd reduction (EUR per LU)", "10% herd expansion (EUR per LU)", "10% herd reduction, capital +1 SD (EUR per LU)")
for (k = 1; k <= 3; k++) {
    row = qd[k]
    kk = (k == 2 ? ln(1.1) : ln(.9))
    fr = (k == 2 ? "kup2" : "kdn2")
    hu = (k == 2 ? "hup" : "hdn")
    z = (k == 3)
    for (s = 1; s <= 3; s++) {
        g = ts(xs, "farm_system_h") :== SYS[s] :& ts(xs, "model") :== adopted[s]
        beta = (SYS[s] == "SO2A" ? 0.373 : tv(xs, g :& ts(xs, "term") :== "inc", "b"))
        hascap = tany(g :& ts(xs, "term") :== fr + "_cap")
        if (z & !hascap) {
            row = row, "–"
            continue
        }
        capb = (hascap ? tv(xs, g :& ts(xs, "term") :== fr + "_cap", "b") : 0)
        row = row, srs_fmt(-((tv(xs, g :& ts(xs, "term") :== fr, "b") + z * capb) * kk^2 + tv(xs, g :& ts(xs, "term") :== hu, "b")) / beta * 100, ".0f")
    }
    cells = cells \ row
}
row1 = "Implied value of the farmer's time (EUR per hour)"
row2 = "First-year herd change under EUR 100/LU (% vs BAU)"
for (s = 1; s <= 3; s++) {
    g = ts(xs, "farm_system_h") :== SYS[s] :& ts(xs, "model") :== adopted[s]
    beta = (SYS[s] == "SO2A" ? 0.373 : tv(xs, g :& ts(xs, "term") :== "inc", "b"))
    row1 = row1, (tany(g :& ts(xs, "term") :== "dhrs") ? srs_fmt(-tv(xs, g :& ts(xs, "term") :== "dhrs", "b") / beta, ".1f") : "–")
    row2 = row2, srs_fmt((tv(P, t1, "lu_" + SYS[s]) / tv(P, b0, "lu_" + SYS[s]) - 1) * 100, ".2f")
}
cells = cells \ row1 \ row2
srs_table_write("T3b_behaviour_main_interpretation", "Selected behavioural models in comparable units",
    "Rows 1-3: model-implied monetary equivalents of reduced-form adjustment resistance (resistance and hurdle utility divided by the income coefficient), not costs farmers pay. Cattle-rearing values use the central income scenario (0.373). –: term not in the selected specification. Last row: first simulation year (2025), flat BAU, central scenario.",
    ("Quantity", NAMES), cells)

// ---- Tables 5, 5b, 6: policy ----------------------------------------------------------------
y = teq(P, "year", 2030) :& ts(P, "bau") :== "flat" :& ts(P, "halfD") :== "False"
I = srs_read_csv("outputs/policy_v2/incidence_2030.csv")
iall = ts(I, "bau") :== "flat" :& ts(I, "halfD") :== "False" :& ts(I, "farm_system_h") :== "ALL"
A = srs_read_csv("outputs/policy_v2/design_aggregates_2030.csv")
spec = ("LU_tax", "100", "LU tax, EUR 100/LU" \ "LU_tax", "300", "LU tax, EUR 300/LU" \ "LU_cap", ".10", "LU cap, -10%" \
    "LU_cap", ".20", "LU cap, -20%" \ "CH4_charge", "100", "Methane charge, EUR 100/tCO2e" \ "CH4_cap", ".10", "Methane cap, -10%")
rearings = ("low", "central", "high")
cells = J(0, 8, "")
env = J(0, 7, "")
for (k = 1; k <= rows(spec); k++) {
    inst = spec[k, 1]
    level = strtoreal(spec[k, 2])
    pr = J(1, 3, .)
    herd = J(1, 3, .)
    for (r = 1; r <= 3; r++) {
        g = y :& ts(P, "rearing") :== rearings[r] :& ts(P, "instrument") :== inst :& teq(P, "level", level)
        bb = y :& ts(P, "rearing") :== rearings[r] :& ts(P, "instrument") :== "none"
        pr[r] = tv(P, g, "price")
        herd[r] = (tv(P, g, "lu") / tv(P, bb, "lu") - 1) * 100
        if (r == 2) meth = (tv(P, g, "ch4_t") / tv(P, bb, "ch4_t") - 1) * 100
    }
    ii = iall :& ts(I, "rearing") :== "central" :& ts(I, "instrument") :== inst :& teq(I, "level", level)
    aa = ts(A, "instrument") :== inst :& teq(A, "level", level)
    net2 = tv(I, ii, (strpos(inst, "cap") ? "P4_grandfathered_change_pct_of_bau_ffi" : "P2_recycled_change_pct_of_bau_ffi"))
    cells = cells \ (spec[k, 3], srs_fmt(pr[2], ".0f"), srs_fmt(herd[2], ".1f"), srs_fmt(meth, ".1f"),
        srs_fmt(tv(A, aa, "operating_loss_2030_eur_m"), ",.0f"), srs_fmt(tv(A, aa, "payment_2030_eur_m"), ",.0f"),
        srs_fmt(tv(I, ii, "P1_retained_change_pct_of_bau_ffi"), ".1f"), srs_fmt(net2, ".1f"))
    env = env \ (spec[k, 3], srs_fmt(pr[1], ".0f"), srs_fmt(pr[2], ".0f"), srs_fmt(pr[3], ".0f"),
        srs_fmt(herd[1], ".1f"), srs_fmt(herd[2], ".1f"), srs_fmt(herd[3], ".1f"))
}
srs_table_write("T5_policy_headline", "Destocking instruments: outcomes in 2030 relative to same-year BAU",
    "Livestock-unit instruments (first four rows) are the principal instruments; methane-based obligations (last two rows) are a comparison. Central cattle-rearing scenario; 673 covered farms (65,359 represented); flat BAU; constant real 2024 prices. Prices in EUR/LU for LU instruments and EUR/tCO2e for methane instruments. Herd and methane: change in covered totals versus BAU. Operating-income loss: lost livestock operating income, all covered farms. Payments: tax or allowance obligations, all covered farms; revenue to government when retained. Revenue returned: equal per-farm recycling for taxes, grandfathered allocation on 2024 shares for caps (identical in aggregate). FFI changes are ratios of weighted totals; changes beyond -100% indicate payments exceeding BAU FFI and do not represent simulated farm exit.",
    ("Instrument", "2030 price", "Herd (%)", "Methane (%)", "Operating-income loss (EUR m)", "Payments (EUR m)",
     "Net FFI, revenue retained (%)", "Net FFI, revenue returned (%)"), cells)
srs_table_write("T5b_rearing_envelope", "Policy outcomes under the cattle-rearing income scenarios, 2030",
    "Low = 0, central = 0.373 (cattle rearing, income-only model, 2001-2014), high = 0.488 (cattle other, income-only model, 2015-2024). Scenario envelope, not confidence intervals. Herd: change in covered LU versus same-scenario BAU.",
    ("Instrument", "Price, low", "Price, central", "Price, high", "Herd (%), low", "Herd (%), central", "Herd (%), high"), env)

T = srs_read_csv("outputs/policy_v2/allowance_trade_2030.csv")
sysa = (SYS, "ALL")
namea = (NAMES, "All farms")
cells = J(0, 8, "")
for (s = 1; s <= 4; s++) {
    row = namea[s]
    sold20 = ""
    sales20 = ""
    for (l = 1; l <= 2; l++) {
        x = teq(T, "level", (l == 1 ? .10 : .20)) :& ts(T, "farm_system_h") :== sysa[s]
        sold = srs_fmt(tv(T, x, "net_allowances_sold") / 1000, "+,.1f")
        sales = srs_fmt(tv(T, x, "net_sales_eur_m"), "+,.1f")
        if (sold == "-0.0" | sold == "+0.0") sold = "0.0"
        if (sales == "-0.0" | sales == "+0.0") sales = "0.0"
        if (l == 1) {
            row = row, srs_fmt(tv(T, x, "allowances_2030") / 1000, ",.0f"), srs_fmt(tv(T, x, "lu_2030") / 1000, ",.0f"),
                sold, sales, srs_fmt(tv(T, x, "share_net_sellers") * 100, ".0f")
        }
        else {
            sold20 = sold
            sales20 = sales
        }
    }
    cells = cells \ (row, sold20, sales20)
}
srs_table_write("T6_allowance_trade", "Allowance trade between farm systems under grandfathered LU cap-and-trade, 2030",
    "Allowances allocated in proportion to each farm's 2024 bovine LU, reduced linearly to the 2030 cap; farms trade at the market-clearing allowance price (EUR 439/LU for the 10% cap, EUR 986/LU for the 20% cap). Positive: net seller; negative: net buyer. Net trade sums to zero across systems. Central cattle-rearing scenario, flat BAU, all covered farms (65,359 represented).",
    ("System", "Allowances held, 2030 (000 LU), 10% cap", "Herd, 2030 (000 LU), 10% cap", "Net allowances sold (000 LU), 10% cap",
     "Net sales (EUR m), 10% cap", "Net sellers (% of farms), 10% cap", "Net allowances sold (000 LU), 20% cap", "Net sales (EUR m), 20% cap"),
    cells)
end
display as result "TABLES_COMPLETE"
log close
