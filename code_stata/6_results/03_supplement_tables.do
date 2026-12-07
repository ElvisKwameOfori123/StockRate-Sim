* Stata version of code/6_results/03_supplement_tables.py (same output files).
* Supplementary tables (markdown + CSV) from existing aggregate outputs; no estimation or
* simulation: Stage 1 estimator comparison, hours equation, behavioural model comparison and
* validation, full policy grid, HalfD, LU-cap robustness, annual prices and engine checks.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
do code_stata/common.do
do code_stata/6_results/table_tools.do
capture log close _all
log using "logs/stata/03_supplement_tables.log", text replace

mata:
SYS = ("SO1", "SO2A", "SO2B")
NAMES = ("Dairy", "Cattle rearing", "Cattle other")
DX = invtokens(cat("outputs/behaviour_v1/extension_decision.json")', " ")
adopted = (srs_jget(DX, "SO1"), srs_jget(DX, "SO2A"), srs_jget(DX, "SO2B"))

// ---- S1: Stage 1 estimators -------------------------------------------------------------------
c = srs_read_csv("outputs/models/panel_estimator_coefficients.csv")
n = srs_read_csv("outputs/tables/panel_estimator_diagnostics.csv")
ests = ("FE", "RE", "CRE", "FD")
pre = ("", "", "xit_vars:", "D.")
cells = J(0, 13, "")
for (s = 1; s <= 3; s++) {
    for (t = 1; t <= 2; t++) {
        tg = ("output", "cost")[t]
        g = ts(c, "farm_system_h") :== SYS[s] :& ts(c, "target") :== tg
        gn = ts(n, "farm_system_h") :== SYS[s] :& ts(n, "target") :== tg
        row = (NAMES[s], ("output", "direct costs")[t], tvs(c, g, "form"))
        for (k = 1; k <= 4; k++) {
            a = g :& ts(c, "estimator") :== ests[k] :& ts(c, "parameter") :== pre[k] + "econ_ln_sr"
            row = row, (tany(a) ? tcell(tv(c, a, "coefficient"), tv(c, a, "se_cluster")) : "–")
        }
        q = g :& ts(c, "estimator") :== "CRE" :& ts(c, "parameter") :== "xit_vars:econ_ln_sr2"
        row = row, (tany(q) ? tcell(tv(c, q, "coefficient"), tv(c, q, "se_cluster")) : "–")
        m = gn :& ts(n, "estimator") :== "CRE"
        fd = gn :& ts(n, "estimator") :== "FD"
        mk = gn :& tn(n, "mundlak_chi2") :< .
        row = row, srs_fmt(tv(n, m, "n"), ",.0f"), srs_fmt(tv(n, m, "farms"), ",.0f"), (tany(fd) ? srs_fmt(tv(n, fd, "n"), ",.0f") : "–")
        row = row, (tany(mk) ? srs_fmt(tv(n, mk, "mundlak_chi2"), ".1f") + " (" + strofreal(trunc(tv(n, mk, "mundlak_df"))) + ")" : "–")
        row = row, (tany(mk) ? srs_fmt(tv(n, mk, "mundlak_p"), ".2g") : "–")
        cells = cells \ row
    }
}
srs_table_write("S_T1_stage1_estimators", "Stage 1 stocking-rate coefficients under four panel estimators, 2000–2024",
    "Dependent variables: log livestock gross output and log livestock direct costs (real 2024 EUR). All specifications include log pasture area, asinh of other grazing LU and year effects; CRE adds farm means (Mundlak). FD: first differences. FE and CRE within-farm coefficients coincide by construction. Quadratic term shown where the selected form is quadratic. Mundlak test: joint significance of the farm means (rejection of conventional RE). Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.",
    ("System", "Account", "Form", "ln SR, FE", "ln SR, RE", "ln SR, CRE", "ln SR, FD", "(ln SR)², CRE", "Farm-years", "Farms", "FD pairs", "Mundlak χ² (df)", "Mundlak p"), cells)

// ---- S2: hours equation ---------------------------------------------------------------------------
h = srs_read_csv("outputs/behaviour_v1/hours_equation.csv")
cells = J(0, 4, "")
for (s = 1; s <= 3; s++) {
    g = ts(h, "farm_system_h") :== SYS[s]
    cells = cells \ (NAMES[s], tcell(tv(h, g, "theta"), tv(h, g, "se")), srs_fmt(tv(h, g, "n"), ",.0f"), srs_fmt(tv(h, g, "farms"), ",.0f"))
}
srs_table_write("S_T2_hours_equation", "Within-farm response of the principal farmer's hours worked to stocking rate, 2000–2024",
    "Fixed-effects regression of log hours worked by the principal owner/manager (HOURS_WORKED) on log stocking rate, log pasture area, asinh of other grazing LU and year effects. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.",
    ("System", "Hours elasticity to stocking rate", "Farm-years", "Farms"), cells)

// ---- S3: behavioural model comparison ---------------------------------------------------------------
xs = srs_read_csv("outputs/behaviour_v1/extension_clogit_coefficients.csv")
xs[., tc(xs, "term")] = subinstr(xs[., tc(xs, "term")], "chosen:", "")
xv = srs_read_csv("outputs/behaviour_v1/extension_validation.csv")
models = ("base", "L", "LI", "C", "LC")
mlabs = ("Income only", "+ hours", "+ hours, income × hours", "+ capital", "+ hours and capital")
terms = ("inc", "dhrs", "inc_dhrs", "kdn2_cap", "kup2_cap")
cells = J(0, 11, "")
for (s = 1; s <= 3; s++) {
    for (k = 1; k <= 5; k++) {
        g = ts(xs, "farm_system_h") :== SYS[s] :& ts(xs, "model") :== models[k]
        row = (NAMES[s], mlabs[k])
        for (j = 1; j <= 5; j++) {
            a = g :& ts(xs, "term") :== terms[j]
            row = row, (tany(a) ? tcell(tv(xs, a, "b"), tv(xs, a, "se")) : "–")
        }
        vs = ts(xv, "farm_system_h") :== SYS[s] :& ts(xv, "model") :== models[k]
        row = row, srs_fmt(tv(xs, g, "ll"), ".1f"), srs_fmt(tv(xv, vs :& ts(xv, "exercise") :== "held_out_farms", "mean_loglik"), ".4f"),
            srs_fmt(tv(xv, vs :& ts(xv, "exercise") :== "backcast_2022_2024", "mean_loglik"), ".4f"), (adopted[s] == models[k] ? "Yes" : "No")
        cells = cells \ row
    }
}
srs_table_write("S_T3_behaviour_model_comparison", "Behavioural specifications compared on a common sample, 2015–2024",
    "Conditional logit over 20 herd-change alternatives; all models include asymmetric adjustment resistance, 5% hurdles and year terms (not shown). Held-out: mean log-likelihood per case on farms excluded from estimation (five farm folds); backcast: fit 2015–2021, predict 2022–2024. A specification was selected only if it improved both. The income × hours model is reported as a check. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.",
    ("System", "Model", "Income", "Hours", "Income × hours", "Capital × contraction", "Capital × expansion", "Log-likelihood", "Held-out log-lik.", "Backcast log-lik.", "Selected"), cells)

// ---- S4: validation ---------------------------------------------------------------------------------
iv = srs_read_csv("outputs/behaviour_v1/validation.csv")
cells = J(0, 12, "")
for (s = 1; s <= 3; s++) {
    for (x = 1; x <= 2; x++) {
        ex = ("held_out_farms", "backcast_2022_2024")[x]
        sel = ts(xv, "farm_system_h") :== SYS[s] :& ts(xv, "model") :== adopted[s] :& ts(xv, "exercise") :== ex
        fo = ts(iv, "farm_system_h") :== SYS[s] :& ts(iv, "model") :== "A_frictions_only" :& ts(iv, "exercise") :== ex
        cells = cells \ (NAMES[s], ("Held-out farms", "Backcast 2022–2024")[x], srs_fmt(tv(xv, sel, "cases"), ",.0f"),
            srs_fmt(tv(xv, sel, "mean_loglik"), ".4f"), srs_fmt(tv(iv, fo, "mean_loglik"), ".4f"), srs_fmt(tv(xv, sel, "uniform_loglik"), ".4f"),
            srs_fmt(tv(xv, sel, "rmse_lu"), ".2f"), srs_fmt(tv(xv, sel, "rmse_lu_unchanged"), ".2f"),
            srs_fmt(tv(xv, sel, "brier_contract"), ".3f"), srs_fmt(tv(xv, sel, "brier_contract_training_frequency"), ".3f"),
            srs_fmt(tv(xv, sel, "predicted_contract_share"), ".3f"), srs_fmt(tv(xv, sel, "observed_contract_share"), ".3f"))
    }
}
srs_table_write("S_T4_behaviour_validation", "Out-of-sample performance of the selected behavioural models",
    "Selected: dairy with hours, cattle systems with capital-dependent resistance. No income: adjustment terms only (income-only sample). Unchanged: herd equal to the previous year's. Frequency: training-sample contraction share. Contraction: herd cut of more than 5%. Higher log-likelihood and lower RMSE and Brier scores indicate better prediction.",
    ("System", "Exercise", "Cases", "Log-lik., selected", "Log-lik., no income", "Log-lik., uniform", "Herd RMSE (LU), selected",
     "Herd RMSE (LU), unchanged", "Contraction Brier, selected", "Contraction Brier, frequency", "Contraction share, predicted", "Contraction share, observed"), cells)

// ---- S5: policy grid ----------------------------------------------------------------------------------
P = srs_read_csv("outputs/policy_v2/policy_paths.csv")
y = teq(P, "year", 2030) :& ts(P, "bau") :== "flat" :& ts(P, "halfD") :== "False" :& ts(P, "rearing") :== "central"
I = srs_read_csv("outputs/policy_v2/incidence_2030.csv")
iall = ts(I, "bau") :== "flat" :& ts(I, "halfD") :== "False" :& ts(I, "rearing") :== "central" :& ts(I, "farm_system_h") :== "ALL"
bb = y :& ts(P, "instrument") :== "none"
spec = J(0, 3, "")
for (k = 1; k <= 5; k++) spec = spec \ ("LU_tax", strofreal((25, 50, 100, 200, 300)[k]), "LU tax, EUR " + strofreal((25, 50, 100, 200, 300)[k]) + "/LU")
for (k = 1; k <= 3; k++) spec = spec \ ("LU_cap", strofreal((.05, .10, .20)[k]), "LU cap, -" + strofreal((5, 10, 20)[k]) + "%")
for (k = 1; k <= 4; k++) spec = spec \ ("CH4_charge", strofreal((10, 25, 50, 100)[k]), "Methane charge, EUR " + strofreal((10, 25, 50, 100)[k]) + "/tCO2e")
for (k = 1; k <= 3; k++) spec = spec \ ("CH4_cap", strofreal((.05, .10, .20)[k]), "Methane cap, -" + strofreal((5, 10, 20)[k]) + "%")
cells = J(0, 9, "")
for (k = 1; k <= rows(spec); k++) {
    level = strtoreal(spec[k, 2])
    r = y :& ts(P, "instrument") :== spec[k, 1] :& teq(P, "level", level)
    ii = iall :& ts(I, "instrument") :== spec[k, 1] :& teq(I, "level", level)
    W = tv(I, ii, "represented_farms")
    row = (spec[k, 3], srs_fmt(tv(P, r, "price"), ".0f"), srs_fmt((tv(P, r, "lu") / tv(P, bb, "lu") - 1) * 100, ".1f"))
    for (s = 1; s <= 3; s++) row = row, srs_fmt((tv(P, r, "lu_" + SYS[s]) / tv(P, bb, "lu_" + SYS[s]) - 1) * 100, ".1f")
    row = row, srs_fmt((tv(P, r, "ch4_t") / tv(P, bb, "ch4_t") - 1) * 100, ".1f"), srs_fmt(tv(I, ii, "destocking_loss_per_farm") * W / 1e6, ",.0f"),
        srs_fmt(tv(I, ii, "payment_per_farm") * W / 1e6, ",.0f")
    cells = cells \ row
}
srs_table_write("S_T5_policy_grid", "All simulated instruments: outcomes in 2030 relative to same-year BAU",
    "Central cattle-rearing scenario, flat BAU, constant real 2024 prices, 673 covered farms (65,359 represented). Prices in EUR/LU for LU instruments and EUR/tCO2e for methane instruments. Herd and methane: change in covered totals versus BAU. Operating-income loss: lost livestock operating income; payments: tax or allowance obligations (government revenue when retained).",
    ("Instrument", "2030 price", "Herd, all (%)", "Herd, Dairy (%)", "Herd, Cattle rearing (%)", "Herd, Cattle other (%)", "Methane (%)",
     "Operating-income loss (EUR m)", "Payments (EUR m)"), cells)

// ---- S6: HalfD prices -----------------------------------------------------------------------------------
y = teq(P, "year", 2030) :& ts(P, "bau") :== "flat" :& ts(P, "rearing") :== "central"
cells = J(0, 4, "")
for (k = 1; k <= 2; k++) {
    inst = ("LU_cap", "CH4_cap")[k]
    for (l = 1; l <= 3; l++) {
        level = (.05, .10, .20)[l]
        a = tv(P, y :& ts(P, "instrument") :== inst :& teq(P, "level", level) :& ts(P, "halfD") :== "False", "price")
        hh = tv(P, y :& ts(P, "instrument") :== inst :& teq(P, "level", level) :& ts(P, "halfD") :== "True", "price")
        cells = cells \ (("LU cap", "Methane cap")[k] + ", -" + strofreal((5, 10, 20)[l]) + "% (" + ("EUR/LU", "EUR/tCO2e")[k] + ")",
            srs_fmt(a, ".0f"), srs_fmt(hh, ".0f"), srs_fmt((hh / a - 1) * 100, ".0f"))
    }
}
srs_table_write("S_T6_halfD", "Market-clearing prices in 2030 with estimated and halved contraction resistance",
    "HalfD: contraction resistance (quadratic term and hurdle) falls linearly to 50% of its estimated value by 2030, with BAU recalibrated so that no-policy herds are unchanged. Hypothetical scenario, not an evaluated programme. Central cattle-rearing scenario.",
    ("Instrument", "Price, estimated resistance", "Price, HalfD", "Change (%)"), cells)

// ---- S7: robustness of the LU results ------------------------------------------------------------------------
v = srs_read_csv("outputs/robustness_v1/policy_variants_2030.csv")
d = srs_read_csv("outputs/robustness_v1/parameter_draws_2030.csv")
vl = ("main: leisure/capital model", "Selected model" \ "income-only (A, J20, 2015-24)", "Income-only model" \
    "10 alternatives", "Income-only, 10 alternatives" \ "40 alternatives", "Income-only, 40 alternatives" \
    "narrow range 0.75-1.25", "Income-only, range 0.75–1.25" \ "in-support alternatives", "Income-only, in-support alternatives" \
    "trend instead of year terms", "Income-only, trend instead of year terms" \ "estimated 2001-2014", "Income-only, estimated 2001–2014" \
    "estimated 2001-2024", "Income-only, estimated 2001–2024" \ "methane composition lo", "Selected, low methane composition" \
    "methane composition hi", "Selected, high methane composition")
cells = J(0, 5, "")
for (k = 1; k <= rows(vl); k++) {
    cc = ts(v, "label") :== vl[k, 1] :& ts(v, "instrument") :== "LU_cap_10"
    tt = ts(v, "label") :== vl[k, 1] :& ts(v, "instrument") :== "LU_tax_100"
    cells = cells \ (vl[k, 2], srs_fmt(tv(v, cc, "price_2030"), ".0f"), srs_fmt(tv(v, cc, "ch4_vs_bau_pct"), ".2f"),
        srs_fmt(tv(v, tt, "lu_vs_bau_pct"), ".1f"), srs_fmt(tv(v, cc, "grandfathered_change_pct"), ".1f"))
}
cc = selectindex(ts(d, "instrument") :== "LU_cap_10")
tt = selectindex(ts(d, "instrument") :== "LU_tax_100")
for (k = 1; k <= 3; k++) {
    q = (.05, .5, .95)[k]
    cells = cells \ ("Parameter draws, " + ("5th", "50th", "95th")[k] + " percentile",
        srs_fmt(srs_quantile(tn(d, "price_2030")[cc], q), ".0f"), srs_fmt(srs_quantile(tn(d, "ch4_vs_bau_pct")[cc], q), ".2f"),
        srs_fmt(srs_quantile(tn(d, "lu_vs_bau_pct")[tt], q), ".1f"), srs_fmt(srs_quantile(tn(d, "grandfathered_change_pct")[cc], q), ".1f"))
}
srs_table_write("S_T7_robustness_lu", "Robustness of the LU instrument results, 2030",
    "Income-only rows re-estimate the income-only behavioural model; parameter draws are 100 joint draws from the selected model's cluster-robust covariance and the Stage 1 CRE covariances (percentiles across draws describe coefficient uncertainty conditional on the specification, not confidence intervals for policy outcomes). Methane composition rows use the low and high bounds of the animal-composition assumption for methane per LU; they change methane only. Percentiles are taken column by column. Central cattle-rearing scenario, flat BAU.",
    ("Specification", "10% LU cap price (EUR/LU)", "Methane under 10% LU cap (%)", "Herd under EUR 100/LU tax (%)", "Grandfathered FFI change, 10% LU cap (%)"), cells)

// ---- S11: annual cap prices ---------------------------------------------------------------------------------
c2 = ts(P, "bau") :== "flat" :& ts(P, "rearing") :== "central"
cells = J(0, 8, "")
for (k = 1; k <= 2; k++) {
    inst = ("LU_cap", "CH4_cap")[k]
    for (hd = 0; hd <= 1; hd++) {
        for (l = 1; l <= 3; l++) {
            level = (.05, .10, .20)[l]
            g = selectindex(c2 :& ts(P, "instrument") :== inst :& teq(P, "level", level) :& ts(P, "halfD") :== (hd ? "True" : "False"))
            yrs = tn(P, "year")[g]
            pr = tn(P, "price")[g]
            o = order(yrs, 1)
            row = (("LU cap", "Methane cap")[k] + ", -" + strofreal((5, 10, 20)[l]) + "% (" + ("EUR/LU", "EUR/tCO2e")[k] + ")", (hd ? "HalfD" : "Estimated"))
            for (j = 1; j <= rows(o); j++) row = row, srs_fmt(pr[o[j]], ".0f")
            cells = cells \ row
        }
    }
}
srs_table_write("S_T11_annual_cap_prices", "Annual market-clearing prices, 2025–2030",
    "Caps fall linearly from the 2024 covered quantity to the 2030 target. Estimated: contraction resistance as estimated. HalfD: contraction resistance (quadratic term and hurdle) falls linearly to 50% by 2030, with its own recalibrated flat BAU; hypothetical scenario. Central cattle-rearing scenario.",
    ("Instrument", "Resistance", "2025", "2026", "2027", "2028", "2029", "2030"), cells)

// ---- S8: engine checks ---------------------------------------------------------------------------------------
E = invtokens(cat("outputs/policy_v2/engine_checks.json")', " ")
Q = invtokens(cat("outputs/robustness_v1/quick_audit.json")', " ")
cells = ("Flat BAU: largest relative drift in system herds", srs_fmt(srs_jnum(E, "flat_bau_max_rel_drift"), ".1e") \
    "Zero charge reproduces BAU: largest LU difference", srs_fmt(srs_jnum(E, "zero_tax_equals_bau_max_abs_lu"), ".1e") \
    "10% LU cap: relative gap between demand and cap", srs_fmt(srs_jnum(E, "LU_cap_10pct_cleared_rel_gap"), ".1e") \
    "10% LU cap: tax at clearing prices reproduces the cap (largest relative difference)", srs_fmt(srs_jnum(E, "matched_tax_equals_LU_cap_10pct_max_rel_diff"), ".1e") \
    "10% LU cap: allocations minus cap (LU)", srs_fmt(srs_jnum(E, "LU_cap_10pct_allocation_equals_target"), ".1e") \
    "Equal recycling: revenue identity (EUR)", srs_fmt(srs_jnum(E, "recycling_identity_max_abs"), ".1e") \
    "Doubling the choice grid: change in 10% methane-cap price", srs_fmt(srs_jnum(E, "grid_doubling_CH4_cap_10pct_max_rel_price_diff") * 100, ".2f") + "%" \
    "Expected-state recursion vs 100 simulated farm paths: largest methane gap", srs_fmt(srs_jnum(Q, "max_particle_gap_pct"), ".2f") + "%")
srs_table_write("S_T8_engine_checks", "Numerical checks of the policy simulation",
    "Checks of implementation under the specified model; they do not validate farmer responses to new instruments.", ("Check", "Result"), cells)
end
display as result "SUPPLEMENT_TABLES_COMPLETE"
log close
