"""Cross-check independent Python/Stata outputs and write a current results note."""
import json
import re

import numpy as np
import pandas as pd

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # code/: common.py
from common import ROOT, write_json


def main():
    validation_log = ROOT / "logs/stata/00_validate_prepared.log"
    accounts_log = ROOT / "logs/stata/01_accounts_and_adjustment.log"
    text0 = validation_log.read_text(encoding="utf-8", errors="replace")
    text1 = accounts_log.read_text(encoding="utf-8", errors="replace")
    assert re.search(r"^PREPARATION VALIDATED\.", text0, flags=re.M)
    assert re.search(r"^ACCOUNTS_AND_ADJUSTMENT_VALIDATED\s*$", text1, flags=re.M)
    data_file = ROOT / "data/processed/nfs_accounts_adjustment_v0_2.dta"
    assert accounts_log.stat().st_mtime >= data_file.stat().st_mtime, "Rerun native Stata checks."
    p = pd.read_csv(ROOT / "outputs/tables/persistence_benchmark.csv")
    s = pd.read_csv(ROOT / "outputs/tables/persistence_benchmark_stata.csv")
    p["split"] = p["split"].str.replace("split_", "", regex=False)
    joined = p.merge(s, left_on=["split", "farm_system"], right_on=["split", "farm_system_h"],
                     validate="one_to_one", suffixes=("_py", "_stata"))
    assert len(joined) == len(p) == len(s)
    assert joined.n_py.eq(joined.n_stata).all()
    for a, b in [("mae_persistence", "mae"), ("rmse_persistence", "rmse"),
                 ("bias_prediction_minus_actual", "bias")]:
        np.testing.assert_allclose(joined[a], joined[b], rtol=1e-6, atol=1e-8)
    dp = pd.read_csv(ROOT / "outputs/tables/observed_adjustment_by_period.csv")
    ds = pd.read_csv(ROOT / "outputs/tables/observed_adjustment_stata.csv")
    jp = dp.loc[dp["sample"].eq("pair_same_system")].merge(ds,
        left_on=["period", "farm_system"], right_on=["period", "farm_system_h"],
        validate="one_to_one", suffixes=("_py", "_stata"))
    assert len(jp) == len(ds)
    assert jp.n_transitions.eq(jp.n).all()
    for col in ["share_sr_contract", "share_sr_stable", "share_sr_expand", "share_destock_1lu"]:
        other = {"share_sr_contract": "sr_contract", "share_sr_stable": "sr_stable",
                 "share_sr_expand": "sr_expand", "share_destock_1lu": "destock_1lu"}[col]
        np.testing.assert_allclose(jp[col], jp[other], rtol=1e-6, atol=1e-8)
    audit = json.loads((ROOT / "outputs/checks/accounts_adjustment_audit.json").read_text())
    d = pd.read_stata(data_file, convert_categoricals=False)
    g = d.loc[d.pair_same_system.eq(1)]
    falling = g.loc[g.sr_contract.eq(1)]
    no_lu_fall = falling.delta_bovine_lu.ge(0).mean()
    identity = pd.read_csv(ROOT / "outputs/checks/accounting_identity_checks.csv")
    identity = identity.loc[identity.period.eq("all")]
    result = {"native_panel_validation_passed": True, "native_accounts_validation_passed": True,
        "python_stata_benchmark_groups_matched": len(joined),
        "python_stata_adjustment_groups_matched": len(jp),
        "same_system_pairs": len(g), "holdout_pairs": int(g.split_holdout.sum()),
        "share_intensity_declines_without_lu_decline": float(no_lu_fall),
        "eligible_2024_farms": int((d.sample_activity.eq(1) & d.year.eq(2024)).sum()),
        "estimated_models": 0, "policy_simulations": 0, "emissions_estimated": False}
    write_json(ROOT / "outputs/checks/independent_crosscheck.json", result)
    names = {"SO1": "Dairy", "SO2A": "Cattle rearing", "SO2B": "Cattle other"}
    lines = ["# Verified v0.2 accounting results", "", "Run date: 29 October 2026.", "",
        "For the newer v0.3 foundation and v0.4 provisional methane proxy, see [model_foundation_status.md](model_foundation_status.md).", "",
        "## Execution status", "", "StataNow 19.5 executed the validation and accounting modules successfully.",
        "Its batch startup reports licence expiry 24 October 2027. No reactivation is required for this run.",
        "Python and native Stata agree on the six system/split persistence benchmarks and 15 system/period adjustment groups.",
        "No fitted behavioural model, methane estimates or policy simulations have yet been produced.", "",
        "## Sample and transition definitions", "",
        f"The prepared panel retains {len(d):,} farm-years and {d.farm_id.nunique():,} farms.",
        f"The provisional livestock activity sample has {int(d.sample_activity.sum()):,} farm-years.",
        f"There are {len(g):,} adjacent-year, same-system transitions; {int(g.split_holdout.sum()):,} are in 2022-2024.",
        f"The 2024 eligible cross-section has {result['eligible_2024_farms']:,} farms.",
        "Transitions require eligible positive livestock activity in both adjacent years; internal gaps do not form annual transitions.",
        "Same-system conditioning is descriptive and selects against system-switching observations. Historical labels remain uncertain.", "",
        "## Stocking intensity and destocking", "",
        f"Stocking intensity declines in {100*g.sr_contract.mean():.1f}% of same-system transitions,",
        f"rises in {100*g.sr_expand.mean():.1f}%, and is within +/-0.01 LU/ha in {100*g.sr_stable.mean():.1f}%.",
        f"A reduction of at least one bovine LU occurs in {100*g.destock_1lu.mean():.1f}% of transitions.",
        f"Among intensity declines, {100*no_lu_fall:.1f}% occur without any decline in bovine LU.",
        "These are unweighted farm-year frequencies, not national behavioural probabilities or causal estimates.",
        "An exact symmetric decomposition separates the arithmetic intensity and land-area contributions to LU changes.",
        "It does not identify causal mechanisms. Keep land fixed in the policy experiment as specified,",
        "but distinguish observed herd reductions from historical intensity changes associated with changing land.", "",
        "## Accounting decision", "",
        "Farm gross output minus farm direct costs reproduces gross margin within EUR0.05 throughout the panel.",
        "Livestock output minus livestock direct costs likewise reproduces livestock gross margin within EUR0.05.",
        "Gross margin minus overheads matches FFI within EUR1 in all but two full-panel observations; neither is in the candidate livestock sample.",
        "Total costs reconcile with the alternative direct-cost field plus overheads within EUR0.05. The gross-margin direct-cost field has a different definition; retain both ledgers.",
        "Use observed FFI as the income anchor, and model component changes without adding baseline subsidies twice.", "",
        "| Identity residual | Share within EUR5 | Maximum absolute residual (EUR) |",
        "|---|---:|---:|"]
    for row in identity.itertuples():
        lines.append(f"| {row.identity} | {100*row.share_within_5eur:.2f}% | {row.max_absolute_gap_eur:,.2f} |")
    lines.extend(["", "## Persistence benchmark on reserved recent years", "",
        "Predicting the next stocking rate as the previous observed stocking rate gives:", "",
        "| System | Adjacent-year pairs | MAE (LU/ha) | RMSE (LU/ha) |", "|---|---:|---:|---:|"])
    for row in p.loc[p.split.eq("holdout")].itertuples():
        lines.append(f"| {names[row.farm_system]} | {row.n:,} | {row.mae_persistence:.3f} | {row.rmse_persistence:.3f} |")
    lines.extend(["", "This is a no-fit benchmark, not a selected behavioural specification.", "",
        "## Outstanding gates", "",
        "- Verify/complete agricultural prices through 2024 and independently verify the inherited CPI.",
        "- Reconcile bovine animal categories and exposure with the chosen inventory factors before calculating methane.",
        "- Audit the 2023-2024 animal-count definition break; exploratory sums are not an approved mapping.",
        "- Review 16 livestock farm-years with pasture exceeding UAA, 93 with missing harmonised age and 49 with missing soil group.",
        "- Estimate and validate economic and behavioural candidates after their inputs/identification are established.",
        "- Select the final baseline population/horizon and policy scenarios before simulation.", "",
        "## How to run", "",
        "In Stata's Command box (not PowerShell): `do code/1_data_preparation/checks/run_stata_checks.do` from the project root.",
        "In PowerShell from the project root: `& .\\code\\tools\\run_stata.ps1`.",
        "The launcher uses relative paths because absolute paths containing the comma in 'Ireland, Galway' triggered Stata r(198).", ""])
    (ROOT / "docs/current_results.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Verified {len(joined)} benchmark groups and {len(jp)} adjustment groups across Python/Stata. Results note saved.")


if __name__ == "__main__":
    main()
