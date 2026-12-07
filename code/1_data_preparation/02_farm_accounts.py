"""Audit accounts and describe actual adjacent-year adjustment; no estimation.

Retains all rows. Candidate/sensitivity samples are explicit flags. CPI-based
amounts remain provisional. No prices or methane factors are invented.
"""
from pathlib import Path

import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, initialise, sha256, write_json


def main():
    initialise()
    source = ROOT / "data/processed/nfs_prepared_v0_1.dta"
    source_hash = sha256(source)
    d = pd.read_stata(source, convert_categoricals=False).sort_values(["farm_id", "year"])
    d = d.reset_index(drop=True)
    assert not d.duplicated(["farm_id", "year"]).any()
    group = d.groupby("farm_id", sort=False)
    residuals = {
        "acct_farm_gm_gap": d.farm_output_eur - d.farm_direct_cost_eur - d.gross_margin_eur,
        "acct_ffi_oh_gap": d.gross_margin_eur - d.overheads_eur - d.ffi_eur,
        "acct_ffi_tc_gap": d.farm_output_eur - d.total_costs_eur - d.ffi_eur,
        "acct_costs_gap": d.farm_direct_cost_eur + d.overheads_eur - d.total_costs_eur,
        "acct_lstock_gm_gap": d.livestock_output_eur - d.lstock_costs_eur - d.lstock_margin_eur,
    }
    d = pd.concat([d, pd.DataFrame(residuals)], axis=1).copy()
    rows = []
    for name, values in residuals.items():
        for period, mask in [("all", d.year.notna()), ("2000_2017", d.year.le(2017)),
                             ("2018_2024", d.year.ge(2018))]:
            x = values[mask].dropna()
            rows.append({"identity": name, "period": period, "observations": len(x),
                         "median_gap_eur": x.median(), "p95_absolute_gap_eur": x.abs().quantile(.95),
                         "max_absolute_gap_eur": x.abs().max(),
                         "share_within_1eur": x.abs().le(1.000001).mean(),
                         "share_within_5eur": x.abs().le(5.000001).mean(),
                         "share_within_100eur": x.abs().le(100.000001).mean()})
    pd.DataFrame(rows).to_csv(ROOT / "outputs/checks/accounting_identity_checks.csv", index=False)

    # No ratios are clipped or missing values imputed.
    d["bovine_share_lu"] = d.lu_bovine / d.lu_total.where(d.lu_total.gt(0))
    d["other_grazing_lu"] = d.lu_total - d.lu_bovine
    d["flag_pasture_above_uaa"] = d.pasture_ha.gt(d.uaa_ha + .01).astype("int8")
    d["flag_bovine_above_total"] = d.lu_bovine.gt(d.lu_total + .02).astype("int8")
    d["flag_age_missing"] = d.holder_age_h.isna().astype("int8")
    d["flag_soil_missing"] = d.soil_group3.isna().astype("int8")
    d["flag_account_gap"] = ((d.acct_farm_gm_gap.abs() > 5)
        | (d.acct_ffi_oh_gap.abs() > 5) | (d.acct_lstock_gm_gap.abs() > 5)).astype("int8")
    # These are audit measures, not automatic exclusions from the original panel.
    d["sample_activity"] = (d.sample_candidate.eq(1) & d.lu_bovine.gt(0)
        & d.sr_bovine_pasture.notna() & d.sr_bovine_uaa.notna()).astype("int8")
    d["sample_bovine90"] = (d.sample_activity.eq(1)
        & d.bovine_share_lu.between(.9, 1.001)).astype("int8")
    d["sample_log_accounts"] = (d.sample_activity.eq(1) & d.livestock_output_eur.gt(0)
        & d.lstock_costs_eur.gt(0) & d.flag_account_gap.eq(0)).astype("int8")
    d["period"] = pd.cut(d.year, [1999, 2008, 2013, 2017, 2021, 2024],
        labels=["2000-2008", "2009-2013", "2014-2017", "2018-2021", "2022-2024"]).astype(str)
    group = d.groupby("farm_id", sort=False)
    prev = {c: group[c].shift() for c in ["year", "farm_system_h", "sample_activity",
        "lu_bovine", "pasture_ha", "uaa_ha", "sr_bovine_pasture", "sr_bovine_uaa",
        "so_h_conf_tier", "sample_bovine90"]}
    adjacent = (d.year - prev["year"]).eq(1)
    valid = d.sample_activity.eq(1) & prev["sample_activity"].eq(1) & adjacent
    stable = d.farm_system_h.eq(prev["farm_system_h"])
    d["pair_activity"] = valid.astype("int8")
    d["pair_same_system"] = (valid & stable).astype("int8")
    hc = d.so_h_conf_tier.isin(["observed", "high"]) & prev["so_h_conf_tier"].isin(["observed", "high"])
    d["pair_highconf"] = (valid & stable & hc).astype("int8")
    d["pair_bovine90"] = (valid & stable & d.sample_bovine90.eq(1)
        & prev["sample_bovine90"].eq(1)).astype("int8")
    d["pair_core2014"] = (valid & stable & prev["year"].ge(2014)).astype("int8")
    d["split_train"] = (d.pair_same_system.eq(1) & d.year.le(2021)).astype("int8")
    d["split_holdout"] = (d.pair_same_system.eq(1) & d.year.between(2022, 2024)).astype("int8")
    d["delta_bovine_lu"] = (d.lu_bovine - prev["lu_bovine"]).where(valid)
    d["delta_pasture_ha"] = (d.pasture_ha - prev["pasture_ha"]).where(valid)
    d["delta_sr_pasture"] = (d.sr_bovine_pasture - prev["sr_bovine_pasture"]).where(valid)
    d["delta_sr_uaa"] = (d.sr_bovine_uaa - prev["sr_bovine_uaa"]).where(valid)
    # Exact symmetric decomposition: delta(LU) = mean(area)*delta(SR) + mean(SR)*delta(area).
    d["lu_change_sr_component"] = (.5 * (d.pasture_ha + prev["pasture_ha"])
        * d.delta_sr_pasture).where(valid)
    d["lu_change_area_component"] = (.5 * (d.sr_bovine_pasture + prev["sr_bovine_pasture"])
        * d.delta_pasture_ha).where(valid)
    np.testing.assert_allclose(d.loc[valid, "delta_bovine_lu"],
        d.loc[valid, "lu_change_sr_component"] + d.loc[valid, "lu_change_area_component"], atol=1e-9)
    for name, values in [("sr_contract", d.delta_sr_pasture.lt(-.01)),
                         ("sr_stable", d.delta_sr_pasture.abs().le(.01)),
                         ("sr_expand", d.delta_sr_pasture.gt(.01)),
                         ("destock_1lu", d.delta_bovine_lu.le(-1)),
                         ("stock_up_1lu", d.delta_bovine_lu.ge(1))]:
        d[name] = values.astype(float).where(valid)

    quality_cols = [c for c in d if c.startswith("flag_")]
    d.loc[d.sample_candidate.eq(1)].groupby("year")[quality_cols].sum().to_csv(
        ROOT / "outputs/checks/quality_flag_counts.csv")
    # Exploratory count reconciliation, not an approved emissions mapping. In-calf
    # heifers/age classes may overlap; retain this explicitly as a candidate sum.
    animal_cols = ["dairy_cows_n", "cattle_cows_n", "heifer_incalf_n", "calf_lt6m_n",
                   "calf_6_12m_n", "male_cattle_1_2y_n", "female_cattle_1_2y_n",
                   "male_cattle_gt2y_n", "female_cattle_gt2y_n", "beef_bulls_n"]
    count_sum = d[animal_cols].sum(axis=1, min_count=len(animal_cols))
    head_gap = count_sum - d.cattle_n
    physical = []
    for year, g in d.loc[d.sample_activity.eq(1)].groupby("year"):
        x = head_gap.loc[g.index].dropna()
        physical.append({"year": int(year), "eligible_records": len(g),
            "complete_candidate_count_records": len(x),
            "candidate_head_gap_median": x.median() if len(x) else None,
            "candidate_head_gap_abs_p95": x.abs().quantile(.95) if len(x) else None,
            "candidate_sum_within_1head_share": x.abs().le(1.000001).mean() if len(x) else None,
            "mapping_status": "candidate_sum_not_approved_for_emissions"})
    pd.DataFrame(physical).to_csv(ROOT / "outputs/checks/animal_count_reconciliation.csv", index=False)
    summaries = []
    for (year, system), g in d.loc[d.sample_activity.eq(1)].groupby(["year", "farm_system_h"]):
        row = {"year": int(year), "farm_system": system, "n_farm_years": len(g),
               "represented_farms": g.survey_weight.sum()}
        for col in ["sr_bovine_pasture", "sr_bovine_uaa", "lu_bovine", "pasture_ha", "uaa_ha",
                    "r24_ffi_eur", "bovine_share_lu"]:
            row[col + "_mean"] = g[col].mean()
            ok = g[col].notna() & g.survey_weight.gt(0)
            row[col + "_wmean"] = np.average(g.loc[ok, col], weights=g.loc[ok, "survey_weight"])
        summaries.append(row)
    annual = pd.DataFrame(summaries)
    annual.to_csv(ROOT / "outputs/tables/annual_system_description.csv", index=False)
    pairs = []
    for sample in ["pair_activity", "pair_same_system", "pair_highconf", "pair_bovine90", "pair_core2014"]:
        for (period, system), g in d.loc[d[sample].eq(1)].groupby(["period", "farm_system_h"]):
            pairs.append({"sample": sample, "period": period, "farm_system": system,
                "n_transitions": len(g), "unique_farms": g.farm_id.nunique(),
                "sr_change_mean": g.delta_sr_pasture.mean(), "sr_change_median": g.delta_sr_pasture.median(),
                "sr_change_p05": g.delta_sr_pasture.quantile(.05), "sr_change_p95": g.delta_sr_pasture.quantile(.95),
                "share_sr_contract": g.sr_contract.mean(), "share_sr_stable": g.sr_stable.mean(),
                "share_sr_expand": g.sr_expand.mean(), "share_destock_1lu": g.destock_1lu.mean(),
                "share_intensity_down_lu_not_down": (g.delta_sr_pasture.lt(-.01) & g.delta_bovine_lu.ge(0)).mean(),
                "lu_change_mean": g.delta_bovine_lu.mean(),
                "lu_change_sr_component_mean": g.lu_change_sr_component.mean(),
                "lu_change_area_component_mean": g.lu_change_area_component.mean()})
    pd.DataFrame(pairs).to_csv(ROOT / "outputs/tables/observed_adjustment_by_period.csv", index=False)
    # Last-year SR is the no-fit benchmark; no selection or tuning uses the holdout.
    benchmarks = []
    for split in ["split_train", "split_holdout"]:
        for system, g in d.loc[d[split].eq(1)].groupby("farm_system_h"):
            e = g.delta_sr_pasture
            benchmarks.append({"split": split, "farm_system": system, "n": len(g),
                "mae_persistence": e.abs().mean(), "rmse_persistence": np.sqrt((e**2).mean()),
                "bias_prediction_minus_actual": -e.mean()})
    pd.DataFrame(benchmarks).to_csv(ROOT / "outputs/tables/persistence_benchmark.csv", index=False)

    with pd.read_stata(source, iterator=True, convert_categoricals=False) as reader:
        labels = reader.variable_labels()
    for name in residuals:
        labels[name] = "Accounting identity residual, nominal EUR; audit only"
    d.to_stata(ROOT / "data/processed/nfs_accounts_adjustment_v0_2.dta", write_index=False,
               version=118, variable_labels=labels,
               data_label="StockRateSim accounts/adjustment v0.2; no emissions or fitted model")
    assert sha256(source) == source_hash
    audit = {"source_sha256": source_hash, "source_unchanged": True, "records": len(d),
        "activity_records": int(d.sample_activity.sum()),
        "log_accounts_candidate_records": int(d.sample_log_accounts.sum()),
        "adjacent_activity_pairs": int(d.pair_activity.sum()),
        "same_system_pairs": int(d.pair_same_system.sum()),
        "same_system_highconfidence_pairs": int(d.pair_highconf.sum()),
        "train_pairs": int(d.split_train.sum()), "holdout_pairs": int(d.split_holdout.sum()),
        "near_stable_threshold_lu_per_ha": .01,
        "destocking_threshold_lu": 1,
        "land_decomposition": "exact symmetric arithmetic decomposition; not a causal attribution",
        "status": "descriptive_accounting_audit_not_policy_estimation",
        "prices": "agricultural indices not yet merged; CPI copies provisional",
        "emissions": "not calculated"}
    write_json(ROOT / "outputs/checks/accounts_adjustment_audit.json", audit)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Plotting skipped: matplotlib unavailable; tables and dataset saved.")
    else:
        fig, axes = plt.subplots(1, 3, figsize=(13, 4))
        names = {"SO1": "Dairy", "SO2A": "Cattle rearing", "SO2B": "Cattle other"}
        for sys, g in annual.groupby("farm_system"):
            for ax, col in zip(axes, ["sr_bovine_pasture", "lu_bovine", "r24_ffi_eur"]):
                ax.plot(g.year, g[col + "_wmean"], label=names[sys])
        for ax, title in zip(axes, ["Bovine LU per pasture hectare", "Bovine LU per farm",
                                     "FFI per farm (provisional 2024 EUR)"]):
            ax.set_title(title, fontsize=10)
            ax.set_xlabel("Accounting year")
            ax.grid(alpha=.2)
        axes[0].legend(fontsize=8)
        fig.suptitle("Annual survey-weighted means in the eligible livestock sample", fontsize=12)
        fig.text(.5, .01, "Changing annual samples; historical system labels harmonised. Weight population changes in 2012.",
                 ha="center", fontsize=8)
        fig.tight_layout(rect=[0, .05, 1, .94])
        fig.savefig(ROOT / "outputs/figures/observed_baseline.png", dpi=180)
        plt.close(fig)
    print(f"Audited {len(d):,} rows; {int(d.pair_same_system.sum()):,} same-system adjacent pairs; "
          f"{int(d.split_holdout.sum()):,} reserved recent pairs. No fitted policy model.")


if __name__ == "__main__":
    main()
