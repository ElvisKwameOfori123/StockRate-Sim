"""Read-only source -> renamed panel, inherited CPI copies, and explicit audit.

No winsorising, imputation, model estimation, or emissions coefficients occur here.
All source columns and observations survive. Current-year accounting variables
must not be treated as available ex ante in later prediction exercises.
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import CONFIG, ROOT, INPUTS, initialise, read_cube, sha256, write_json


def main():
    initialise()
    source = ROOT / CONFIG["source_panel"]          # absolute paths (config/local.json) win
    before_hash = sha256(source)
    # Names, labels and units inherited from the IFT BioSim variable register, as recorded in the
    # crosswalk this step writes (rows with unit_review_required == 0 came from that register).
    register_file = ROOT / "config/variable_crosswalk.csv"
    register = pd.read_csv(register_file).fillna("")
    register = register.loc[register.unit_review_required.astype(int).eq(0)].rename(
        columns={"analysis_name": "short_name"})
    records = {str(r.original_name)[:32]: r for r in register.itertuples()}
    with pd.read_stata(source, iterator=True, convert_categoricals=False) as reader:
        original_labels = reader.variable_labels()
    raw = pd.read_stata(source, convert_categoricals=False)
    assert len(raw) == CONFIG["expected_source_rows"]
    assert raw.farm_id.nunique() == CONFIG["expected_source_farms"]
    assert raw.farm_id.notna().all() and raw.year.notna().all()
    assert not raw.duplicated(["farm_id", "year"]).any()
    assert set(raw.year) == set(range(CONFIG["year_start"], CONFIG["year_end"] + 1))

    overrides = {
        "FARM_CODE": "farm_code_raw", "YE_AR": "year_raw",
        "farm_id": "farm_id", "year": "year",
        "so_h": "farm_system_h", "so_observed": "farm_system_observed",
        "UAA_WEIGHT": "survey_weight", "UAA_SIZE": "uaa_ha",
        "TOTAL_PASTURE_HA": "pasture_ha",
        "D_DAIRY_LSTOCK_UNITS_INCL_BULLS": "lu_dairy",
        "D_CATTLE_LIVESTOCK_UNITS": "lu_cattle",
        "D_TOTAL_LIVESTOCK_UNITS": "lu_total",
        "D_STANDARD_MAN_DAYS": "labour_days",
        "D_FARM_FAMILY_INCOME": "ffi_eur",
        "D_TOTAL_LIVESTOCK_GROSS_OUTPUT": "livestock_output_eur",
        "D_FARM_DIRECT_COSTS": "farm_direct_cost_eur",
        "D_FARM_GROSS_OUTPUT": "farm_output_eur",
        "TOTAL_GRANTS_AND_SUBSIDIES": "sub_total_eur",
    }
    rows = []
    for name in raw.columns:
        inherited = records.get(name)
        new = overrides.get(name, inherited.short_name if inherited else name.lower())
        assert re.fullmatch(r"[a-z][a-z0-9_]{0,31}", new), (name, new)
        rows.append({"original_name": name, "analysis_name": new,
                     "label": inherited.label if inherited else original_labels.get(name, ""),
                     "unit": inherited.unit if inherited else "",
                     "naming_source": "explicit_override" if name in overrides else
                         ("ift_register" if inherited else "lowercase_source"),
                     "unit_review_required": int(not inherited)})
    crosswalk = pd.DataFrame(rows)
    assert crosswalk.analysis_name.is_unique, "Resolve name collisions explicitly."
    rename = dict(zip(crosswalk.original_name, crosswalk.analysis_name))
    df = raw.rename(columns=rename).copy()
    pd.testing.assert_frame_equal(raw, df.rename(columns={v: k for k, v in rename.items()}))

    # CSO CPA01 consumer price index (Dec 2016 = 100), all items; equal to the inherited IFT BioSim CPI in
    # every year (config/official_tables/cpi_official_verification.csv).
    cpi_file = INPUTS / "cso/pxstat/CPA01/CPA01.json"
    cpi, _ = read_cube("CPA01")
    cpi = cpi.loc[cpi.STATISTIC.eq("CPA01C01") & cpi.C01779V03424.eq("-")].copy()
    cpi["year"] = cpi["TLIST(A1)"].astype(int)
    cpi = cpi.loc[cpi.year.between(2000, 2024), ["year", "value"]].rename(columns={"value": "cpi_dec2016_100"})
    assert not cpi.year.duplicated().any()
    assert set(cpi.year) == set(range(2000, 2025))
    assert cpi.cpi_dec2016_100.gt(0).all()
    base = cpi.loc[cpi.year.eq(2024), "cpi_dec2016_100"].item()
    cpi["cpi_factor_2024"] = base / cpi.cpi_dec2016_100
    df = df.merge(cpi[["year", "cpi_dec2016_100", "cpi_factor_2024"]],
                  how="left", on="year", validate="many_to_one", sort=False)
    assert df.cpi_factor_2024.notna().all()
    money = []
    for row in crosswalk.itertuples():
        name = row.analysis_name
        if name.endswith("_eur") and pd.api.types.is_numeric_dtype(df[name]):
            target = "r24_" + name
            assert len(target) <= 32 and target not in df, target
            money.append((name, target))
    real = {target: df[name] * df.cpi_factor_2024 for name, target in money}
    df = pd.concat([df, pd.DataFrame(real, index=df.index)], axis=1)
    for name, target in money:
        assert df[name].isna().equals(df[target].isna())
    pd.DataFrame(money, columns=["nominal_variable", "real2024_variable"]).to_csv(
        ROOT / "outputs/checks/monetary_crosswalk.csv", index=False)

    # These are eligibility flags, not final estimation samples.
    df["eligible_livestock"] = df.farm_system_h.isin(["SO1", "SO2A", "SO2B"]).astype("int8")
    df["eligible_land_weight"] = (df.uaa_ha.gt(0) & df.pasture_ha.gt(0)
                                   & df.survey_weight.gt(0) & df.empty_record.eq(0)).astype("int8")
    df["sample_candidate"] = (df.eligible_livestock.eq(1)
                               & df.eligible_land_weight.eq(1)).astype("int8")
    df["sample_core2014"] = (df.sample_candidate.eq(1) & df.year.ge(2014)).astype("int8")
    df["sample_highconf"] = (df.sample_candidate.eq(1)
        & df.so_h_conf_tier.isin(["observed", "high"])).astype("int8")
    df = df.sort_values(["farm_id", "year"]).reset_index(drop=True)
    df["adjacent_previous"] = df.groupby("farm_id").year.diff().eq(1).astype("int8")
    df["lu_bovine"] = df.lu_dairy + df.lu_cattle  # missing components remain missing
    df["sr_bovine_pasture"] = (df.lu_bovine / df.pasture_ha.where(df.pasture_ha.gt(0)))
    df["sr_bovine_uaa"] = df.lu_bovine / df.uaa_ha.where(df.uaa_ha.gt(0))
    # No denominator is selected as the final behavioural margin yet.
    df["sr_bovine_pasture_l1"] = df.groupby("farm_id").sr_bovine_pasture.shift().where(
        df.adjacent_previous.eq(1))
    df["sr_bovine_change"] = df.sr_bovine_pasture - df.sr_bovine_pasture_l1

    core = ["uaa_ha", "pasture_ha", "lu_dairy", "lu_cattle", "livestock_output_eur",
            "farm_direct_cost_eur", "ffi_eur", "labour_days", "survey_weight"]
    missing = df.groupby("year")[core].agg(lambda x: x.isna().mean())
    missing.to_csv(ROOT / "outputs/checks/missing_share_by_year.csv")
    counts = df.groupby(["year", "farm_system_h"], dropna=False).agg(
        records=("farm_id", "size"), candidate_records=("sample_candidate", "sum"),
        survey_weight_sum=("survey_weight", "sum"))
    counts.to_csv(ROOT / "outputs/checks/year_system_counts.csv")
    crosswalk.to_csv(ROOT / "outputs/checks/variable_crosswalk.csv", index=False)
    pd.DataFrame(rows).to_csv(ROOT / "config/variable_crosswalk.csv", index=False)

    labels = {r.analysis_name: str(r.label or r.original_name)[:80] for r in crosswalk.itertuples()}
    labels.update({target: ("2024 purchasing-power EUR: " + name)[:80] for name, target in money})
    labels.update({"labour_days": "Standard man-days; not hours",
                   "sample_candidate": "Provisional livestock eligibility; not final estimation sample",
                   "sr_bovine_pasture": "Bovine LU / pasture ha; provisional definition",
                   "cpi_factor_2024": "CSO CPA01 CPI factor to 2024"})
    target = ROOT / "data/processed/nfs_prepared_v0_1.dta"
    df.to_stata(target, write_index=False, version=118, variable_labels=labels,
                data_label="StockRateSim preparation v0.1; provisional, not estimation-ready")
    # Verify the written artifact, not only the in-memory result.
    back = pd.read_stata(target, convert_categoricals=False)
    assert back.shape == df.shape
    for name in df.columns:
        if pd.api.types.is_numeric_dtype(df[name]):
            np.testing.assert_allclose(back[name].to_numpy(), df[name].to_numpy(),
                                       equal_nan=True, rtol=0, atol=0)
        else:
            assert back[name].equals(df[name]), name
    assert sha256(source) == before_hash, "Source file changed during preparation."
    audit = {"status": "preparation_only_not_estimation_ready", "source": str(source),
             "source_sha256": before_hash, "source_unchanged": True,
             "records": len(df), "farms": int(df.farm_id.nunique()),
             "source_variables": len(raw.columns), "prepared_variables": len(df.columns),
             "years": [int(df.year.min()), int(df.year.max())],
             "candidate_records": int(df.sample_candidate.sum()),
             "candidate_core2014_records": int(df.sample_core2014.sum()),
             "real2024_variables": len(money),
             "cpi_source": str(cpi_file), "cpi_sha256": sha256(cpi_file),
             "cpi_status": "CSO CPA01, all items, Dec 2016 = 100",
             "naming_register_sha256": sha256(register_file),
             "pending": ["Complete and verify agricultural prices 2000-2024",
                         "Review new variable units and historical definition breaks",
                         "Resolve enterprise-output proxy and economic accounting",
                         "Select stocking denominator and herd adjustment boundary",
                         "Verify methane factors before calculating emissions",
                         "Select and validate behavioural models"],
             "output": str(target)}
    write_json(ROOT / "outputs/checks/preparation_audit.json", audit)
    print(f"Prepared {len(df):,} farm-years; {df.farm_id.nunique():,} farms; "
          f"{len(money)} real-euro copies. Source unchanged. Not estimation-ready.")


if __name__ == "__main__":
    main()
