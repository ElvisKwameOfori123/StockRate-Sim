"""Report project readiness; does not estimate, mutate source data, or launch Stata."""
import json

import pandas as pd

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # code/: common.py
from common import ROOT, initialise, write_json


def main():
    initialise()
    audit_path = ROOT / "outputs/checks/preparation_audit.json"
    prep = json.loads(audit_path.read_text(encoding="utf-8")) if audit_path.exists() else {}
    plan = json.loads((ROOT / "config/pipeline_plan.json").read_text(encoding="utf-8"))
    prices_path = ROOT / "data/external/annual_prices_provisional.csv"
    missing_years = None
    if prices_path.exists():
        prices = pd.read_csv(prices_path)
        missing_years = prices.loc[prices.inherited_indices_present.ne(1), "year"].astype(int).tolist()
    verified_path=ROOT / "outputs/checks/research_inputs_independent_crosscheck.json"
    verified=json.loads(verified_path.read_text()) if verified_path.exists() else {}
    if verified.get("price_input_gaps_resolved"):
        missing_years=[]
    stata_log = ROOT / "logs/stata/00_validate_prepared.log"
    stata_text = stata_log.read_text(encoding="utf-8", errors="replace") if stata_log.exists() else ""
    # The final marker must be reached, and belong to this prepared output's run.
    data_path = ROOT / "data/processed/nfs_prepared_v0_1.dta"
    stata_pass = ("PREPARATION VALIDATED." in stata_text
                  and data_path.exists() and stata_log.stat().st_mtime >= data_path.stat().st_mtime)
    status = {
        "prepared_file_present": data_path.exists(),
        "python_preparation_audit_present": bool(prep),
        "records_from_preparation_audit": prep.get("records"),
        "farms_from_preparation_audit": prep.get("farms"),
        "source_unchanged_at_preparation": prep.get("source_unchanged"),
        "native_stata_validation_confirmed": stata_pass,
        "agricultural_index_missing_years": missing_years,
        "independent_price_verification": ("CSO_CPI_verified_explicit_official_index_linking" if verified else "pending"),
        "methane_factors": ("official_precision_national_reconstruction_passed_conditional_farm_method" if verified else
                           "annual_2026_factors_imported_proxy_only_exposure_unapproved"
                            if (ROOT / "outputs/checks/bovine_methane_proxy_audit.json").exists()
                            else "not_configured"),
        "estimation_and_policy": ("full_panel_estimator_comparison_and_observed_behaviour_benchmarks_completed_structural_policy_choice_pending"
                                  if (ROOT / "outputs/checks/panel_behaviour_stage_status.json").exists() else
                                  "initial_full_panel_economic_equations_implemented_behaviour_and_policy_pending"
                                  if (ROOT / "outputs/checks/economic_stage_status.json").exists() else "not_implemented"),
        "input_contracts": "config/input_contracts.json",
        "latest_input_verification": verified,
        "stages": plan["stages"],
    }
    write_json(ROOT / "outputs/checks/project_readiness.json", status)
    lines = ["# Project readiness", "", "This is a preparation/planning report, not model validation.", "",
             f"- Prepared file present: {status['prepared_file_present']}",
             f"- Farm-years in preparation audit: {prep.get('records', 'not run')}",
             f"- Farms in preparation audit: {prep.get('farms', 'not run')}",
             f"- Native Stata validation confirmed for current data: {stata_pass}",
             f"- Agricultural index years missing: {missing_years}",
             "- Independent price/CPI source verification: " + status["independent_price_verification"],
             "- Methane factors: " + status["methane_factors"], "- Estimation/policy: " + status["estimation_and_policy"], "",
             "## Module status", "", "| Stage | Module | Status |", "|---|---|---|"]
    for stage in plan["stages"]:
        label = "confirmed_passed" if stage["id"] == "C" and stata_pass else stage["status"]
        lines.append(f"| {stage['id']} | {stage['name']} | {label} |")
    next_stata = ("Native Stata checks have passed; see docs/current_results.md."
                  if stata_pass else "Restore Stata and run code/1_data_preparation/checks/run_stata_checks.do.")
    lines.extend(["", "## Next steps", "", "1. " + next_stata,
                  "2. See docs/verified_research_inputs.md for verified inputs and remaining farm-mapping assumptions.",
                  "3. Add/verify external inputs using config/input_contracts.json.",
                  "4. Refine and validate economic equations before behavioural/policy simulation.", ""])
    (ROOT / "outputs/checks/project_readiness.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Readiness report written. Prepared data: {data_path.exists()}; "
          f"Stata validation confirmed: {stata_pass}; {status['estimation_and_policy']}.")


if __name__ == "__main__":
    main()
