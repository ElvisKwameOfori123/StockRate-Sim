"""Require fresh native validation, cross-check outputs and report real status."""
import json
import re
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # code/: common.py
from common import ROOT, write_json


def main():
    for logname,data,marker in [
        ('02_validate_foundation','nfs_model_foundation_v0_3','FOUNDATION_VALIDATED'),
        ('03_validate_methane_proxy','nfs_bovine_ch4_proxy_v0_4','METHANE_PROXY_ARITHMETIC_VALIDATED')]:
        log=ROOT/f'logs/stata/{logname}.log'
        assert re.search(r'^'+marker+r'\s*$',log.read_text(errors='replace'),flags=re.M), marker
        assert log.stat().st_mtime >= (ROOT/f'data/processed/{data}.dta').stat().st_mtime
    flow=pd.read_csv(ROOT/'outputs/tables/foundation_sample_flow.csv')
    sc=pd.read_csv(ROOT/'outputs/tables/foundation_counts_stata.csv')
    nchecked=0
    for r in flow.itertuples():
        other=sc.loc[sc.farm_system_h.eq(r.farm_system_h),r.stage].item()
        assert r.n == other, (r.stage,r.farm_system_h)
        nchecked+=1
    p=pd.read_csv(ROOT/'outputs/tables/bovine_ch4_proxy_by_year_system.csv')
    s=pd.read_csv(ROOT/'outputs/tables/bovine_ch4_proxy_stata.csv')
    joined=p.loc[p.screened_n.gt(0)].merge(s,on=['year','farm_system_h'],validate='one_to_one',suffixes=('_py','_stata'))
    assert len(joined)==len(s)==len(p.loc[p.screened_n.gt(0)])
    assert joined.screened_n_py.eq(joined.screened_n_stata).all()
    for component in ['enteric','manure','total']:
        for bound in ['lo','hi']:
            np.testing.assert_allclose(joined[f'{component}_{bound}_kg_mean'],
                joined[f'ch4p_{component}_{bound}_kg'],rtol=1e-6,atol=1e-5)
    a=json.loads((ROOT/'outputs/checks/foundation_audit.json').read_text())
    m=json.loads((ROOT/'outputs/checks/bovine_methane_proxy_audit.json').read_text())
    factor=json.loads((ROOT/'outputs/checks/factor_table_crosscheck.json').read_text())
    result=dict(foundation_count_groups=nchecked,methane_year_system_groups=len(joined),
        factor_values_crosschecked=factor['checked_values'],native_foundation_passed=True,
        native_methane_arithmetic_passed=True,validated_farm_emissions=False,
        behavioural_models_estimated=0,policy_simulations=0)
    write_json(ROOT/'outputs/checks/foundation_independent_crosscheck.json',result)
    lines=['# Model foundation and methane preparation: current status','',
        'For the newer v0.6 verified prices and inventory reconstruction, see [verified_research_inputs.md](verified_research_inputs.md). This note records the earlier v0.3/v0.4 stages.','',
        'Updated 29 October 2026. All figures below describe executed work, not proposed model results.','',
        '## Completed and verified','',
        f"- Retained {a['rows']:,} farm-years and {a['farms']:,} farms; source SHA256 unchanged.",
        f"- Added {a['derived_variables']} documented foundation variables; no source columns replaced.",
        f"- Python and native Stata agree on {nchecked} sample/system counts and {len(joined)} methane-proxy year/system groups.",
        f"- All {factor['checked_values']} bovine coefficients agree exactly between the supplied Tables 5.4/5.5 and 3.3.B/3.3.C.",
        '- The annex text comparison verifies transcription, not independent scientific validity.',
        '- Native Stata separately checks accounts, release reconstruction, annual lags, training means and methane arithmetic.',
        '- No economic/behavioural model fitted; no tax, cap or permit-price results claimed.','',
        '## Accounting decisions','',
        'Gross-margin direct costs and the alternative direct-cost field differ. Total costs = alternative direct costs + overheads within EUR0.04. Gross margin = gross output - gross-margin direct costs within EUR0.05. Retain both concepts.',
        'Observed FFI anchors income. Subtracting total supports from farm gross output gives a non-support output proxy, still containing inventory adjustments; it is not cash sales or dairy output.',
        'Feed purchases, depreciation and interest are components of wider costs: never add them again to total costs. Machinery/building valuations are stocks, not annual investment spending. Standard man-days are calculated requirements, not observed hours.',
        'The seven harmonised support groups have a separate residual audit; rounding and historical grouping remain visible. No residual has been forced to zero.','',
        '## Samples and temporal validation','',
        '| Definition | Records or transitions |','|---|---:|']
    for key,value in a['counts'].items(): lines.append(f'| `{key}` | {value:,} |')
    lines.extend(['',
        f"There are {a['heldout_new_farm_pairs']} held-out transitions for farms without an eligible official-label training row. Training farm means remain missing for these farms; any future prediction procedure needs an explicitly validated new-farm fallback.",
        'Farm means use eligible 2014-2021 rows only. They are suitable for training-period correlated-effects conditioning, not automatically ex ante predictors at earlier training dates. Rolling-origin validation must rebuild means/ranges using each origin only.',
        'Age/soil completeness is an optional additional sample. No age/soil imputation, winsorising or full-panel trimming occurs. Negative FFI survives. Diagnostic percentile limits use training rows only.',
        'The 5% stable-land flag conditions on realised area and is a descriptive sensitivity, not an ex ante prediction control. Historical labels remain a separate sensitivity; official-label recent transitions are the prospective-validation starting point.','',
        '## Farm methane calculation','',
        '`Bovine CH4 (kg/year) = sum over covered animal groups [heads × (enteric factor + manure factor)]`','',
        'Year-specific coefficients cover 2000-2024. Counts remain heads, not LU. Enteric/manure remain separate. No CO2-equivalent conversion has been silently applied.',
        'The 2023-2024 female-over-two inventory uses breeding + fattening counts because the old aggregate is structurally zero. Earlier years retain the old field. All raw counts and rule codes survive.',
        f"The provisional headcount/land screen retains {m['inventory_screened_rows']:,} farm-years, including {m['baseline_2024_screened']} in 2024.",
        'Calves under six months and six-to-twelve months combine to under-one-year counts; calf sex is unknown. In-calf heifer dairy/beef purpose is also unknown. Minimum/maximum compatible factors give composition scenarios, not statistical confidence intervals.',
        'Total bounds use total factors directly: adding component-wise minima can combine incompatible herd compositions. There is no arbitrary 50:50 point estimate.',
        'IMPORTANT: these are conditional inventory-factor proxies using NFS annual-average counts without census/lifetime-exposure adjustment. Reconciled totals do not prove biological non-overlap. Mapping/exposure approval flags remain zero. Resolve exposure and heifer/bull coverage before policy use.',
        'Boundary: bovine enteric and manure CH4 only. Other livestock, N2O, energy and upstream emissions are excluded; these are not whole-farm GHG totals.',
        'Annex-E-IE-IIR-2026.xlsx supplies activity/manure/feed context. Its 11 sheets contain no methane/CH4/enteric text matches; its NFR air-pollutant factors were not used as CH4 factors.','',
        '## Study sequence from here','',
        '1. Resolve inventory exposure/category compatibility and approve the bovine mapping; retain clear composition sensitivities.',
        '2. Verify CPI externally and complete agricultural output/input prices through 2024. Milk/beef indices inform system-specific market conditions; combined livestock accounts cannot be presented as separate milk/beef quantities.',
        '3. Estimate output and adjustable-cost response candidates, separating stable farm differences, time effects, herd scale, land and other livestock. Validate total-EUR and per-hectare predictions; do not infer causal returns from endogenous stocking regressions alone.',
        '4. Compare a parsimonious adjustment benchmark with the structural choice model. Distinguish estimated historical adjustment from assumed policy response; calculated labour requirements cannot identify leisure preferences alone.',
        '5. Evaluate 2022-2024 predictions using only information available at each prediction origin. Compare with persistence, inspect herd/income feasibility and report calibration separately from validation.',
        '6. Simulate methane prices and equivalent aggregate caps at fixed land and system, with explicit herd-composition rules, contraction frictions and separate allowance/recycling accounting. No farm-exit module.',
        '7. Check zero-policy reproduction, income identities, market clearing, budget balance, cap compliance and uncertainty before presenting results. Better modelling means credible, testable results; it does not guarantee larger policy effects.','',
        '## Files and execution','',
        '- Latest additive dataset: `data/processed/nfs_bovine_ch4_proxy_v0_4.dta`.',
        '- Derived definitions: `config/foundation_variable_register.csv`.',
        '- Animal mapping: `config/methane_category_mapping.csv`.',
        '- Factor catalogue: `data/external/methane_factors_2026_transcribed.csv`.',
        '- Detailed checks: `outputs/checks/`; aggregate tables: `outputs/tables/`.',
        '- Run `run_all.ps1 -From data -To data`, then in Stata `do code/1_data_preparation/checks/run_stata_checks.do`, then the reports in `code/1_data_preparation/checks/`.',
        '- Stata `do` commands belong inside Stata; the PowerShell launcher runs all available native checks.',''])
    (ROOT/'docs/model_foundation_status.md').write_text('\n'.join(lines),encoding='utf-8')
    print(result)


if __name__=='__main__': main()
