"""Conditional inventory-factor proxy, NOT validated territorial farm methane.

Keeps enteric/manure separate and brackets unknown calf sex and heifer type.
These are composition scenarios, not confidence intervals. Annual NFS average
heads are used without census/lifetime exposure adjustment: explicitly provisional.
Other livestock, N2O, energy, upstream inputs and leakage are outside this boundary.
"""
import json
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, initialise, sha256, write_json


def main():
    initialise()
    config = ROOT/'config/methane_factors_2026_supplied.json'
    f = json.loads(config.read_text(encoding='utf-8'))
    years = list(range(f['year_start'], f['year_end']+1))
    assert set(f['enteric']) == set(f['manure']) and len(f['enteric']) == 11
    records = []
    for cat in f['enteric']:
        assert len(f['enteric'][cat]) == len(f['manure'][cat]) == len(years)
        for i, year in enumerate(years):
            e, m = f['enteric'][cat][i], f['manure'][cat][i]
            assert e > 0 and m > 0
            records.append(dict(year=year, category=cat, enteric_kg_ch4_head_year=e,
                manure_kg_ch4_head_year=m, total_kg_ch4_head_year=e+m,
                source_url=f['reference_url'], source_tables='5.4;5.5',
                factor_transcription='user_supplied_annual_table', exposure_mapping_approved=0))
    factors = pd.DataFrame(records)
    factors.to_csv(ROOT/'data/external/methane_factors_2026_transcribed.csv', index=False)
    assert len(factors) == 275 and not factors.duplicated(['year','category']).any()
    source = ROOT/'data/processed/nfs_model_foundation_v0_3.dta'
    before = sha256(source)
    d = pd.read_stata(source, convert_categoricals=False).copy()
    original = d.copy()
    fixed = {'dairy_cows_n':'dairy_cow', 'cattle_cows_n':'suckler_cow',
             'male_cattle_1_2y_n':'male_1_2', 'female_cattle_1_2y_n':'female_1_2',
             'male_cattle_gt2y_n':'male_gt2', 'female_gt2_inventory_n':'female_gt2',
             'beef_bulls_n':'breeding_bull'}
    countcols = [*fixed, 'calf_lt6m_n', 'calf_6_12m_n', 'heifer_incalf_n']
    complete = d[countcols].notna().all(axis=1) & d[countcols].ge(0).all(axis=1)
    calves = d.calf_lt6m_n+d.calf_6_12m_n
    lookup = factors.set_index(['year','category'])

    def factor(cat, component):
        return d.year.map(lookup.xs(cat,level='category')[component+'_kg_ch4_head_year'])

    for component in ['enteric','manure','total']:
        base = sum((d[col]*factor(cat,component) for col,cat in fixed.items()))
        calf = pd.concat([factor('male_lt1',component),factor('female_lt1',component)],axis=1)
        heifer = pd.concat([factor('dairy_incalf',component),factor('beef_incalf',component)],axis=1)
        for bound in ['lo','hi']:
            a = calf.min(axis=1) if bound == 'lo' else calf.max(axis=1)
            b = heifer.min(axis=1) if bound == 'lo' else heifer.max(axis=1)
            d['ch4p_'+component+'_'+bound+'_kg'] = (base+calves*a+d.heifer_incalf_n*b).where(complete)
    d['ch4p_counts_complete'] = complete.astype('int8')
    d['ch4p_inventory_screen'] = (d.sample_fdn_strict.eq(1) & complete
        & d.cattle_inventory_h_gap.abs().le(1.000001)).astype('int8')
    d['ch4p_exposure_approved'] = np.int8(0)
    d['ch4p_mapping_approved'] = np.int8(0)
    # Bounds for each component may select different calf/heifer types; total
    # bounds are calculated directly from total factors, not by adding extrema.
    for component in ['enteric','manure','total']:
        assert (d.loc[complete,'ch4p_'+component+'_lo_kg'] <=
                d.loc[complete,'ch4p_'+component+'_hi_kg']+1e-8).all()
    pd.testing.assert_frame_equal(original, d[original.columns])
    with pd.read_stata(source,iterator=True,convert_categoricals=False) as r:
        labels = r.variable_labels()
    labels.update({c:'PROVISIONAL bovine CH4 inventory-factor composition proxy; kg/year'
                   for c in d if c.startswith('ch4p_') and c.endswith('_kg')})
    target = ROOT/'data/processed/nfs_bovine_ch4_proxy_v0_4.dta'
    d.to_stata(target,write_index=False,version=118,variable_labels=labels,
        data_label='PROVISIONAL bovine methane proxy; unadjusted exposure; not policy ready')
    summary = []
    for (year,system),g in d.loc[d.sample_activity.eq(1)].groupby(['year','farm_system_h']):
        ok = g.ch4p_inventory_screen.eq(1)
        row = dict(year=int(year),farm_system_h=system,activity_n=len(g),
            complete_nonnegative_n=int(g.ch4p_counts_complete.sum()), screened_n=int(ok.sum()))
        for component in ['enteric','manure','total']:
            for bound in ['lo','hi']:
                col = 'ch4p_'+component+'_'+bound+'_kg'
                row[component+'_'+bound+'_kg_mean'] = g.loc[ok,col].mean()
        summary.append(row)
    pd.DataFrame(summary).to_csv(ROOT/'outputs/tables/bovine_ch4_proxy_by_year_system.csv',index=False)
    mapping = pd.read_csv(ROOT/'config/methane_category_mapping.csv')
    mapping['factor_catalogue'] = '2026 Tables 5.4 and 5.5 supplied; imported 2000-2024'
    mapping.to_csv(ROOT/'config/methane_category_mapping.csv',index=False)
    assert sha256(source) == before
    audit = dict(factor_rows=len(factors),factor_config_sha256=sha256(config),
        input_sha256=before,input_unchanged=True,rows=len(d),
        activity_complete_nonnegative=int((d.sample_activity.eq(1)&complete).sum()),
        inventory_screened_rows=int(d.ch4p_inventory_screen.sum()),
        baseline_2024_screened=int((d.year.eq(2024)&d.ch4p_inventory_screen.eq(1)).sum()),
        methane_proxy_calculated=True, validated_farm_methane=False, policy_ready=False,
        boundary='bovine enteric plus manure CH4 only; kg CH4/year; not CO2e or all-farm GHG',
        composition_range='unknown calf sex and dairy/beef heifer type; not statistical intervals',
        exposure='unadjusted NFS annual-average counts times inventory factors; compatibility unresolved',
        reconciliation_screen='absolute category sum gap <=1 head; not proof of non-overlap')
    write_json(ROOT/'outputs/checks/bovine_methane_proxy_audit.json',audit)
    print(audit)


if __name__ == '__main__':
    main()
