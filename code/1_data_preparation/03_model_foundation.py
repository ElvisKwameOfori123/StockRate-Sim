"""Add audited accounts, physical inventory and prospective modelling inputs.

All original rows/columns survive unchanged. No imputation, fitted responses,
emission factors, trimming or policy results are introduced.
"""
import numpy as np
import pandas as pd

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, CONFIG, initialise, sha256, write_json


def main():
    initialise()
    source = ROOT / 'data/processed/nfs_accounts_adjustment_v0_2.dta'
    before = sha256(source)
    original = pd.read_stata(source, convert_categoricals=False).sort_values(
        ['farm_id', 'year']).reset_index(drop=True)
    d = original.copy()
    register = []

    def add(name, value, unit, definition):
        assert name not in d and len(name) <= 32, name
        d[name] = value
        register.append(dict(variable=name, unit=unit, definition=definition))

    # Preserve the two direct-cost concepts; they serve different identities.
    add('acct_totalcost_alt_gap', d.total_costs_eur-d.direct_costs_alt_eur-d.overheads_eur,
        'EUR', 'Total cost minus alternative direct cost minus overhead; nominal audit')
    add('acct_directcost_diff', d.direct_costs_alt_eur-d.farm_direct_cost_eur,
        'EUR', 'Alternative direct cost minus gross-margin direct cost; do not substitute')
    add('farm_output_exsupport_eur', d.farm_output_eur-d.sub_total_eur, 'EUR',
        'Farm gross output less total supports; includes inventory changes, not cash sales')
    add('fixed_asset_stock_eur', d.cap_mach_eur+d.cap_bld_eur, 'EUR stock',
        'Machinery plus buildings replacement-value stock; excludes livestock and land')
    add('depreciation_total_eur', d.dep_mach_eur+d.dep_bld_eur+d.dep_landimp_eur,
        'EUR/year', 'Sum of recorded depreciation fields; not additional to total costs')
    add('purchased_feed_eur', d.feed_conc_eur+d.feed_bulk_eur, 'EUR/year',
        'Concentrate plus bulk feed expenditure; included in livestock costs, not additive')
    # Explicit monetary aliases for harmonised columns previously lacking units.
    aliases = {'support_envir_h_eur': 'envir_payments_h',
               'support_misc_h_eur': 'miscellaneous_h',
               'support_dfd_h_eur': 'decoup_forest_disease_h'}
    for name, old in aliases.items():
        add(name, d[old], 'EUR', 'Unchanged alias of '+old+'; harmonised source grouping')
    support = ['sub_disadv_eur', 'sub_lstock_direct_eur', 'support_misc_h_eur',
               'sub_tillage_eur', 'sub_organic_eur', 'support_envir_h_eur', 'support_dfd_h_eur']
    add('acct_support_group_gap', d[support].sum(axis=1, min_count=len(support))-d.sub_total_eur,
        'EUR', 'Seven harmonised support groups minus total; audit with rounding, no correction')
    for name in ['farm_output_exsupport_eur', 'fixed_asset_stock_eur',
                 'depreciation_total_eur', 'purchased_feed_eur', *aliases]:
        add('r24_'+name, d[name]*d.cpi_factor_2024, 'provisional 2024 EUR',
            'Inherited CPI purchasing-power conversion of '+name+'; not agricultural deflation')

    # A release-specific accounting reconstruction, not an approved CH4 mapping.
    split = d.female_gt2yrs_breedng_avg_no+d.female_gt2yrs_fattening_avg_no
    use_split = d.year.ge(2023) & split.notna()
    add('female_gt2_inventory_n', d.female_cattle_gt2y_n.where(~d.year.ge(2023), split),
        'average heads', 'Raw female >2 through 2022; breeding plus fattening from 2023; candidate')
    add('female_gt2_source_rule', np.where(d.year.lt(2023), 0, np.where(use_split, 1, 2)).astype('int8'),
        'code', '0=old category; 1=2023+ split sum; 2=2023+ missing split; not EF approval')
    cats = ['dairy_cows_n', 'cattle_cows_n', 'heifer_incalf_n', 'calf_lt6m_n',
            'calf_6_12m_n', 'male_cattle_1_2y_n', 'female_cattle_1_2y_n',
            'male_cattle_gt2y_n', 'female_cattle_gt2y_n', 'beef_bulls_n']
    raw_sum = d[cats].sum(axis=1, min_count=len(cats))
    add('cattle_inventory_raw_gap', raw_sum-d.cattle_n, 'heads', 'Raw candidate category sum minus total cattle')
    add('cattle_inventory_h_gap', raw_sum-d.female_cattle_gt2y_n+d.female_gt2_inventory_n-d.cattle_n,
        'heads', 'Candidate sum after female release reconstruction minus total cattle; audit only')
    # This excludes only impossible land relationships/account failures, not tails.
    strict = (d.sample_activity.eq(1) & d.flag_pasture_above_uaa.eq(0)
              & d.flag_bovine_above_total.eq(0) & d.flag_account_gap.eq(0))
    add('sample_fdn_strict', strict.astype('int8'), 'flag', 'Activity with land/LU/account identity checks')
    econ = strict & d.livestock_output_eur.gt(0) & d.lstock_costs_eur.gt(0)
    add('sample_fdn_econ', econ.astype('int8'), 'flag', 'Strict sample plus positive combined livestock output and direct costs')
    controls = econ & d.holder_age_h.between(18, 100) & d.soil_group3.isin([1, 2, 3])
    add('sample_fdn_controls', controls.astype('int8'), 'flag', 'Optional complete age18-100 and soil1-3 sample; no filling')
    # Preserve negative FFI. Logs apply only to strictly positive inputs.
    features = {'ln_sr_fdn': d.sr_bovine_pasture, 'ln_uaa_fdn': d.uaa_ha,
                'ln_lsout_r24_fdn': d.r24_livestock_output_eur,
                'ln_lscost_r24_fdn': d.r24_lstock_costs_eur}
    for name, val in features.items():
        add(name, np.log(val.where(val.gt(0))), 'log', 'Natural logarithm; nonpositive values remain missing')
    group = d.groupby('farm_id', sort=False)
    adjacent = d.year.sub(group.year.shift()).eq(1)
    lagcols = list(features)+['other_grazing_lu', 'holder_age_h', 'soil_group3',
                            'awu_total', 'labour_days', 'fixed_asset_stock_eur']
    for name in lagcols:
        add('l1_'+name, group[name].shift().where(adjacent), 'lagged '+name,
            'Previous accounting year only; missing across gaps and at entry')
    add('dln_sr_fdn', (d.ln_sr_fdn-d.l1_ln_sr_fdn).where(d.pair_activity.eq(1)),
        'log change', 'Adjacent-year log stocking-rate change; observed outcome, not ex ante input')
    lag_econ = group.sample_fdn_econ.shift()
    pair = d.pair_same_system.eq(1) & econ & lag_econ.eq(1)
    add('pair_fdn_econ', pair.astype('int8'), 'flag', 'Adjacent same-system pair with both economic/land samples eligible')
    observed = d.so_h_source.eq('OBS_REF')
    core = pair & d.year.ge(2015) & observed & group.so_h_source.shift().eq('OBS_REF')
    add('pair_fdn_observed', core.astype('int8'), 'flag', 'Economic pair; both years >=2014 official reference system labels')
    add('fdn_train_observed', (core & d.year.le(2021)).astype('int8'), 'flag', 'Primary prospective training pairs ending through 2021')
    add('fdn_holdout_observed', (core & d.year.between(2022, 2024)).astype('int8'), 'flag', 'Reserved 2022-2024 official-label pairs; do not tune on outcomes')
    lastarea = group.pasture_ha.shift().where(adjacent)
    add('pair_fdn_landstable', (pair & d.pasture_ha.div(lastarea).sub(1).abs().le(.05)).astype('int8'),
        'flag', 'Optional descriptive sensitivity: pasture changes within 5%; selects on realised land')
    # Only training-period, observed-label economic rows contribute farm means.
    training_rows = econ & observed & d.year.between(2014, 2021)
    add('fdn_mean_training_row', training_rows.astype('int8'), 'flag', 'Rows used for training-only farm means')
    for name in ['ln_sr_fdn', 'ln_uaa_fdn', 'ln_lsout_r24_fdn', 'ln_lscost_r24_fdn']:
        val = d[name].where(training_rows).groupby(d.farm_id).transform('mean')
        add('trmean_'+name, val, 'training mean', '2014-2021 observed-label eligible farm mean; never uses holdout')
    seen = d.farm_id.isin(d.loc[training_rows, 'farm_id'])
    add('fdn_farm_seen_training', seen.astype('int8'), 'flag', 'Has eligible observed-label 2014-2021 training row')
    # Diagnostic ranges fixed from training data. No automatic trimming.
    thresholds = []
    for system, part in d.loc[training_rows].groupby('farm_system_h'):
        for col in ['sr_bovine_pasture', 'r24_livestock_output_eur', 'r24_lstock_costs_eur', 'r24_ffi_eur']:
            thresholds.append({'farm_system': system, 'variable': col, 'training_n': part[col].count(),
                'p005': part[col].quantile(.005), 'p995': part[col].quantile(.995),
                'action': 'diagnostic_only_no_deletion'})
    pd.DataFrame(thresholds).to_csv(ROOT/'outputs/checks/training_only_ranges.csv', index=False)
    # Explicit, nested sample flow, keeping record and pair units separate.
    stages = ['sample_activity', 'sample_fdn_strict', 'sample_fdn_econ', 'sample_fdn_controls',
              'pair_fdn_econ', 'pair_fdn_observed', 'fdn_train_observed', 'fdn_holdout_observed',
              'pair_fdn_landstable']
    flow = []
    for stage in stages:
        for system, g in d.loc[d[stage].eq(1)].groupby('farm_system_h'):
            flow.append(dict(stage=stage, farm_system_h=system, n=len(g), farms=g.farm_id.nunique()))
    pd.DataFrame(flow).to_csv(ROOT/'outputs/tables/foundation_sample_flow.csv', index=False)
    physical = []
    for year, g in d.loc[d.sample_activity.eq(1)].groupby('year'):
        physical.append(dict(year=int(year), n=len(g),
            raw_complete=int(g.cattle_inventory_raw_gap.notna().sum()),
            reconstructed_complete=int(g.cattle_inventory_h_gap.notna().sum()),
            raw_within_1head=float(g.cattle_inventory_raw_gap.dropna().abs().le(1.000001).mean()),
            reconstructed_within_1head=float(g.cattle_inventory_h_gap.dropna().abs().le(1.000001).mean()),
            reconstructed_abs_p95=float(g.cattle_inventory_h_gap.abs().quantile(.95))))
    pd.DataFrame(physical).to_csv(ROOT/'outputs/checks/cattle_release_reconciliation.csv', index=False)
    coverage = []
    for year, g in d.loc[d.sample_activity.eq(1)].groupby('year'):
        for col in ['holder_age_h', 'soil_group3', 'awu_total', 'labour_days',
                    'work_hours', 'fixed_asset_stock_eur', 'livestock_output_eur', 'lstock_costs_eur',
                    'female_gt2_inventory_n', 'acct_support_group_gap']:
            coverage.append(dict(year=int(year), variable=col, n=len(g),
                observed=int(g[col].notna().sum()), missing=int(g[col].isna().sum()),
                zero=int(g[col].eq(0).sum()), negative=int(g[col].lt(0).sum())))
    pd.DataFrame(coverage).to_csv(ROOT/'outputs/checks/foundation_variable_coverage.csv', index=False)
    pd.testing.assert_frame_equal(original, d[original.columns])
    assert d.loc[~adjacent, ['l1_'+c for c in lagcols]].isna().all().all()
    assert d.fdn_train_observed.add(d.fdn_holdout_observed).equals(d.pair_fdn_observed)
    assert d.acct_totalcost_alt_gap.abs().max() < .051
    with pd.read_stata(source, iterator=True, convert_categoricals=False) as r:
        labels = r.variable_labels()
    labels.update({x['variable']: x['definition'][:80] for x in register})
    target = ROOT/'data/processed/nfs_model_foundation_v0_3.dta'
    d.to_stata(target, write_index=False, version=118, variable_labels=labels,
        data_label='StockRateSim audited foundation v0.3; no fitted policy or methane model')
    reopened = pd.read_stata(target, convert_categoricals=False)
    pd.testing.assert_frame_equal(d, reopened, check_dtype=False)
    pd.DataFrame(register).to_csv(ROOT/'config/foundation_variable_register.csv', index=False)
    assert sha256(source) == before
    audit = {'input_sha256': before, 'source_unchanged': True, 'original_panel_sha256': sha256(ROOT / CONFIG['source_panel']),
        'rows': len(d), 'farms': int(d.farm_id.nunique()), 'derived_variables': len(register),
        'counts': {c: int(d[c].sum()) for c in stages},
        'heldout_new_farm_pairs': int((d.fdn_holdout_observed.eq(1) & ~seen).sum()),
        'cost_alt_identity_max_abs_eur': float(d.acct_totalcost_alt_gap.abs().max()),
        'models_fitted': 0, 'methane_calculated': False, 'status': 'foundation_only'}
    write_json(ROOT/'outputs/checks/foundation_audit.json', audit)
    print(audit)


if __name__ == '__main__':
    main()
