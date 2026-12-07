"""Farm accounts, annual system metrics and panel diagnostics; additive inputs."""
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, initialise, sha256, write_json


def main():
    initialise()
    (ROOT/'outputs/models').mkdir(exist_ok=True)
    source=ROOT/'data/processed/nfs_research_inputs_v0_6.dta'
    before=sha256(source)
    original=pd.read_stata(source,convert_categoricals=False).sort_values(['farm_id','year']).reset_index(drop=True)
    d=original.copy()
    definitions={}
    def add(name,value,definition):
        assert name not in d and len(name)<=32
        d[name]=value;definitions[name]=definition
    add('econ_ln_sr',np.log(d.sr_bovine_pasture.where(d.sr_bovine_pasture.gt(0))), 'Log bovine LU/pasture ha; decision-margin regressor')
    add('econ_ln_sr2',d.econ_ln_sr**2,'Squared log stocking rate; curvature candidate')
    add('econ_ln_pasture',np.log(d.pasture_ha.where(d.pasture_ha.gt(0))),'Log pasture area; held fixed in alternatives')
    add('econ_asinh_other',np.arcsinh(d.other_grazing_lu),'Asinh non-bovine LU residual; rounding negatives retained')
    for target,col in [('output','r24_livestock_output_eur'),('cost','r24_lstock_costs_eur')]:
        add('econ_ln_'+target,np.log(d[col].where(d[col].gt(0))),'Log observed combined livestock '+target+'; verified 2024 purchasing-power EUR')
    required=['econ_ln_sr','econ_ln_pasture','econ_asinh_other','econ_ln_output','econ_ln_cost']
    full=d.sample_fdn_econ.eq(1)&d.year.between(2000,2024)&np.isfinite(d[required]).all(axis=1)
    add('econ_full_sample',full.astype('int8'),'Main eligible economic panel 2000-2024; harmonised systems retained')
    sample=full&d.year.ge(2014)&d.so_h_source.eq('OBS_REF')
    add('econ_sample',sample.astype('int8'),'Positive-account official-label economic sample; no automatic trimming')
    for year in range(2001,2025):add('econ_y'+str(year),d.year.eq(year).astype('int8'),'Year indicator; only years inside each estimation window enter its model')
    add('econ_margin_r24',d.r24_livestock_output_eur-d.r24_lstock_costs_eur,'Combined livestock gross margin in 2024 purchasing-power EUR')
    metrics={'econ_margin_ha':d.econ_margin_r24/d.pasture_ha.where(d.pasture_ha.gt(0)),
             'econ_ffi_uaa_ha':d.r24_ffi_eur/d.uaa_ha.where(d.uaa_ha.gt(0)),
             'econ_output_bovine_lu':d.r24_livestock_output_eur/d.lu_bovine.where(d.lu_bovine.gt(0)),
             'econ_ch4_pasture_ha':d.ch4v_total_natmix_kg/d.pasture_ha.where(d.pasture_ha.gt(0))}
    for col,v in metrics.items():add(col,v,'Descriptive ratio; combined output/LU is not enterprise milk or beef yield')
    group=d.groupby('farm_id',sort=False)
    adjacent=d.year.sub(group.year.shift()).eq(1)&d.farm_system_h.eq(group.farm_system_h.shift())
    for target,col in [('output','r24_livestock_output_eur'),('cost','r24_lstock_costs_eur')]:
        add('econ_persist_'+target,group[col].shift().where(adjacent&group.econ_sample.shift().eq(1)),
            'Last adjacent-year same-system eligible real account; benchmark, not fitted response')
    annual=[]
    descriptive=['sr_bovine_pasture','lu_bovine','pasture_ha','r24_livestock_output_eur',
        'r24_lstock_costs_eur','r24_ffi_eur','econ_margin_r24','econ_margin_ha','econ_ffi_uaa_ha',
        'econ_output_bovine_lu','econ_ch4_pasture_ha']
    for (year,system),g in d.loc[full].groupby(['year','farm_system_h']):
        row=dict(year=int(year),farm_system_h=system,n=len(g),survey_weight_sum=g.survey_weight.sum())
        for col in descriptive:
            ok=g[col].notna()&g.survey_weight.gt(0)
            row[col+'_mean']=g[col].mean();row[col+'_median']=g[col].median()
            row[col+'_wmean']=np.average(g.loc[ok,col],weights=g.loc[ok,'survey_weight'])
        row['sr_ratio_weighted_totals']=np.average(g.lu_bovine,weights=g.survey_weight)/np.average(g.pasture_ha,weights=g.survey_weight)
        annual.append(row)
    pd.DataFrame(annual).to_csv(ROOT/'outputs/tables/economic_annual_system_metrics.csv',index=False)
    panel=[]
    for system,g in d.loc[full].groupby('farm_system_h'):
        counts=g.groupby('farm_id').year.nunique();means=g.groupby('farm_id').sr_bovine_pasture.transform('mean')
        consecutive=g.groupby('farm_id').year.diff().eq(1)
        panel.append(dict(farm_system_h=system,farm_years=len(g),unique_farms=g.farm_id.nunique(),
            median_observed_years=counts.median(),farms_all_25_years=int(counts.eq(25).sum()),
            consecutive_same_system_pairs=int(consecutive.sum()),within_sr_sd=(g.sr_bovine_pasture-means).std(),
            between_farm_mean_sr_sd=g.groupby('farm_id').sr_bovine_pasture.mean().std()))
    pd.DataFrame(panel).to_csv(ROOT/'outputs/tables/economic_panel_diagnostics.csv',index=False)
    d.loc[full].groupby(['year','farm_system_h']).size().rename('n').to_csv(ROOT/'outputs/checks/economic_sample_counts.csv')
    d.loc[sample].groupby(['year','farm_system_h']).size().rename('n').to_csv(ROOT/'outputs/checks/economic_recent_validation_counts.csv')
    with pd.read_stata(source,iterator=True,convert_categoricals=False) as r:labels=r.variable_labels()
    labels.update({k:v[:80] for k,v in definitions.items()})
    target=ROOT/'data/processed/nfs_economic_inputs_v0_7.dta'
    pd.testing.assert_frame_equal(original,d[original.columns])
    d.to_stata(target,write_index=False,version=118,variable_labels=labels,
        data_label='Economic input sample; farm metrics/system summaries/panel diagnostics')
    pd.DataFrame([dict(variable=k,definition=v) for k,v in definitions.items()]).to_csv(ROOT/'config/economic_variable_register.csv',index=False)
    assert sha256(source)==before
    write_json(ROOT/'outputs/checks/economic_inputs_audit.json',dict(rows=len(d),economic_full_panel_rows=int(full.sum()),economic_recent_rows=int(sample.sum()),
        source_unchanged=True,source_sha256=before,models_fitted=False))
    print(f'Economic inputs: {int(full.sum()):,} main 2000-2024 farm-years; {int(sample.sum()):,} recent validation rows; all {len(d):,} rows retained.')


if __name__=='__main__':main()
