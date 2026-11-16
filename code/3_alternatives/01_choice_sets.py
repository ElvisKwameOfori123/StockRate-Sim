"""Step 3: herd-size choice sets from the selected Stage 1 CRE equations.

Every same-system adjacent farm-year pair becomes one choice case. Alternatives
are herd ratios on the t-1 pasture, one per equal-width band in k=ln(LU_t/LU_t-1);
the observed k is kept exactly in its band, so nothing is matched to a grid point.
Output and direct cost respond through the selected CRE within-farm slopes,
anchored on t-1 observed accounts; land, overheads and other livestock stay fixed.
No behaviour is estimated here. Farm-level files stay under ignored data/.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, sha256, write_json

CFG=json.loads((ROOT/'config/choice_set_v1.json').read_text())
SOURCE=ROOT/'data/processed/nfs_economic_inputs_v0_7.dta'
PRIVATE=ROOT/'data/processed/choice_set_v1'
OUT=ROOT/'outputs/choice_set_v1'
CH4=['ch4v_total_natmix_kg','ch4v_total_lo_kg','ch4v_total_hi_kg']


def load_response_models():
    # Same provenance gate as 18_build_economic_alternatives.py.
    folder=ROOT/'outputs/stage1_review/CRE_principal'
    audit=json.loads((folder/'verification.json').read_text())
    source=folder/'economic_models_CRE_selected.json'
    assert audit['passed'] and audit['principal_estimator']=='CRE'
    assert sha256(source)==audit['CRE_model_export_sha256']
    assert sha256(SOURCE)==audit['economic_input_sha256']
    models=json.loads(source.read_text())
    assert len(models)==6 and all(x['estimator']=='CRE' for x in models)
    out={}
    for x in models:
        b=dict(zip(x['regressors'],x['coefficients']))
        out[(x['farm_system_h'],x['target'])]=dict(b1=b['econ_ln_sr'],b2=b.get('econ_ln_sr2',0.),form=x['form'],
            p01=x['training_sr_p01'],p99=x['training_sr_p99'])
    return out,sha256(source)


def build_cases(d):
    d=d.sort_values(['farm_id','year']).reset_index(drop=True)
    g=d.groupby('farm_id',sort=False)
    cols=['year','farm_system_h','so_h_source','econ_full_sample','lu_bovine','pasture_ha','econ_ln_sr',
          'r24_livestock_output_eur','r24_lstock_costs_eur','r24_ffi_eur','ch4p_inventory_screen',*CH4]
    prev={c:g[c].shift() for c in cols}
    pair=d.econ_full_sample.eq(1)&prev['econ_full_sample'].eq(1)&d.year.sub(prev['year']).eq(1)&d.farm_system_h.eq(prev['farm_system_h'])
    c=d.loc[pair,['farm_id','year','farm_system_h','survey_weight']].copy()
    for name,col in [('lu0','lu_bovine'),('area0','pasture_ha'),('x0','econ_ln_sr'),('output0','r24_livestock_output_eur'),
                     ('cost0','r24_lstock_costs_eur'),('ffi0','r24_ffi_eur'),('ch4_screen0','ch4p_inventory_screen')]:
        c[name]=prev[col].loc[pair].astype(float)
    for col in CH4:c[col.replace('ch4v_total_','ch4_').replace('_kg','_kg_per_lu0')]=prev[col].loc[pair]/c.lu0
    c['lu1']=d.loc[pair,'lu_bovine'];c['k_observed']=np.log(c.lu1/c.lu0)
    c['area_change']=d.loc[pair,'pasture_ha']/c.area0-1
    c['both_reference_labels']=(d.loc[pair,'so_h_source'].eq('OBS_REF')&prev['so_h_source'].loc[pair].eq('OBS_REF')).astype('int8')
    c['land_within_5pct']=c.area_change.abs().le(.05).astype('int8')
    c=c.reset_index(drop=True);c.insert(0,'case_id',np.arange(1,len(c)+1))
    assert np.allclose(c.x0,np.log(c.lu0/c.area0))
    return c


def expand(cases,models,lo,hi,J,rng,chosen=True):
    """One row per case and band; the observed k replaces the draw in its own band."""
    width=(np.log(hi)-np.log(lo))/J
    n=len(cases);band=np.arange(J)
    if chosen:k=np.log(lo)+width*(band[None,:]+rng.uniform(size=(n,J)))
    else:k=np.log(lo)+width*(band[None,:]+.5)+np.zeros((n,1))
    obs_band=None
    if chosen:
        kobs=cases.k_observed.to_numpy()
        obs_band=np.clip(np.floor((kobs-np.log(lo))/width).astype(int),0,J-1)
        k[np.arange(n),obs_band]=kobs
    a=pd.DataFrame(dict(case_id=np.repeat(cases.case_id.to_numpy(),J),alt=np.tile(band+1,n),k=k.ravel()))
    if chosen:a['chosen']=(np.tile(band,n)==np.repeat(obs_band,J)).astype('int8')
    a=a.merge(cases,on='case_id',how='left',validate='many_to_one')
    a['lu']=a.lu0*np.exp(a.k);a['sr']=a.lu/a.area0;x=a.x0+a.k
    a['output']=np.nan;a['cost']=np.nan
    for (system,target),m in models.items():
        take=a.farm_system_h.eq(system).to_numpy()
        z0=a.loc[take,target+'0'].to_numpy();xx=x[take].to_numpy();x0=a.loc[take,'x0'].to_numpy()
        a.loc[take,target]=z0*np.exp(m['b1']*(xx-x0)+m['b2']*(xx**2-x0**2))
        a.loc[take,target+'_sr_elasticity']=m['b1']+2*m['b2']*xx
        a.loc[take,'outside_'+target+'_support']=(~a.loc[take,'sr'].between(m['p01'],m['p99'])).astype('int8').to_numpy()
    a['outside_stage1_support']=(a.outside_output_support.gt(0)|a.outside_cost_support.gt(0)).astype('int8')
    a['delta_output']=a.output-a.output0;a['delta_cost']=a.cost-a.cost0
    a['delta_ffi']=a.delta_output-a.delta_cost;a['ffi']=a.ffi0+a.delta_ffi
    for col in CH4:
        name=col.replace('ch4v_total_','ch4_').replace('_kg','')
        a[name+'_kg']=a[name+'_kg_per_lu0']*a.lu
    a['ch4_tco2e']=a.ch4_natmix_kg*CFG['gwp100_ch4']/1000
    n=CFG['nitrates_flag']
    for limit in n['limits_kg_n_per_ha']:
        a[f'above_n{limit}_assumed']=(a.sr*n['organic_n_kg_per_bovine_lu']>limit).astype('int8')
    return a


def check(a,cases,J,chosen=True):
    assert len(a)==len(cases)*J and not a.duplicated(['case_id','alt']).any()
    num=a.select_dtypes('number')
    assert np.isfinite(num.drop(columns=[c for c in num if c.endswith('support')]).to_numpy(float)).all()
    assert np.allclose(a.ffi-a.ffi0,a.delta_output-a.delta_cost,rtol=0,atol=1e-6)
    if chosen:
        per=a.groupby('case_id').chosen.sum();assert per.eq(1).all()
        c=a.loc[a.chosen.eq(1)].set_index('case_id').k
        assert np.allclose(c.to_numpy(),cases.set_index('case_id').loc[c.index,'k_observed'].to_numpy(),rtol=0,atol=1e-12)
    # Bands are ordered and do not overlap within a case.
    assert a.sort_values(['case_id','alt']).groupby('case_id').k.apply(lambda s:s.is_monotonic_increasing).all()


def zero_change_reproduces(cases,models):
    z=cases.copy();z['k_observed']=0.
    a=expand(z,models,1.,1.,1,None,chosen=False)
    for t in ['output','cost','ffi']:
        assert np.allclose(a[t],a[t+'0'],rtol=1e-13,atol=1e-8),t
    return True


def summaries(a,cases,variant,minimum):
    rows=[]
    for system,g in a.groupby('farm_system_h'):
        nc=g.case_id.nunique()
        for alt,h in g.groupby('alt'):
            if nc<minimum:continue
            rows.append(dict(variant=variant,farm_system_h=system,alt=alt,cases=nc,
                median_herd_ratio=float(np.exp(h.k.median())),
                chosen_share=float(h.chosen.mean()) if 'chosen' in h else np.nan,
                median_delta_ffi_eur=float(h.delta_ffi.median()),
                mean_delta_ffi_eur=float(h.delta_ffi.mean()),
                median_delta_ffi_pct_of_output0=float((h.delta_ffi/h.output0).median()*100),
                share_outside_stage1_support=float(h.outside_stage1_support.mean()),
                share_above_n170_assumed=float(h.above_n170_assumed.mean()),
                share_above_n220_assumed=float(h.above_n220_assumed.mean())))
    return rows


def main():
    PRIVATE.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    before=sha256(SOURCE)
    models,model_hash=load_response_models()
    d=pd.read_stata(SOURCE,convert_categoricals=False)
    cases=build_cases(d)
    assert zero_change_reproduces(cases,models)
    rng=np.random.default_rng(CFG['seed'])
    flow=[];table=[];audit={}
    for variant,v in CFG['variants'].items():
        lo,hi=v['ratio_bounds'];J=v['alternatives']
        inside=cases.k_observed.ge(np.log(lo))&cases.k_observed.le(np.log(hi))
        sub=cases.loc[inside].reset_index(drop=True)
        a=expand(sub,models,lo,hi,J,rng)
        check(a,sub,J)
        a.to_csv(PRIVATE/f'choice_set_{variant}.csv',index=False)
        if variant=='main_J20':a.to_stata(PRIVATE/f'choice_set_{variant}.dta',write_index=False,version=118)
        table+=summaries(a,sub,variant,CFG['min_cell_count_for_aggregate_tables'])
        for system,g in cases.groupby('farm_system_h'):
            gi=inside[g.index]
            flow.append(dict(variant=variant,farm_system_h=system,adjacent_same_system_pairs=len(g),
                inside_ratio_bounds=int(gi.sum()),
                inside_and_reference_labels=int((gi&g.both_reference_labels.eq(1)).sum()),
                inside_and_land_within_5pct=int((gi&g.land_within_5pct.eq(1)).sum()),
                inside_reference_land5_from_2015=int((gi&g.both_reference_labels.eq(1)&g.land_within_5pct.eq(1)&g.year.ge(2015)).sum()),
                farms=int(g.farm_id.nunique()),years=f'{int(g.year.min())}-{int(g.year.max())}'))
        audit[variant]=dict(cases=len(sub),rows=len(a),one_chosen_per_case=True,chosen_equals_observed_k=True,
            share_rows_outside_stage1_support=float(a.outside_stage1_support.mean()),
            share_chosen_outside_stage1_support=float(a.loc[a.chosen.eq(1),'outside_stage1_support'].mean()))
    pd.DataFrame(cases).to_csv(PRIVATE/'choice_cases.csv',index=False)
    # Simulation set for the 2024 policy year: same bounds, band midpoints, 2024 anchors.
    base=d.loc[d.year.eq(2024)&d.econ_full_sample.eq(1)&d.ch4p_inventory_screen.eq(1)].copy()
    b=pd.DataFrame(dict(case_id=np.arange(1,len(base)+1),farm_id=base.farm_id.to_numpy(),year=2025,
        farm_system_h=base.farm_system_h.to_numpy(),survey_weight=base.survey_weight.to_numpy(),
        lu0=base.lu_bovine.to_numpy(float),area0=base.pasture_ha.to_numpy(float),x0=base.econ_ln_sr.to_numpy(float),
        output0=base.r24_livestock_output_eur.to_numpy(float),cost0=base.r24_lstock_costs_eur.to_numpy(float),
        ffi0=base.r24_ffi_eur.to_numpy(float)))
    for col in CH4:b[col.replace('ch4v_total_','ch4_').replace('_kg','_kg_per_lu0')]=base[col].to_numpy(float)/b.lu0
    m=CFG['variants']['main_J20']
    sim=expand(b,models,*m['ratio_bounds'],m['alternatives'],None,chosen=False)
    check(sim,b,m['alternatives'],chosen=False)
    sim.to_csv(PRIVATE/'simulation_2024_alternatives.csv',index=False)
    table+=summaries(sim,b,'simulation_2024_midpoints',CFG['min_cell_count_for_aggregate_tables'])
    pd.DataFrame(flow).to_csv(OUT/'sample_flow.csv',index=False)
    pd.DataFrame(table).to_csv(OUT/'alternatives_by_system_and_band.csv',index=False)
    # Marginal economic signal near the inherited herd: does +/-10% raise or lower FFI?
    signal=[]
    for system in sorted(cases.farm_system_h.unique()):
        cs=cases.loc[cases.farm_system_h.eq(system)]
        for r in [.9,1.1]:
            one=expand(cs.assign(k_observed=0.),models,r,r,1,None,chosen=False)
            signal.append(dict(farm_system_h=system,herd_ratio=r,cases=len(cs),
                share_ffi_higher=float((one.delta_ffi>0).mean()),median_delta_ffi_eur=float(one.delta_ffi.median()),
                median_delta_ffi_per_lu0_eur=float((one.delta_ffi/one.lu0).median())))
    pd.DataFrame(signal).to_csv(OUT/'marginal_income_signal.csv',index=False)
    assert sha256(SOURCE)==before
    write_json(OUT/'choice_set_audit.json',dict(version=CFG['version'],source_sha256=before,
        stage1_model_export_sha256=model_hash,stage1_forms={f'{s}_{t}':m['form'] for (s,t),m in models.items()},
        adjacent_same_system_cases=len(cases),zero_change_reproduces_accounts=True,variants=audit,
        simulation_2024_farms=len(b),seed=CFG['seed'],source_unchanged=True,
        anchor='t-1 observed accounts, real 2024 euros',held_fixed='pasture (t-1), overheads, other livestock, system',
        note='Stage 1 coefficients use the full panel, including each case farm; a cross-fitted sensitivity is a later option.',
        behaviour_estimated=False))
    print(f'Choice cases {len(cases):,}; main J20 rows {audit["main_J20"]["rows"]:,}; 2024 simulation farms {len(b)}.')


if __name__=='__main__':main()
