"""Audit saved CRE/FE estimates and export explicit CRE economic responses."""
import sys,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'.runtime'))
import pandas as pd
import numpy as np
OUT=ROOT/'outputs/stage1_review';NEW=OUT/'CRE_principal';NEW.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
c=pd.read_csv(OUT/'CRE_FE_native_coefficients.csv')
v=pd.read_csv(OUT/'CRE_FE_native_covariances.csv')
i=pd.read_csv(OUT/'CRE_FE_native_intervals.csv')
assert 'STAGE1_CRE_PROVENANCE_COMPLETED' in (ROOT/'logs/stata/12_stage1_CRE_provenance.log').read_text()
keys=['system','target','form','parameter']
cf=c[c.estimator=='FE'].merge(c[c.estimator=='CRE'],on=keys,suffixes=('_FE','_CRE'),validate='one_to_one')
cf['coefficient_gap']=cf.coefficient_CRE-cf.coefficient_FE
cf['se_gap']=cf.se_CRE-cf.se_FE
cf['se_ratio_CRE_FE']=cf.se_CRE/cf.se_FE
assert len(cf)==21 and cf.coefficient_gap.abs().max()<1e-8
cf.to_csv(NEW/'coefficient_SE_comparison.csv',index=False)
vf=v[v.estimator=='FE'].merge(v[v.estimator=='CRE'],on=['system','target','parameter1','parameter2'],suffixes=('_FE','_CRE'),validate='one_to_one')
vf['covariance_gap']=vf.covariance_CRE-vf.covariance_FE
vf.to_csv(NEW/'covariance_comparison.csv',index=False)
ci=i[i.estimator=='FE'].merge(i[i.estimator=='CRE'],on=['system','target','form','location','sr'],suffixes=('_FE','_CRE'),validate='one_to_one')
assert len(ci)==264
ci['elasticity_gap']=ci.elasticity_CRE-ci.elasticity_FE
ci['se_ratio_CRE_FE']=ci.se_CRE/ci.se_FE
ci['lower_bound_gap']=ci.ci_lo_CRE-ci.ci_lo_FE;ci['upper_bound_gap']=ci.ci_hi_CRE-ci.ci_hi_FE
ci.to_csv(NEW/'elasticity_interval_comparison.csv',index=False)
i[i.estimator=='CRE'].to_csv(NEW/'principal_elasticity_intervals.csv',index=False)
old=json.loads((ROOT/'outputs/models/economic_models_python.json').read_text())
metadata={(m['farm_system_h'],m['target']):m for m in old if m['stage']=='full_history'}
registry=[]
for (s,t),g in c[c.estimator=='CRE'].groupby(['system','target']):
 m=metadata[(s,t)];pars=g.parameter.tolist()
 registry.append(dict(stage='full_history',farm_system_h=s,target=t,form=m['form'],estimator='CRE',coefficient_component='xit_vars within-farm response',regressors=pars,coefficients=g.coefficient.tolist(),coefficient_source=f'outputs/models/compare_{s}_{t}_CRE.ster',covariance_source='outputs/stage1_review/CRE_FE_native_covariances.csv',training_rows=m['training_rows'],training_farms=m['training_farms'],start_year=2000,cutoff=2024,**{k:m[k] for k in ['training_sr_min','training_sr_max','training_sr_p01','training_sr_p99']},prediction='observed-account anchor; persistent CRE means and correlated effects held fixed; no level intercept or smearing exported'))
assert len(registry)==6
(NEW/'economic_models_CRE_selected.json').write_text(json.dumps(registry,indent=2),encoding='utf-8')
# Diagnostic response-ratio equivalence only, not a new scenario output set.
d=pd.read_stata(ROOT/'data/processed/nfs_economic_inputs_v0_7.dta',convert_categoricals=False)
d=d[d.year.eq(2024)&d.econ_full_sample.eq(1)]
equivalence=[]
for (s,t),g in cf.groupby(['system','target']):
 b=g.set_index('parameter');base=d[d.farm_system_h.eq(s)]
 x=np.log(base.sr_bovine_pasture.to_numpy());account=base['r24_livestock_output_eur' if t=='output' else 'r24_lstock_costs_eur'].to_numpy()
 for change in [-.30,-.20,-.10,-.05,0,.05,.10]:
  delta=np.log1p(change);qdelta=2*x*delta+delta**2
  ratios={}
  for e in ['FE','CRE']:
   logratio=b.loc['econ_ln_sr','coefficient_'+e]*delta
   if 'econ_ln_sr2' in b.index:logratio=logratio+b.loc['econ_ln_sr2','coefficient_'+e]*qdelta
   ratios[e]=np.exp(logratio)*np.ones(len(base))
  diff=np.abs(account*(ratios['CRE']-ratios['FE']))
  equivalence.append(dict(system=s,target=t,change_pct=100*change,farms=len(base),max_response_ratio_gap=float(np.max(np.abs(ratios['CRE']-ratios['FE']))),max_account_level_gap_eur=float(diff.max())))
eq=pd.DataFrame(equivalence);eq.to_csv(NEW/'response_ratio_equivalence.csv',index=False)
assert eq.max_account_level_gap_eur.max()<1e-5
summary=[]
for (s,t),g in ci.groupby(['system','target']):
 vg=vf[(vf.system==s)&(vf.target==t)]
 summary.append(dict(system=s,target=t,max_abs_slope_gap=float(cf[(cf.system==s)&(cf.target==t)].coefficient_gap.abs().max()),max_abs_covariance_gap=float(vg.covariance_gap.abs().max()),elasticity_se_ratio=float(g.se_ratio_CRE_FE.median()),max_interval_endpoint_gap=float(max(g.lower_bound_gap.abs().max(),g.upper_bound_gap.abs().max())),FE_df=None if g.df_FE.isna().all() else float(g.df_FE.dropna().iloc[0]),CRE_df=None if g.df_CRE.isna().all() else float(g.df_CRE.dropna().iloc[0])))
pd.DataFrame(summary).to_csv(NEW/'audit_summary_by_equation.csv',index=False)
report={'passed':True,'saved_models_read_only':True,'principal_estimator':'CRE','economic_equations':6,'new_regressions_estimated':0,'max_within_coefficient_gap':float(cf.coefficient_gap.abs().max()),'covariances_exactly_equal':bool(vf.covariance_gap.abs().max()<1e-12),'max_absolute_covariance_gap':float(vf.covariance_gap.abs().max()),'max_relative_elasticity_SE_difference':float((ci.se_ratio_CRE_FE-1).abs().max()),'max_interval_endpoint_gap':float(max(ci.lower_bound_gap.abs().max(),ci.upper_bound_gap.abs().max())),'max_response_ratio_account_gap_eur':float(eq.max_account_level_gap_eur.max()),'principal_intervals':'native CRE lincom covariance and reference distribution; FE intervals retained as comparison','production_counterfactuals_generated':False,'behaviour_or_policy_run':False}
report['CRE_model_export_sha256']=sha(NEW/'economic_models_CRE_selected.json')
report['economic_input_sha256']=sha(ROOT/'data/processed/nfs_economic_inputs_v0_7.dta')
(NEW/'verification.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
