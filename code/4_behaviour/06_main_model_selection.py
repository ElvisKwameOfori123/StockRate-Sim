"""Validate the leisure and capital extension against the main model on one sample.

Adoption rule (same as Step 4, fixed in advance): an extension replaces the main
model in a system only if it improves both held-out-farm and 2022-2024 backcast
mean log-likelihood. Also reports the implied value of farm time (EUR/hour).
"""
import importlib.util
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, write_json

spec=importlib.util.spec_from_file_location('v',ROOT/'code/4_behaviour/03_income_only_validation.py')
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
CORE=v.CORE
v.MODELS.update({'base':(CORE,'year'),'L':(CORE+['dhrs'],'year'),'LI':(CORE+['dhrs','inc_dhrs'],'year'),
                 'C':(CORE+['kdn2_cap','kup2_cap'],'year'),'LC':(CORE+['dhrs','kdn2_cap','kup2_cap'],'year')})
EXT=['base','L','LI','C','LC']
OUT=ROOT/'outputs/behaviour_v1'


def main():
    d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_extension.csv')
    stata=pd.read_csv(OUT/'extension_clogit_coefficients.csv')
    stata['term']=stata.term.str.replace(r'^chosen:','',regex=True).str.replace(r'^(\d+)b\.',r'\1.',regex=True)
    cfg=v.CFG['validation'];rng=np.random.default_rng(cfg['seed']);rep=[];val=[];value=[]
    for system in v.SYSTEMS:
        ds=d.loc[d.farm_system_h.eq(system)]
        for model in EXT:
            m=v.CL(ds,model).fit();s=stata[(stata.farm_system_h==system)&(stata.model==model)]
            sb=dict(zip(s.term,s.b))
            rep.append(dict(farm_system_h=system,model=model,python_ll=m.ll,stata_ll=float(s.ll.iloc[0]),
                max_abs_coef_diff=float(max(abs(m.coef(n)-sb[n]) for n in m.names))))
            if model in ('L','LC'):
                beta,h=m.coef('inc'),m.coef('dhrs')
                value.append(dict(farm_system_h=system,model=model,income_coef=beta,hours_coef=h,
                    implied_value_of_farm_time_eur_per_hour=float(-h/beta) if beta>0 else np.nan))
        farms=ds.farm_id.unique();fold=dict(zip(rng.permutation(farms),np.arange(len(farms))%cfg['folds']));f=ds.farm_id.map(fold)
        for model in EXT:
            parts=[]
            for k in range(cfg['folds']):
                tr=v.CL(ds.loc[f.ne(k)],model).fit();te,(ll,_,p)=v.apply(tr,ds.loc[f.eq(k)],model)
                parts.append(v.pieces(te,ll,p,v.contract_freq(tr)))
            val.append(v.metrics(parts,system,model,'held_out_farms'))
            tr=v.CL(ds.loc[ds.year.le(cfg['backcast_train_last_year'])],model).fit()
            te,(ll,_,p)=v.apply(tr,ds.loc[ds.year.gt(cfg['backcast_train_last_year'])],model,extrapolate_years=True)
            val.append(v.metrics([v.pieces(te,ll,p,v.contract_freq(tr))],system,model,'backcast_2022_2024'))
    V=pd.DataFrame(val);V.to_csv(OUT/'extension_validation.csv',index=False)
    pd.DataFrame(rep).to_csv(OUT/'extension_reproduction.csv',index=False)
    pd.DataFrame(value).to_csv(OUT/'extension_value_of_time.csv',index=False)
    L=V.pivot_table(index=['farm_system_h','model'],columns='exercise',values='mean_loglik')
    adopt={}
    for system in v.SYSTEMS:
        b=L.loc[(system,'base')]
        better=[m for m in ['L','C','LC'] if (L.loc[(system,m)]>b).all()]
        adopt[system]=max(better,key=lambda m:L.loc[(system,m),'held_out_farms']) if better else 'base'
    write_json(OUT/'extension_decision.json',dict(rule='adopt only if both held-out-farm and 2022-2024 backcast mean log-likelihood improve; LI reported as a check only',
        adopted=adopt,max_coef_diff=float(pd.DataFrame(rep).max_abs_coef_diff.max())))
    print(pd.DataFrame(rep).round(6).to_string(index=False));print(L.round(4));print(pd.DataFrame(value).round(2));print(adopt)


if __name__=='__main__':main()
