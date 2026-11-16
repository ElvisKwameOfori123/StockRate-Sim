"""Taste shifters: which farmers respond differently to income and to herd contraction (for targeting only).

The selected model of each system is re-estimated with farm and holder characteristics interacted with
(a) income and (b) contraction resistance (k^2 if k<0). Characteristics come from the previous year and use
NFS codebook definitions only. Continuous shifters are standardised within system (coefficient = effect of +1 SD).
Results are descriptive heterogeneity: they are not used in the policy simulations.
Writes aggregates only: outputs/behaviour_v1/taste_shifter_*.csv and outputs/tables_v2/S_T14_taste_shifters.*
"""
import importlib.util
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
import numpy as np
import pandas as pd
from scipy.stats import norm
from common import ROOT

spec=importlib.util.spec_from_file_location('x',ROOT/'code/4_behaviour/06_main_model_selection.py')
x=importlib.util.module_from_spec(spec);spec.loader.exec_module(x);v=x.v
OUT=ROOT/'outputs/behaviour_v1';TAB=ROOT/'outputs/tables_v2'
NAME={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other'}
ADOPTED=json.loads((OUT/'extension_decision.json').read_text())['adopted']
SHIFTERS={'age':'Holder age (+1 SD)','poor_soil':'Poor soil (NFS soil group 3)','size':'Farm size, log UAA (+1 SD)',
          'other_grazing':'Share of non-bovine grazing LU (+1 SD)','tillage':'Tillage share of UAA (+1 SD)',
          'training':'Formal agricultural training','family_labour':'Unpaid family labour units (+1 SD)'}
CONT=['age','size','other_grazing','tillage','family_labour']
INC=[f'inc_{s}' for s in SHIFTERS];RES=[f'kdn2_{s}' for s in SHIFTERS]
for m in set(ADOPTED.values()):
    cols=v.MODELS[m][0]
    v.MODELS.update({f'{m}+inc':(cols+INC,'year'),f'{m}+res':(cols+RES,'year'),f'{m}+both':(cols+INC+RES,'year')})
TAGS=[('','Selected model'),('+inc','Shifters on income'),('+res','Shifters on contraction resistance'),('+both','Shifters on both')]


def cluster_se(m):
    _,g,p=m.loglik(m.b);X=m.X;px=np.einsum('nj,njp->np',p,X)
    H=np.einsum('nj,njp,njq->pq',p,X,X)-px.T@px
    S=pd.DataFrame(g).groupby(m.case.farm_id.to_numpy()).sum().to_numpy();G=len(S)
    Hi=np.linalg.inv(H);return np.sqrt(np.diag(Hi@(S.T@S)@Hi*G/(G-1)))


def data():
    d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_extension.csv')
    src=pd.read_stata(ROOT/'data/processed/nfs_economic_inputs_v0_7.dta',convert_categoricals=False,
        columns=['farm_id','year','holder_age','soil_code','uaa_ha','tillage_ha','lu_total','lu_dairy','lu_cattle',
                 'farm_md_formal_agri_training_yn','awu_unpaid'])
    c=src.assign(year=src.year+1)  # previous year's characteristics
    c['age']=c.holder_age.where(c.holder_age.between(18,100))
    c['poor_soil']=(c.soil_code//100).map({1:0,2:0,3:0,4:0,5:1,6:1})
    c['size']=np.log(c.uaa_ha.where(c.uaa_ha>0))
    c['other_grazing']=(1-(c.lu_dairy+c.lu_cattle)/c.lu_total).where(c.lu_total>0).clip(0,1)
    c['tillage']=(c.tillage_ha/c.uaa_ha).where(c.uaa_ha>0).clip(0,1)
    c['training']=c.farm_md_formal_agri_training_yn.map({1:1,3:1,2:0})
    c['family_labour']=c.awu_unpaid.where(c.awu_unpaid>=0)
    d=d.merge(c[['farm_id','year',*SHIFTERS]],on=['farm_id','year'],how='left',validate='many_to_one')
    d=d.loc[d[list(SHIFTERS)].notna().all(axis=1).groupby(d.case_id).transform('all')].copy()
    cases=d.drop_duplicates('case_id')
    for s in CONT:  # standardise within system on cases
        st=cases.groupby('farm_system_h')[s].agg(['mean','std'])
        d[s]=(d[s]-d.farm_system_h.map(st['mean']))/d.farm_system_h.map(st['std'])
    for s in SHIFTERS:d[f'inc_{s}']=d.inc*d[s];d[f'kdn2_{s}']=d.kdn2*d[s]
    return d


def main():
    sys.stdout.reconfigure(encoding='utf-8')
    d=data();cfg=v.CFG['validation'];coef=[];val=[]
    for s in NAME:
        sel=ADOPTED[s];ds=d.loc[d.farm_system_h.eq(s)]
        farms=ds.farm_id.unique();rng=np.random.default_rng(cfg['seed'])
        fold=dict(zip(rng.permutation(farms),np.arange(len(farms))%cfg['folds']));f=ds.farm_id.map(fold)
        for tag,_ in TAGS:
            model=sel+tag;m=v.CL(ds,model).fit();se=cluster_se(m)
            coef+=[dict(farm_system_h=s,model=model,term=n,b=b,se=e,p=2*norm.sf(abs(b/e)),ll=m.ll,cases=m.n)
                   for n,b,e in zip(m.names,m.b,se) if '#' not in n]
            parts=[]
            for k in range(cfg['folds']):
                tr=v.CL(ds.loc[f.ne(k)],model).fit();te,(ll,_,p)=v.apply(tr,ds.loc[f.eq(k)],model)
                parts.append(v.pieces(te,ll,p,v.contract_freq(tr)))
            val.append(v.metrics(parts,s,model,'held_out_farms'))
            tr=v.CL(ds.loc[ds.year.le(cfg['backcast_train_last_year'])],model).fit()
            te,(ll,_,p)=v.apply(tr,ds.loc[ds.year.gt(cfg['backcast_train_last_year'])],model,extrapolate_years=True)
            val.append(v.metrics([v.pieces(te,ll,p,v.contract_freq(tr))],s,model,'backcast_2022_2024'))
    C=pd.DataFrame(coef);V=pd.DataFrame(val)
    C.to_csv(OUT/'taste_shifter_coefficients.csv',index=False);V.to_csv(OUT/'taste_shifter_validation.csv',index=False)
    L=V.pivot_table(index=['farm_system_h','model'],columns='exercise',values='mean_loglik')
    cell=lambda r:f"{r.b:.3f}{'***' if r.p<.001 else '**' if r.p<.01 else '*' if r.p<.05 else ''} ({r.se:.3f})"
    rows=[]
    for key,lab in SHIFTERS.items():
        row={'Taste shifter':lab}
        for s in NAME:
            g=C[(C.farm_system_h==s)&(C.model==ADOPTED[s]+'+both')].set_index('term')
            row[f'{NAME[s]}: × income']=cell(g.loc[f'inc_{key}']);row[f'{NAME[s]}: × contraction resistance']=cell(g.loc[f'kdn2_{key}'])
        rows.append(row)
    for tag,lab in TAGS:
        rows.append({'Taste shifter':f'Held-out / backcast log-lik., {lab.lower()}',
            **{f'{NAME[s]}: × income':f"{L.loc[(s,ADOPTED[s]+tag),'held_out_farms']:.4f} / {L.loc[(s,ADOPTED[s]+tag),'backcast_2022_2024']:.4f}" for s in NAME},
            **{f'{NAME[s]}: × contraction resistance':'' for s in NAME}})
    T=pd.DataFrame(rows);T.to_csv(TAB/'S_T14_taste_shifters.csv',index=False)
    n={s:int(C[(C.farm_system_h==s)].cases.iloc[0]) for s in NAME}
    md=['# Taste shifters in the selected behavioural models, 2015–2024','','| '+' | '.join(T.columns)+' |','| '+' | '.join(['---']*len(T.columns))+' |']
    md+=['| '+' | '.join(map(str,r))+' |' for r in T.itertuples(index=False)]
    md+=['',f"Each system's selected model re-estimated with all shifters interacted with income and with contraction resistance (k² if k < 0), jointly; other terms as in Table 3. "
         'Positive income interactions: stronger response to income; positive contraction-resistance interactions: weaker resistance to herd cuts (the base term is negative). '
         'Characteristics from the previous year, NFS codebook definitions; continuous shifters standardised within system. Poor soil: soil group 3 (soil codes 5xx–6xx). '
         f"Cases: dairy {n['SO1']:,}, cattle rearing {n['SO2A']:,}, cattle other {n['SO2B']:,}. Farm-clustered SEs in parentheses. *** p<0.001, ** p<0.01, * p<0.05. "
         'Descriptive heterogeneity for targeting; not used in the policy simulations.']
    (TAB/'S_T14_taste_shifters.md').write_text('\n'.join(md)+'\n',encoding='utf-8')
    print(T.to_string(index=False))


if __name__=='__main__':main()
