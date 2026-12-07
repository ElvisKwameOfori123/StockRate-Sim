"""Exact common estimation samples, Mundlak means and independent FD/CRE checks.

Means are farm-by-system averages over the exact retrospective full estimation
sample, including separate averages of squared SR and year indicators. They are
not prospective predictors and are held fixed in stocking alternatives.
"""
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, sha256, write_json


def main():
    source=ROOT/'data/processed/nfs_economic_inputs_v0_7.dta';before=sha256(source)
    original=pd.read_stata(source,convert_categoricals=False).sort_values(['farm_id','year']).reset_index(drop=True)
    d=original.copy()
    eligible=d.econ_full_sample.eq(1)
    n=eligible.groupby([d.farm_id,d.farm_system_h]).transform('sum')
    d['cmp_sample']=(eligible&n.ge(2)).astype('int8')
    xvars=['econ_ln_sr','econ_ln_sr2','econ_ln_pasture','econ_asinh_other']+['econ_y'+str(y) for y in range(2001,2025)]
    derived={}
    group=d.groupby(['farm_id','farm_system_h'],sort=False)
    pair=d.cmp_sample.eq(1)&group.cmp_sample.shift().eq(1)&d.year.sub(group.year.shift()).eq(1)
    derived['cmp_fd_pair']=pair.astype('int8')
    for col in xvars:
        derived['cm_'+col]=d[col].where(d.cmp_sample.eq(1)).groupby([d.farm_id,d.farm_system_h]).transform('mean').where(d.cmp_sample.eq(1))
        derived['fd_'+col]=d[col].sub(group[col].shift()).where(pair)
    for target in ['output','cost']:
        derived['fd_econ_ln_'+target]=d['econ_ln_'+target].sub(group['econ_ln_'+target].shift()).where(pair)
    d=pd.concat([d,pd.DataFrame(derived)],axis=1).copy()
    specs=pd.read_csv(ROOT/'outputs/tables/economic_model_selection.csv')
    checks=[];jobs=[]
    for row in specs.itertuples():
        cols=['econ_ln_sr','econ_ln_pasture','econ_asinh_other']
        if row.selected_form=='quadratic':cols+=['econ_ln_sr2']
        cols+=['econ_y'+str(y) for y in range(2001,2025)]
        g=d.loc[d.cmp_sample.eq(1)&d.farm_system_h.eq(row.farm_system_h)]
        x=g[cols].to_numpy();means=g[['cm_'+c for c in cols]].to_numpy()
        augmented=np.column_stack([x,means,np.ones(len(g))])
        b,_,_,_=np.linalg.lstsq(augmented,g['econ_ln_'+row.target].to_numpy(),rcond=None)
        for col,value in zip(cols,b[:len(cols)]):
            checks.append(dict(farm_system_h=row.farm_system_h,target=row.target,form=row.selected_form,
                check_model='manual_CRE_OLS',variable=col,coefficient=float(value)))
        f=d.loc[d.cmp_fd_pair.eq(1)&d.farm_system_h.eq(row.farm_system_h)]
        xf=f[['fd_'+c for c in cols]].to_numpy();yf=f['fd_econ_ln_'+row.target].to_numpy()
        bf,_,rank,_=np.linalg.lstsq(xf,yf,rcond=None)
        assert rank==len(cols),(row.farm_system_h,row.target,'FD rank')
        for col,value in zip(cols,bf):
            checks.append(dict(farm_system_h=row.farm_system_h,target=row.target,form=row.selected_form,
                check_model='FD_OLS',variable=col,coefficient=float(value)))
        jobs.append(dict(farm_system_h=row.farm_system_h,target=row.target,form=row.selected_form))
    pd.DataFrame(checks).to_csv(ROOT/'outputs/models/estimator_independent_coefficients.csv',index=False)
    pd.DataFrame(jobs).to_csv(ROOT/'outputs/models/estimator_comparison_jobs.csv',index=False)
    with pd.read_stata(source,iterator=True,convert_categoricals=False) as r:labels=r.variable_labels()
    labels['cmp_sample']='Exact common FE/RE/CRE sample 2000-2024; >=2 eligible rows per farm/system'
    for name in derived:
        labels[name]=('Estimation-sample farm/system mean: '+name[3:])[:80] if name.startswith('cm_') else 'Adjacent-year same-system first difference; missing across gaps'
    pd.testing.assert_frame_equal(original,d[original.columns])
    d.to_stata(ROOT/'data/processed/nfs_estimator_comparison_v0_8.dta',write_index=False,version=118,variable_labels=labels)
    assert sha256(source)==before
    write_json(ROOT/'outputs/checks/estimator_comparison_inputs.json',dict(source_unchanged=True,input_sha256=before,
        level_rows=int(d.cmp_sample.sum()),fd_rows=int(pair.sum()),years=[2000,2024],
        means='exact common estimation sample; nonlinear terms averaged separately; year means included',
        retrospective_means_not_forecast_inputs=True))
    print(f'Common comparison sample: {int(d.cmp_sample.sum()):,} rows; {int(pair.sum()):,} adjacent FD pairs.')


if __name__=='__main__':main()
