"""Leisure and capital extension of the Step 4 behaviour model (income-leisure framework).

Leisure: hours at each alternative = own t-1 hours x exp(theta k), theta from the
within-farm hours equation (14_hours_equation.do). dhrs = change in hours per
inherited LU, in 100 hours. Capital: buildings + machinery replacement value per
inherited LU at t-1 (log, standardised within system) shifts the contraction and
expansion frictions; it is not a preference for capital. Files stay private.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT

PRIVATE=ROOT/'data/processed/behaviour_v1'


def capital_index(cap,lu,system,ref=None):
    """log capital per LU (EUR 000), standardised by the main-sample mean/SD of its system."""
    x=np.log1p(cap/lu/1000)
    return x if ref is None else (x-system.map(ref['mean']))/system.map(ref['sd'])


def main():
    theta=pd.read_csv(ROOT/'outputs/behaviour_v1/hours_equation.csv').set_index('farm_system_h').theta
    src=pd.read_stata(ROOT/'data/processed/nfs_economic_inputs_v0_7.dta',
        columns=['farm_id','year','work_hours','cap_bld_eur','cap_mach_eur'],convert_categoricals=False)
    prev=src.assign(year=src.year+1).rename(columns={'work_hours':'hours0','cap_bld_eur':'capbld0','cap_mach_eur':'capmach0'})
    d=pd.read_csv(PRIVATE/'bh_main_J20.csv').merge(prev,on=['farm_id','year'],how='left',validate='many_to_one')
    d['theta']=d.farm_system_h.map(theta)
    d['dhrs']=d.hours0*np.expm1(d.theta*d.k)/d.lu0/100
    raw=capital_index(d.capbld0+d.capmach0,d.lu0,d.farm_system_h)
    ok=d.hours0.gt(0)&raw.notna()
    case=d.loc[d.sample_main.eq(1)&ok].drop_duplicates('case_id')
    ref=raw[case.index].groupby(case.farm_system_h).agg(['mean','std']).rename(columns={'std':'sd'})
    d['capz']=capital_index(d.capbld0+d.capmach0,d.lu0,d.farm_system_h,ref)
    d['kdn2_cap']=d.kdn2*d.capz;d['kup2_cap']=d.kup2*d.capz;d['inc_dhrs']=d.inc*d.dhrs
    d['sample_ext']=(d.sample_main.eq(1)&ok).astype('int8')
    d=d.loc[d.sample_ext.eq(1)]
    d.to_csv(PRIVATE/'bh_extension.csv',index=False)
    d.to_stata(PRIVATE/'bh_extension.dta',write_index=False,version=118)
    ref.reset_index().to_csv(ROOT/'outputs/behaviour_v1/capital_index_reference.csv',index=False)
    print(d.drop_duplicates('case_id').groupby('farm_system_h').agg(cases=('case_id','size'),
        hours_per_lu=('hours0',lambda s:float((s/d.loc[s.index,'lu0']).median())),capz_sd=('capz','std')).round(2))


if __name__=='__main__':main()
