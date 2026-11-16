"""Step 4 inputs: behaviour variables on the Step 3 choice sets, written for Stata.

Income is the Step 3 FFI change per inherited bovine LU in EUR 100. Frictions are
squared proportional herd changes, split by direction, plus fixed hurdles beyond
+/-5%. No coefficient is estimated here. Files stay under ignored data/.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, sha256, write_json

CFG=json.loads((ROOT/'config/behaviour_v1.json').read_text())
CHOICE=ROOT/'data/processed/choice_set_v1'
PRIVATE=ROOT/'data/processed/behaviour_v1'
VARIANTS=['main_J20','J10','J40','narrow_J20']
KEEP=['case_id','farm_id','year','farm_system_h','alt','chosen','k','inc','kdn2','kup2','hdn','hup','trend',
      'outside_stage1_support','sample_main','sample_hist','sample_all','lu0','output0','cost0','ffi0','delta_ffi']


def variables(a):
    h=np.log1p(CFG['hurdle_threshold'])
    a['inc']=a.delta_ffi/a.lu0/100
    a['kdn2']=np.where(a.k<0,a.k**2,0.);a['kup2']=np.where(a.k>0,a.k**2,0.)
    a['hdn']=(a.k<np.log(1-CFG['hurdle_threshold'])).astype('int8');a['hup']=(a.k>h).astype('int8')
    a['trend']=a.year-2020
    land=a.land_within_5pct.eq(1)
    a['sample_main']=(a.year.ge(2015)&a.both_reference_labels.eq(1)&land).astype('int8')
    a['sample_hist']=(a.year.le(2014)&land).astype('int8')
    a['sample_all']=land.astype('int8')
    return a


def main():
    PRIVATE.mkdir(parents=True,exist_ok=True)
    rows=[];hashes={}
    for v in VARIANTS:
        src=CHOICE/f'choice_set_{v}.csv';hashes[v]=sha256(src)
        a=variables(pd.read_csv(src))
        a=a.loc[a.sample_all.eq(1),KEEP]
        a['sys']=a.farm_system_h.map({'SO1':1,'SO2A':2,'SO2B':3}).astype('int8')
        a.to_stata(PRIVATE/f'bh_{v}.dta',write_index=False,version=118)
        a.to_csv(PRIVATE/f'bh_{v}.csv',index=False)
        for (s,flag),g in a.melt(id_vars=['farm_system_h','case_id'],value_vars=['sample_main','sample_hist','sample_all']).query('value==1').groupby(['farm_system_h','variable']):
            rows.append(dict(variant=v,farm_system_h=s,sample=flag,cases=g.case_id.nunique()))
    out=ROOT/'outputs/behaviour_v1';out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(out/'estimation_samples.csv',index=False)
    write_json(out/'preparation_audit.json',dict(version=CFG['version'],choice_set_sha256=hashes,
        income_unit=CFG['income_unit'],hurdle_threshold=CFG['hurdle_threshold']))
    print(pd.DataFrame(rows).pivot_table(index=['variant','farm_system_h'],columns='sample',values='cases').to_string())


if __name__=='__main__':main()
