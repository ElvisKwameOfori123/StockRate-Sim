"""Intra-class correlation of the Stage 1 equations: share of residual variance due to persistent farm effects.

Within (FE) regression as in the Stage 1 FE benchmark (03_panel_estimators.do) (sample s1_a, farms with >= 2 years; ln SR [+ ln SR^2 where quadratic],
ln pasture, asinh other grazing LU, year effects). rho = sigma_u^2 / (sigma_u^2 + sigma_e^2), defined as Stata's xtreg, fe:
sigma_e^2 = RSS / (N - farms - k), sigma_u = SD over observations of the estimated farm effects.
Checks the slope on ln SR against the saved FE coefficient. Writes outputs/stage1_review/stage1_icc.csv.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT

NAME={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other'}
d0=pd.read_stata(ROOT/'data/processed/nfs_stage1_review.dta',convert_categoricals=False)
ref=pd.read_csv(ROOT/'outputs/models/panel_estimator_coefficients.csv')
rows=[]
for s in NAME:
    for t in ['output','cost']:
        quad=s=='SO1' or (s=='SO2A' and t=='output')
        d=d0[(d0.farm_system_h==s)&(d0.s1_a==1)].copy();d=d[d.groupby('farm_id').farm_id.transform('size')>=2]
        xs=['econ_ln_sr']+(['econ_ln_sr2'] if quad else [])+['econ_ln_pasture','econ_asinh_other']
        X=pd.concat([d[xs],pd.get_dummies(d.year,prefix='y',drop_first=True,dtype=float)],axis=1);y=d[f'econ_ln_{t}']
        g=d.farm_id
        Xw=X-X.groupby(g).transform('mean');yw=y-y.groupby(g).transform('mean')
        b=np.linalg.lstsq(Xw.to_numpy(float),yw.to_numpy(float),rcond=None)[0]
        e=yw.to_numpy()-Xw.to_numpy(float)@b
        N,G,k=len(d),g.nunique(),X.shape[1]
        se2=(e**2).sum()/(N-G-k)
        u=(y-X.to_numpy(float)@b).groupby(g).transform('mean');u=u-u.mean()
        su2=u.var(ddof=1)
        fe=float(ref[(ref.farm_system_h==s)&(ref.target==t)&(ref.estimator=='FE')&(ref.parameter=='econ_ln_sr')].coefficient.iloc[0])
        assert abs(b[0]-fe)<1e-6,(s,t,b[0],fe)
        rows.append(dict(farm_system_h=s,system=NAME[s],target=t,farm_years=N,farms=G,sigma_u=np.sqrt(su2),sigma_e=np.sqrt(se2),rho=su2/(su2+se2)))
R=pd.DataFrame(rows);R.to_csv(ROOT/'outputs/stage1_review/stage1_icc.csv',index=False);print(R.round(3).to_string(index=False))
