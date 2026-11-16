"""In-sample fit of the selected behavioural models: McFadden pseudo-R2 and mean probability of the observed choice.

Null model: uniform choice over the J alternatives, ll_null = n * ln(1/J) (stated explicitly; not Stata's null).
Refits each selected model in Python (06_main_model_selection) on its full estimation sample and checks the
log-likelihood against the Stata estimate in extension_clogit_coefficients.csv. Writes outputs/behaviour_v1/fit_diagnostics.csv.
"""
import importlib.util
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT

spec=importlib.util.spec_from_file_location('x',ROOT/'code/4_behaviour/06_main_model_selection.py')
x=importlib.util.module_from_spec(spec);spec.loader.exec_module(x);v=x.v
NAME={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other'}

adopted=json.loads((ROOT/'outputs/behaviour_v1/extension_decision.json').read_text())['adopted']
stata=pd.read_csv(ROOT/'outputs/behaviour_v1/extension_clogit_coefficients.csv')
d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_extension.csv')
rows=[]
for s in NAME:
    m=v.CL(d.loc[d.farm_system_h.eq(s)],adopted[s]).fit();ll,_,p=m.loglik(m.b)
    ll=float(np.sum(ll)) if np.ndim(ll) else float(ll)
    ll_stata=float(stata[(stata.farm_system_h==s)&(stata.model==adopted[s])].ll.iloc[0])
    assert abs(ll-ll_stata)<0.5,(s,ll,ll_stata)
    pobs=p[np.arange(m.n),m.chosen];null=m.n*np.log(1/m.J)
    rows.append(dict(farm_system_h=s,system=NAME[s],model=adopted[s],cases=m.n,alternatives=m.J,ll_model=ll_stata,ll_python=ll,
        ll_null_uniform=null,mcfadden_r2=1-ll_stata/null,mean_p_observed=float(pobs.mean()),geomean_p_observed=float(np.exp(ll_stata/m.n)),
        uniform_p=1/m.J,hit_rate=float((p.argmax(1)==m.chosen).mean())))
out=pd.DataFrame(rows);out.to_csv(ROOT/'outputs/behaviour_v1/fit_diagnostics.csv',index=False)
print(out.round(4).to_string(index=False))
