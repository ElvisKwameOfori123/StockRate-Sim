"""Collinearity diagnostics for the selected behavioural models (Supplementary Table S27).

The conditional logit is identified from variation across alternatives within each choice set, so the
regressors are demeaned within case before computing variance inflation factors (VIF) and the condition
index (square root of the ratio of largest to smallest eigenvalue of the standardised regressor covariance).
Year-specific k terms are included, as in the estimated models; the largest of their VIFs is reported.
These are linear diagnostics of the design matrix, not tests specific to the conditional logit.
Writes outputs/behaviour_v1/collinearity_vif.csv.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / '.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT

TERMS = {'L': ['inc', 'dhrs', 'kdn2', 'kup2', 'hdn', 'hup'],
         'C': ['inc', 'kdn2', 'kup2', 'kdn2_cap', 'kup2_cap', 'hdn', 'hup']}
NAME = {'SO1': 'Dairy', 'SO2A': 'Cattle rearing', 'SO2B': 'Cattle other'}

adopted = json.loads((ROOT / 'outputs/behaviour_v1/extension_decision.json').read_text())['adopted']
d = pd.read_csv(ROOT / 'data/processed/behaviour_v1/bh_extension.csv')
rows = []
for s in NAME:
    x = d.loc[d.farm_system_h.eq(s)].copy()
    terms = TERMS[adopted[s]]
    years = sorted(x.year.unique())
    for y in years:
        x[f'k_{y}'] = x.k * (x.year == y)
    cols = terms + [f'k_{y}' for y in years]
    w = x[cols].astype(float) - x.groupby('case_id')[cols].transform('mean').astype(float)
    w = w.loc[:, w.std() > 0]
    vif = pd.Series(np.diag(np.linalg.inv(np.corrcoef(w.values.T))), index=w.columns)
    z = (w - w.mean()) / w.std()
    ev = np.linalg.eigvalsh(np.cov(z.values.T))
    for t in terms:
        rows.append(dict(farm_system_h=s, system=NAME[s], term=t, vif=vif[t]))
    rows.append(dict(farm_system_h=s, system=NAME[s], term='max_year_k', vif=vif[[c for c in w.columns if c.startswith('k_')]].max()))
    rows.append(dict(farm_system_h=s, system=NAME[s], term='condition_index', vif=float(np.sqrt(ev.max() / ev.min()))))
out = pd.DataFrame(rows)
out.to_csv(ROOT / 'outputs/behaviour_v1/collinearity_vif.csv', index=False)
print(out.pivot(index='term', columns='system', values='vif').round(2).to_string())
