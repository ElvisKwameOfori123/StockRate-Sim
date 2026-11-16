"""Restart the sequential review at distributions and economic regressions only."""
import sys,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'.runtime'))
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=ROOT/'outputs/stage1_review';OUT.mkdir(exist_ok=True)
src=ROOT/'data/processed/nfs_economic_inputs_v0_7.dta'
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
before=digest(src)
d=pd.read_stata(src,convert_categoricals=False).sort_values(['farm_id','year']).copy()
d['s1_lna']=np.log(d.awu_total.where(d.awu_total.gt(0)))
d['s1_cap']=np.arcsinh(d.r24_fixed_asset_stock_eur/10000)
d['s1_feed']=np.arcsinh(d.r24_purchased_feed_eur/10000)
d['s1_fert']=np.arcsinh(d.r24_fert_cost_eur/10000)
d['s1_a']=d.econ_full_sample.eq(1).astype('int8')
d['s1_b']=((d.s1_a==1)&d.s1_lna.notna()&d.s1_cap.notna()&d.r24_fixed_asset_stock_eur.ge(0)).astype('int8')
d['s1_c']=((d.s1_b==1)&d.s1_feed.notna()&d.s1_fert.notna()&d.r24_purchased_feed_eur.ge(0)&d.r24_fert_cost_eur.ge(0)).astype('int8')
metrics={'sr_bovine_pasture':'Bovine LU per pasture ha','lu_bovine':'Bovine livestock units','pasture_ha':'Pasture ha','r24_livestock_output_eur':'Combined livestock output 2024 EUR','r24_lstock_costs_eur':'Livestock direct costs 2024 EUR','r24_ffi_eur':'Family farm income 2024 EUR','awu_total':'Annual work units','r24_fixed_asset_stock_eur':'Machinery and buildings stock 2024 EUR','r24_purchased_feed_eur':'Purchased feed expenditure 2024 EUR','r24_fert_cost_eur':'Fertiliser expenditure 2024 EUR','soil_group3':'Soil group category'}
base=d[d.s1_a.eq(1)].copy()
distributions=[];annual=[];variation=[]
for s,g in base.groupby('farm_system_h'):
 for v,label in metrics.items():
  x=g[v].dropna();q=x.quantile([.01,.05,.25,.5,.75,.95,.99])
  distributions.append(dict(system=s,variable=v,definition=label,rows=len(g),observed=len(x),missing=int(g[v].isna().sum()),zero=int(x.eq(0).sum()),negative=int(x.lt(0).sum()),mean=x.mean(),sd=x.std(),minimum=x.min(),maximum=x.max(),**{f'p{int(p*100):02}':q.loc[p] for p in q.index}))
  means=g.groupby('farm_id')[v].transform('mean')
  variation.append(dict(system=s,variable=v,within_sd=(g[v]-means).std(),between_farm_mean_sd=g.groupby('farm_id')[v].mean().std(),farms_with_more_than_one_value=int(g.groupby('farm_id')[v].nunique().gt(1).sum())))
 for year,h in g.groupby('year'):
  for v in metrics:
   ok=h[v].notna()&h.survey_weight.gt(0)
   annual.append(dict(system=s,year=int(year),variable=v,n=int(h[v].notna().sum()),mean=h[v].mean(),median=h[v].median(),weighted_mean=np.average(h.loc[ok,v],weights=h.loc[ok,'survey_weight']) if ok.any() else np.nan))
pd.DataFrame(distributions).to_csv(OUT/'distributions_by_system.csv',index=False)
source_distributions=[]
for s,g in d.groupby('farm_system_h'):
 for v,label in metrics.items():
  x=g[v].dropna();q=x.quantile([.01,.05,.25,.5,.75,.95,.99])
  source_distributions.append(dict(system=s,variable=v,definition=label,source_rows=len(g),observed=len(x),missing=int(g[v].isna().sum()),zero=int(x.eq(0).sum()),negative=int(x.lt(0).sum()),mean=x.mean(),sd=x.std(),minimum=x.min(),maximum=x.max(),**{f'p{int(p*100):02}':q.loc[p] for p in q.index}))
pd.DataFrame(source_distributions).to_csv(OUT/'source_panel_distributions.csv',index=False)
d.groupby(['year','farm_system_h'],dropna=False).size().rename('farm_years').to_csv(OUT/'source_year_system_counts.csv')
availability=[]
for s,g in d.groupby('farm_system_h'):
 for v in metrics:
  availability.append(dict(system=s,variable=v,source_rows=len(g),observed=int(g[v].notna().sum()),missing_share=float(g[v].isna().mean())))
pd.DataFrame(availability).to_csv(OUT/'source_variable_availability.csv',index=False)
d.assign(soil_category=d.soil_group3.fillna(-999)).groupby(['farm_system_h','soil_category']).size().rename('farm_years').to_csv(OUT/'soil_category_counts.csv')
pd.DataFrame(annual).to_csv(OUT/'annual_system_summaries.csv',index=False)
pd.DataFrame(variation).to_csv(OUT/'within_between_variation.csv',index=False)
flow=[]
for s,g in d[d.farm_system_h.isin(['SO1','SO2A','SO2B'])].groupby('farm_system_h'):
 for flag in ['s1_a','s1_b','s1_c']:
  sub=g[g[flag].eq(1)];counts=sub.groupby('farm_id').year.transform('size');fit=sub[counts.ge(2)]
  flow.append(dict(system=s,sample=flag,eligible_rows=len(sub),regression_rows=len(fit),regression_farms=fit.farm_id.nunique(),excluded_singleton_rows=len(sub)-len(fit)))
pd.DataFrame(flow).to_csv(OUT/'sample_flow.csv',index=False)
fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
for j,(s,name) in enumerate([('SO1','Dairy'),('SO2A','Cattle rearing'),('SO2B','Cattle other')]):
 g=base[base.farm_system_h.eq(s)]
 for i,v in enumerate(['sr_bovine_pasture','r24_ffi_eur']):
  x=np.sort(g[v].dropna().to_numpy());axes[i,j].plot(x,np.arange(1,len(x)+1)/len(x),color=['#0072B2','#009E73','#D55E00'][j]);axes[i,j].set_title(name);axes[i,j].set_xlabel(metrics[v]);axes[i,j].set_ylabel('Cumulative share of farm-years');axes[i,j].grid(alpha=.2)
fig.savefig(OUT/'distribution_ecdf.png',dpi=180);fig.savefig(OUT/'distribution_ecdf.pdf');plt.close(fig)
fig,axes=plt.subplots(1,3,figsize=(12,3.8),layout='constrained')
a=pd.DataFrame(annual)
for ax,v in zip(axes,['sr_bovine_pasture','r24_livestock_output_eur','r24_ffi_eur']):
 for s,name in [('SO1','Dairy'),('SO2A','Cattle rearing'),('SO2B','Cattle other')]:
  h=a[(a.system==s)&(a.variable==v)];ax.plot(h.year,h['median'],label=name,color={'SO1':'#0072B2','SO2A':'#009E73','SO2B':'#D55E00'}[s])
 ax.set_title(metrics[v]);ax.set_xlabel('Year');ax.grid(alpha=.2)
axes[0].legend(fontsize=8);fig.savefig(OUT/'annual_medians.png',dpi=180);fig.savefig(OUT/'annual_medians.pdf');plt.close(fig)
keep=['farm_id','year','farm_system_h','econ_ln_output','econ_ln_cost','econ_ln_sr','econ_ln_sr2','econ_ln_pasture','econ_asinh_other','s1_lna','s1_cap','s1_feed','s1_fert','s1_a','s1_b','s1_c','soil_group3']
target=ROOT/'data/processed/nfs_stage1_review.dta';d[keep].to_stata(target,write_index=False,version=118)
assert digest(src)==before
(OUT/'preparation_audit.json').write_text(json.dumps({'source_sha256':before,'source_unchanged':True,'rows_retained':len(d),'trimming':'None. Negative FFI retained; log AWU requires positive input; missing controls not filled.','scope':'Distributions and first-stage regressions only; no alternative, behavioural or policy outputs replaced.'},indent=2))
print(pd.DataFrame(flow).to_string(index=False))
