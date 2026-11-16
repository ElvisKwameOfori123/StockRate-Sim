"""Step 4 checks: reproduce Stata clogit, validate out of sample, report in EUR.

The Python conditional logit must match Stata's coefficients and log-likelihood.
Validation uses held-out farms (5 farm folds) and a 2022-2024 backcast from a
2015-2021 fit. Predictions use the sampled alternatives as a discrete
approximation to the continuous herd-change density.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, write_json

CFG=json.loads((ROOT/'config/behaviour_v1.json').read_text())
PRIVATE=ROOT/'data/processed/behaviour_v1'
OUT=ROOT/'outputs/behaviour_v1'
SYSTEMS={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other'}
CORE=['inc','kdn2','kup2','hdn','hup']
MODELS={'A_hurdle':(CORE,'year'),'B_hurdle_trend':(CORE,'trend'),
        'A_no_hurdle':(['inc','kdn2','kup2'],'year'),'A_frictions_only':(['kdn2','kup2','hdn','hup'],'year')}
CONTRACT=np.log(1-CFG['hurdle_threshold'])


class CL:
    """Conditional logit on a balanced case x alternative layout."""
    def __init__(self,d,model,years=None):
        cols,timing=MODELS[model];self.cols=cols;self.timing=timing
        d=d.sort_values(['case_id','alt'])
        self.J=int(d.groupby('case_id').size().iloc[0]);assert d.groupby('case_id').size().eq(self.J).all()
        self.n=len(d)//self.J
        self.k=d.k.to_numpy().reshape(self.n,self.J)
        self.chosen=d.chosen.to_numpy().reshape(self.n,self.J).argmax(1)
        self.case=d.drop_duplicates('case_id')[['case_id','farm_id','year','lu0']].reset_index(drop=True)
        self.years=sorted(d.year.unique()) if years is None else years
        X=[d[c].to_numpy().reshape(self.n,self.J) for c in cols]
        yr=self.case.year.to_numpy()
        if timing=='year':
            for y in self.years:X.append(self.k*(yr==y)[:,None])
            self.names=cols+[f'{y}.year#c.k' for y in self.years]
        else:
            X+= [self.k,self.k*(yr-2020)[:,None]];self.names=cols+['k','c.k#c.trend']
        self.X=np.stack(X,axis=2)

    def loglik(self,b):
        v=self.X@b;lse=logsumexp(v,axis=1)
        p=np.exp(v-lse[:,None]);ll=v[np.arange(self.n),self.chosen]-lse
        g=self.X[np.arange(self.n),self.chosen]-np.einsum('nj,njp->np',p,self.X)
        return ll,g,p

    def fit(self):
        f=lambda b:tuple(-x for x in (lambda ll,g:(ll.sum(),g.sum(0)))(*self.loglik(b)[:2]))
        r=minimize(f,np.zeros(self.X.shape[2]),jac=True,method='BFGS',options=dict(gtol=1e-8,maxiter=5000))
        self.b=r.x;self.ll=-r.fun;self.ok=bool(r.success or np.abs(r.jac).max()<1e-4)
        return self

    def coef(self,name):return dict(zip(self.names,self.b)).get(name,0.)


def apply(train,test_df,model,extrapolate_years=False):
    """Probabilities on test cases using training coefficients."""
    test=CL(test_df,model,years=train.years)
    b=train.b.copy()
    if train.timing=='year':
        base=len(train.cols);year_b=dict(zip(train.years,b[base:]))
        unseen=[y for y in sorted(test_df.year.unique()) if y not in year_b]
        if unseen:
            assert extrapolate_years
            mean=np.mean(list(year_b.values()))
            test=CL(test_df,model,years=sorted(test_df.year.unique()))
            b=np.r_[b[:base],[year_b.get(y,mean) for y in test.years]]
    return test,test.loglik(b)


def pieces(test,ll,p,train_freq):
    kc=test.k[np.arange(test.n),test.chosen]
    return dict(k=test.k,kc=kc,lu0=test.case.lu0.to_numpy(),ll=ll,p=p,freq=np.full(test.n,train_freq))


def metrics(parts,system,model,exercise):
    c={key:np.concatenate([x[key] for x in parts]) for key in parts[0]}
    k,kc,lu0,p=c['k'],c['kc'],c['lu0'],c['p']
    lu_pred=lu0*(p*np.exp(k)).sum(1);lu_obs=lu0*np.exp(kc)
    contract_p=(p*(k<CONTRACT)).sum(1);contract_obs=kc<CONTRACT
    return dict(farm_system_h=system,model=model,exercise=exercise,cases=len(kc),
        mean_loglik=float(c['ll'].mean()),uniform_loglik=float(-np.log(k.shape[1])),
        rmse_lu=float(np.sqrt(np.mean((lu_pred-lu_obs)**2))),
        rmse_lu_unchanged=float(np.sqrt(np.mean((lu0-lu_obs)**2))),
        brier_contract=float(np.mean((contract_p-contract_obs)**2)),
        brier_contract_training_frequency=float(np.mean((c['freq']-contract_obs)**2)),
        predicted_contract_share=float(contract_p.mean()),observed_contract_share=float(contract_obs.mean()),
        predicted_within_5pct=float((p*(np.abs(k)<=CFG['hurdle_threshold'])).sum(1).mean()),
        observed_within_5pct=float(np.mean(np.abs(kc)<=CFG['hurdle_threshold'])))


def contract_freq(m):return float(np.mean(m.k[np.arange(m.n),m.chosen]<CONTRACT))


def main():
    d=pd.read_csv(PRIVATE/'bh_main_J20.csv')
    main=d.loc[d.sample_main.eq(1)]
    stata=pd.read_csv(OUT/'stata_clogit_coefficients.csv')
    rep=[];val=[];summary=[]
    rng=np.random.default_rng(CFG['validation']['seed'])
    for system in SYSTEMS:
        ds=main.loc[main.farm_system_h.eq(system)]
        fits={}
        for model in MODELS:
            m=CL(ds,model).fit();fits[model]=m
            s=stata.loc[(stata.farm_system_h==system)&(stata.model==model)&(stata.variant=='main_J20')&(stata['sample']=='main')]
            sb=dict(zip(s.term.str.replace(r'^chosen:','',regex=True).str.replace(r'^(\d+)b\.',r'\1.',regex=True),s.b))
            common=[n for n in m.names if n in sb]
            assert len(common)==len(m.names),(system,model,set(m.names)-set(sb))
            rep.append(dict(farm_system_h=system,model=model,python_ll=m.ll,stata_ll=float(s.ll.iloc[0]),
                max_abs_coef_diff=float(max(abs(m.coef(n)-sb[n]) for n in common)),converged=m.ok))
        # Held-out farms: each farm's cases are predicted by a fit that never saw that farm.
        farms=ds.farm_id.unique();fold=dict(zip(rng.permutation(farms),np.arange(len(farms))%CFG['validation']['folds']))
        f=ds.farm_id.map(fold)
        for model in MODELS:
            parts=[]
            for k in range(CFG['validation']['folds']):
                tr=CL(ds.loc[f.ne(k)],model).fit()
                te,(ll,_,p)=apply(tr,ds.loc[f.eq(k)],model)
                parts.append(pieces(te,ll,p,contract_freq(tr)))
            val.append(metrics(parts,system,model,'held_out_farms'))
        # Backcast: fit 2015-2021, predict 2022-2024.
        last=CFG['validation']['backcast_train_last_year']
        for model in MODELS:
            tr=CL(ds.loc[ds.year.le(last)],model).fit()
            te,(ll,_,p)=apply(tr,ds.loc[ds.year.gt(last)],model,extrapolate_years=True)
            val.append(metrics([pieces(te,ll,p,contract_freq(tr))],system,model,'backcast_2022_2024'))
        # Interpretable quantities from the full main fit.
        for model in ['A_hurdle','B_hurdle_trend']:
            m=fits[model];beta=m.coef('inc')
            tax=CFG['reporting_tax_eur_per_lu']
            v0=m.X@m.b;p0=np.exp(v0-logsumexp(v0,axis=1)[:,None])
            v1=v0-beta*tax*np.exp(m.k)/100;p1=np.exp(v1-logsumexp(v1,axis=1)[:,None])
            lu=m.case.lu0.to_numpy()
            herd0=(lu*(p0*np.exp(m.k)).sum(1)).sum();herd1=(lu*(p1*np.exp(m.k)).sum(1)).sum()
            row=dict(farm_system_h=system,model=model,cases=m.n,income_coef_per_eur100_per_lu=beta,
                contraction_k2=m.coef('kdn2'),expansion_k2=m.coef('kup2'),hurdle_contract=m.coef('hdn'),hurdle_expand=m.coef('hup'),
                one_year_herd_response_pct_to_eur100_per_lu=float((herd1/herd0-1)*100))
            for label,kk,h in [('cut_10pct',np.log(.9),'hdn'),('expand_10pct',np.log(1.1),'hup')]:
                friction=(m.coef('kdn2') if kk<0 else m.coef('kup2'))*kk**2+m.coef(h)
                row[f'money_equivalent_friction_{label}_eur_per_lu']=float(-friction/beta*100) if beta>0 else np.nan
            summary.append(row)
    pd.DataFrame(rep).to_csv(OUT/'python_stata_reproduction.csv',index=False)
    pd.DataFrame(val).to_csv(OUT/'validation.csv',index=False)
    pd.DataFrame(summary).to_csv(OUT/'interpretable_summary.csv',index=False)
    r=pd.DataFrame(rep)
    write_json(OUT/'validation_audit.json',dict(max_coef_diff=float(r.max_abs_coef_diff.max()),
        max_ll_diff=float((r.python_ll-r.stata_ll).abs().max()),all_converged=bool(r.converged.all())))
    print(r.to_string(index=False))


if __name__=='__main__':main()
