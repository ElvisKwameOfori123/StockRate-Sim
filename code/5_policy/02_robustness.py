"""Step 6 robustness for the Step 5 policy results (central cattle-rearing case).

quick: behaviour variants carried into policy, methane-composition bounds,
       expected-state vs particle recursion, frictionless least-cost benchmark.
draws: parameter uncertainty from the Step 4 cluster-robust covariance and the
       Stage 1 CRE covariances (independent equations), conditional on the
       specification. Percentile ranges are not policy confidence intervals.
Usage: python code/5_policy/02_robustness.py quick | draws [n]
"""
import importlib.util
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
from scipy.optimize import brentq
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, write_json
from policy_engine import CFG, SYSTEMS, TERMS, Engine, load_behaviour, load_economics, prepare_base

OUT=ROOT/'outputs/robustness_v1'
CORE=['inc','kdn2','kup2','hdn','hup']
FLAT={s:0. for s in SYSTEMS}


def module(name,file):
    spec=importlib.util.spec_from_file_location(name,ROOT/'code'/file)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m


def base_population():
    sim=pd.read_csv(ROOT/'data/processed/choice_set_v1/simulation_2024_alternatives.csv')
    return prepare_base(sim.drop_duplicates('case_id').sort_values('case_id').reset_index(drop=True))


def behaviour_from(model,variant,sample):
    s=pd.read_csv(ROOT/'outputs/behaviour_v1/stata_clogit_coefficients.csv')
    s=s.loc[(s.model==model)&(s.variant==variant)&(s['sample']==sample)]
    out={}
    for system,g in s.groupby('farm_system_h'):
        b=dict(zip(g.term.str.replace('chosen:',''),g.b))
        out[system]={k:b[k] for k in CORE}
    out['SO2A']['inc']=CFG['rearing_income_scenarios']['central']
    return out


def headline(e,label,bau=None):
    """2030 results for the EUR 100/LU tax and the two 10% caps."""
    bau=bau or e.calibrate_bau(FLAT)
    b,bf=e.run(bau,'BAU');rows=[]
    for instrument,kw in [('LU_tax_100',dict(basis='LU',price=100)),('LU_cap_10',dict(basis='LU',cap=.10)),('CH4_cap_10',dict(basis='CH4',cap=.10))]:
        r,f=e.run(bau,instrument,**kw);w=f.weight;W=w.sum()
        row=dict(label=label,instrument=instrument,price_2030=float(r.price.iloc[-1]),
            lu_vs_bau_pct=float((r.lu.iloc[-1]/b.lu.iloc[-1]-1)*100),ch4_vs_bau_pct=float((r.ch4_t.iloc[-1]/b.ch4_t.iloc[-1]-1)*100),
            destocking_loss_per_farm=float(w@(bf.preinstrument_ffi-f.preinstrument_ffi))/W,
            retained_change_pct=float(w@(f.P1_retained-bf.preinstrument_ffi)/(w@bf.preinstrument_ffi)*100),
            grandfathered_change_pct=float(w@(f.P4_grandfathered-bf.preinstrument_ffi)/(w@bf.preinstrument_ffi)*100))
        for s in SYSTEMS:row[f'lu_vs_bau_pct_{s}']=float((r[f'lu_{s}'].iloc[-1]/b[f'lu_{s}'].iloc[-1]-1)*100)
        rows.append(row)
    return rows


def particle_check(e,R=100,seed=7):
    """Compare expected-state recursion with simulated individual farm paths."""
    bau=e.calibrate_bau(FLAT);rng=np.random.default_rng(seed);rows=[]
    for name,kw in [('BAU',{}),('CH4_cap_10',dict(basis='CH4',cap=.10))]:
        r,_=e.run(bau,name,**kw);prices=dict(zip(r.year,r.price))
        state=np.tile(e.l24,(R,1))
        for year in CFG['years']:
            for j in range(R):
                st=e.step(state[j],bau[year],prices[year],kw.get('basis','LU'))
                cdf=np.cumsum(st['prob'],axis=1);u=rng.uniform(size=e.n)[:,None]
                idx=np.minimum((cdf<u).sum(1),cdf.shape[1]-1)
                state[j]=st['lu_grid'][np.arange(e.n),idx]
            ch4=float(np.mean(state@(e.w*e.ch4_lu)))/1000
            rows.append(dict(scenario=name,year=year,expected_state_ch4_t=float(r.loc[r.year.eq(year),'ch4_t'].iloc[0]),
                particle_mean_ch4_t=ch4,particles=R))
    d=pd.DataFrame(rows);d['relative_gap_pct']=(d.particle_mean_ch4_t/d.expected_state_ch4_t-1)*100
    return d


def least_cost(e,nodes=400):
    """Frictionless destocking-only benchmark: each farm maximises FFI - p*CH4 over r in [0.25,1]."""
    r=np.linspace(CFG['absolute_ratio_bounds'][0],1,nodes)
    lu=e.l24[:,None]*r[None,:];f=e.ffi(lu)[0];q=lu*e.tco2e_lu[:,None]
    q24=float(e.w@(e.l24*e.tco2e_lu))
    def at(p):
        j=np.argmax(f-p*q,axis=1);i=np.arange(e.n)
        return float(e.w@q[i,j]),float(e.w@(e.f24-f[i,j]))/e.w.sum(),j
    curve=[]
    for p in [0,10,25,50,75,100,150,200,300,400,500,750,1000]:
        Q,loss,_=at(p);curve.append(dict(price_eur_per_tco2e=p,ch4_cut_pct=(1-Q/q24)*100,ffi_loss_per_farm=loss))
    p10=brentq(lambda p:at(p)[0]-.9*q24,0,1e5,xtol=1e-6)
    # Marginal margin per LU at the 2024 herd (numerical derivative of FFI).
    h=1e-4;m=(e.ffi(e.l24*(1+h))[0]-e.ffi(e.l24*(1-h))[0])/(2*h*e.l24)
    share=[dict(farm_system_h=s,marginal_margin_per_lu_median=float(np.median(m[e.sys==s])),
        share_margin_below_eur100_per_lu=float(e.w[e.sys==s]@(m[e.sys==s]<100)/e.w[e.sys==s].sum()),
        marginal_margin_per_tco2e_median=float(np.median((m/e.tco2e_lu)[e.sys==s]))) for s in SYSTEMS]
    _,loss10,_=at(p10)
    return pd.DataFrame(curve),dict(price_for_10pct_cut=p10,ffi_loss_per_farm_10pct=loss10),pd.DataFrame(share)


def quick():
    OUT.mkdir(parents=True,exist_ok=True)
    base=base_population();econ=load_economics();rows=[]
    main=headline(Engine(base,load_behaviour(),econ),'main: leisure/capital model');rows+=main
    variants=[('income-only (A, J20, 2015-24)',('A_hurdle','main_J20','main')),('10 alternatives',('A_hurdle','J10','main')),
              ('40 alternatives',('A_hurdle','J40','main')),('narrow range 0.75-1.25',('A_hurdle','narrow_J20','main')),
              ('in-support alternatives',('A_hurdle_insupport','main_J20','main')),('trend instead of year terms',('B_hurdle_trend','main_J20','main')),
              ('estimated 2001-2014',('A_hurdle','main_J20','hist')),('estimated 2001-2024',('A_hurdle','main_J20','all'))]
    for label,spec in variants:
        rows+=headline(Engine(base,behaviour_from(*spec),econ),label);print('variant',label,flush=True)
    for comp in ['lo','hi']:
        b=base.copy();b['ch4_natmix_kg_per_lu0']=b[f'ch4_{comp}_kg_per_lu0']
        rows+=headline(Engine(b,load_behaviour(),econ),f'methane composition {comp}');print('composition',comp,flush=True)
    pd.DataFrame(rows).to_csv(OUT/'policy_variants_2030.csv',index=False)
    totals=pd.DataFrame([dict(composition=c,covered_ch4_t_2024=float(base.survey_weight@(base[f'ch4_{c}_kg_per_lu0']*base.lu0))/1000) for c in ['natmix','lo','hi']])
    totals.to_csv(OUT/'methane_composition_totals_2024.csv',index=False)
    e=Engine(base,load_behaviour(),econ)
    p=particle_check(e);p.to_csv(OUT/'particle_check.csv',index=False);print('particles done',flush=True)
    curve,point,share=least_cost(e)
    curve.to_csv(OUT/'least_cost_curve.csv',index=False);share.to_csv(OUT/'marginal_margin_2024.csv',index=False)
    write_json(OUT/'quick_audit.json',dict(least_cost_10pct=point,max_particle_gap_pct=float(p.relative_gap_pct.abs().max()),
        note='Least-cost benchmark is frictionless and destocking-only; it bounds the farm-income cost of a 10% methane cut from below.'))


def cluster_covariance(system):
    """Farm-clustered sandwich covariance of the main model, same scaling as Stata clogit vce(cluster)."""
    v=module('validation','4_behaviour/06_main_model_selection.py').v
    if CFG.get('behaviour_spec')=='extension':
        model=json.loads((ROOT/'outputs/behaviour_v1/extension_decision.json').read_text())['adopted'][system]
        d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_extension.csv')
    else:
        model='A_hurdle';d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_main_J20.csv');d=d.loc[d.sample_main.eq(1)]
    d=d.loc[d.farm_system_h.eq(system)]
    m=v.CL(d,model).fit();ll,g,p=m.loglik(m.b)
    Xm=np.einsum('nj,njp->np',p,m.X);H=np.einsum('nj,njp,njq->pq',p,m.X,m.X)-Xm.T@Xm
    S=pd.DataFrame(g).groupby(m.case.farm_id.to_numpy()).sum().to_numpy();G=len(S)
    Hi=np.linalg.inv(H);V=Hi@(S.T@S)@Hi*G/(G-1)
    return dict(zip(m.names,m.b)),pd.DataFrame(V,index=m.names,columns=m.names)


def draws(n=100,seed=20261031):
    OUT.mkdir(parents=True,exist_ok=True)
    base=base_population();econ0=load_economics();beh0=load_behaviour();rng=np.random.default_rng(seed)
    covs={};check=[]
    for s in SYSTEMS:
        b,V=cluster_covariance(s);terms=[k for k in TERMS if k in b]
        covs[s]=(terms,np.array([b[k] for k in terms]),V.loc[terms,terms].to_numpy())
        check+= [dict(farm_system_h=s,term=k,python_se=float(np.sqrt(V.loc[k,k]))) for k in terms]
    pd.DataFrame(check).to_csv(OUT/'cluster_se_reproduction.csv',index=False)
    c=pd.read_csv(ROOT/'outputs/stage1_review/CRE_FE_native_covariances.csv');c=c.loc[c.estimator.eq('CRE')]
    rows=[]
    for i in range(n):
        beh={}
        for s in SYSTEMS:
            terms,mu,V=covs[s];x=rng.multivariate_normal(mu,V)
            beh[s]={**{k:0. for k in TERMS},**dict(zip(terms,x))}
            for k in ['kdn2','kup2','hdn','hup']:beh[s][k]=min(beh[s][k],0.)
            beh[s]['inc']=max(beh[s]['inc'],0.)
        beh['SO2A']['inc']=beh0['SO2A']['inc']
        econ={}
        for (s,t),(b1,b2) in econ0.items():
            cc=c.loc[(c.system==s)&(c.target==t)]
            names=['econ_ln_sr']+(['econ_ln_sr2'] if b2 else [])
            V=np.array([[float(cc.loc[(cc.parameter1==a)&(cc.parameter2==b),'covariance'].iloc[0]) for b in names] for a in names])
            x=rng.multivariate_normal([b1]+([b2] if b2 else []),V);econ[(s,t)]=(x[0],x[1] if b2 else 0.)
        e=Engine(base,beh,econ,nodes=200)
        rows+=[dict(draw=i,**r) for r in headline(e,'draw')]
        print('draw',i,flush=True)
        if i%10==9:pd.DataFrame(rows).to_csv(OUT/'parameter_draws_2030.csv',index=False)
    d=pd.DataFrame(rows);d.to_csv(OUT/'parameter_draws_2030.csv',index=False)
    q=d.groupby('instrument').quantile([.05,.5,.95],numeric_only=True).drop(columns='draw')
    q.to_csv(OUT/'parameter_draws_summary.csv')


if __name__=='__main__':
    if sys.argv[1]=='quick':quick()
    else:draws(int(sys.argv[2]) if len(sys.argv)>2 else 100)
