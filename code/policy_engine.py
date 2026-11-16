"""Step 5 policy engine: Step 3 economics + Step 4 conditional-logit behaviour.

Each year every 2024 farm chooses a herd change k = ln(LU/LU_current) on its
fixed 2024 pasture. Utility follows the selected Step 4 model:
  beta * dFFI per current LU (EUR 100) - charge per current LU (EUR 100)
  + contraction/expansion k^2 frictions + hurdles beyond +/-5% + delta_t * k.
The choice density over k is integrated on a dense equal-width grid. The state
advances by the expected herd (expected-state recursion). Economics use the
selected Stage 1 CRE equations anchored on 2024 accounts. Real 2024 euros.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.optimize import brentq
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT

CFG=json.loads((ROOT/'config/policy_v2.json').read_text())
SYSTEMS=['SO1','SO2A','SO2B']
HURDLE=json.loads((ROOT/'config/behaviour_v1.json').read_text())['hurdle_threshold']


TERMS=['inc','kdn2','kup2','hdn','hup','dhrs','kdn2_cap','kup2_cap']


def load_behaviour(rearing='central',spec=None):
    """Main = adopted leisure/capital extension; income_only = Step 4 model A."""
    spec=spec or CFG.get('behaviour_spec','income_only')
    if spec=='extension':
        adopted=json.loads((ROOT/'outputs/behaviour_v1/extension_decision.json').read_text())['adopted']
        s=pd.read_csv(ROOT/'outputs/behaviour_v1/extension_clogit_coefficients.csv')
        s=s.loc[[m==adopted[x] for x,m in zip(s.farm_system_h,s.model)]]
    else:
        s=pd.read_csv(ROOT/'outputs/behaviour_v1/stata_clogit_coefficients.csv')
        s=s.loc[(s.model=='A_hurdle')&(s.variant=='main_J20')&(s['sample']=='main')]
    out={}
    for system,g in s.groupby('farm_system_h'):
        b=dict(zip(g.term.str.replace('chosen:',''),g.b))
        out[system]={k:b.get(k,0.) for k in TERMS}
    out['SO2A']['inc']=CFG['rearing_income_scenarios'][rearing]
    return out


def prepare_base(base):
    """Add 2024 hours, the hours elasticity and the capital index used by the extension."""
    src=pd.read_stata(ROOT/'data/processed/nfs_economic_inputs_v0_7.dta',
        columns=['farm_id','year','work_hours','cap_bld_eur','cap_mach_eur'],convert_categoricals=False)
    b=base.merge(src.loc[src.year.eq(2024)].drop(columns='year'),on='farm_id',how='left',validate='one_to_one')
    theta=pd.read_csv(ROOT/'outputs/behaviour_v1/hours_equation.csv').set_index('farm_system_h').theta
    ref=pd.read_csv(ROOT/'outputs/behaviour_v1/capital_index_reference.csv').set_index('farm_system_h')
    b['theta']=b.farm_system_h.map(theta)
    # Missing 2024 hours: system median hours per LU times the farm's LU (flagged).
    per_lu=(b.work_hours/b.lu0).groupby(b.farm_system_h).transform('median')
    b['hours_imputed']=(~b.work_hours.gt(0)).astype(int)
    b['hours0']=b.work_hours.where(b.work_hours.gt(0),per_lu*b.lu0)
    x=np.log1p((b.cap_bld_eur+b.cap_mach_eur)/b.lu0/1000)
    b['capz']=((x-b.farm_system_h.map(ref['mean']))/b.farm_system_h.map(ref['sd'])).fillna(0)
    return b


def load_economics():
    m=json.loads((ROOT/'outputs/stage1_review/CRE_principal/economic_models_CRE_selected.json').read_text())
    out={}
    for x in m:
        b=dict(zip(x['regressors'],x['coefficients']))
        out[(x['farm_system_h'],x['target'])]=(b['econ_ln_sr'],b.get('econ_ln_sr2',0.))
    return out


class Engine:
    def __init__(self,base,behaviour,economics,nodes=None):
        self.base=base.reset_index(drop=True)
        self.n=len(base);self.N=nodes or CFG['grid_nodes']
        self.sys=base.farm_system_h.to_numpy()
        self.w=base.survey_weight.to_numpy(float)
        self.l24=base.lu0.to_numpy(float);self.area=base.area0.to_numpy(float)
        self.x24=np.log(self.l24/self.area)
        self.o24=base.output0.to_numpy(float);self.c24=base.cost0.to_numpy(float);self.f24=base.ffi0.to_numpy(float)
        self.ch4_lu=base.ch4_natmix_kg_per_lu0.to_numpy(float)
        self.tco2e_lu=self.ch4_lu*CFG['gwp100_ch4']/1000
        par=lambda key:np.array([behaviour[s][key] for s in self.sys])
        self.beta,self.gdn,self.gup,self.hdn,self.hup=(par(k) for k in ['inc','kdn2','kup2','hdn','hup'])
        # Optional leisure/capital extension (zero coefficients reproduce the main model).
        opt=lambda key:np.array([behaviour[s].get(key,0.) for s in self.sys])
        self.bhrs=opt('dhrs')
        capz=base['capz'].to_numpy(float) if 'capz' in base else np.zeros(self.n)
        self.gdn=self.gdn+opt('kdn2_cap')*capz;self.gup=self.gup+opt('kup2_cap')*capz
        self.h24=base['hours0'].to_numpy(float) if 'hours0' in base else np.zeros(self.n)
        self.theta=base['theta'].to_numpy(float) if 'theta' in base else np.zeros(self.n)
        e=lambda t,i:np.array([economics[(x,t)][i] for x in self.sys])
        self.bo1,self.bo2,self.bc1,self.bc2=e('output',0),e('output',1),e('cost',0),e('cost',1)
        assert np.isfinite(np.c_[self.l24,self.area,self.o24,self.c24,self.f24,self.ch4_lu,self.w]).all()

    def ffi(self,lu):
        """Pre-instrument FFI at herd lu (2024 anchors, Stage 1 CRE responses)."""
        two=lu.ndim==2;L=lu if two else lu[:,None]
        c=lambda a:a[:,None]
        x=np.log(L/c(self.area));x0=c(self.x24)
        out=c(self.o24)*np.exp(c(self.bo1)*(x-x0)+c(self.bo2)*(x**2-x0**2))
        cost=c(self.c24)*np.exp(c(self.bc1)*(x-x0)+c(self.bc2)*(x**2-x0**2))
        f=c(self.f24)+(out-c(self.o24))-(cost-c(self.c24))
        return (f,out,cost) if two else (f[:,0],out[:,0],cost[:,0])

    def step(self,current,delta,price=0.,basis='LU',lam=1.):
        lo=np.maximum(np.log(CFG['annual_ratio_bounds'][0]),np.log(CFG['absolute_ratio_bounds'][0]*self.l24/current))
        hi=np.minimum(np.log(CFG['annual_ratio_bounds'][1]),np.log(CFG['absolute_ratio_bounds'][1]*self.l24/current))
        lo=np.minimum(lo,0);hi=np.maximum(hi,0)
        u=(np.arange(self.N)+.5)/self.N
        k=lo[:,None]+(hi-lo)[:,None]*u[None,:]
        lu=current[:,None]*np.exp(k)
        f,out,cost=self.ffi(lu);f0=self.ffi(current)[0]
        q=lu*(1. if basis=='LU' else self.tco2e_lu[:,None])
        inc=(f-f0[:,None])/current[:,None]/100
        charge=price*q/current[:,None]/100
        hours=self.h24*(current/self.l24)**self.theta
        dhrs=hours[:,None]*np.expm1(self.theta[:,None]*k)/current[:,None]/100
        dd=np.array([delta[s] for s in self.sys])
        v=self.beta[:,None]*(inc-charge)+self.bhrs[:,None]*dhrs+lam*self.gdn[:,None]*np.where(k<0,k**2,0)+self.gup[:,None]*np.where(k>0,k**2,0) \
            +lam*self.hdn[:,None]*(k<np.log(1-HURDLE))+self.hup[:,None]*(k>np.log1p(HURDLE))+dd[:,None]*k
        p=np.exp(v-logsumexp(v,axis=1)[:,None])
        E=lambda a:(p*a).sum(1)
        return dict(lu=E(lu),ffi=E(f),output=E(out),cost=E(cost),quantity=E(q),
            within_5pct=E(np.abs(k)<=HURDLE),contract=E(k<np.log(1-HURDLE)),prob=p,lu_grid=lu)

    def lam(self,year,halfD):
        return 1-.5*(year-CFG['baseline_year'])/(CFG['years'][-1]-CFG['baseline_year']) if halfD else 1.

    def calibrate_bau(self,growth,halfD=False):
        """Year terms so each system's weighted no-policy herd grows at the target rate."""
        current=self.l24.copy();path={}
        for year in CFG['years']:
            delta={s:0. for s in SYSTEMS};lam=self.lam(year,halfD)
            for s in SYSTEMS:
                take=self.sys==s
                target=self.w[take]@current[take]*np.exp(growth[s])
                def gap(v):
                    d=dict(delta);d[s]=v
                    return self.w[take]@self.step(current,d,lam=lam)['lu'][take]-target
                a=-5.
                while gap(a)>0:a*=2
                b=5.
                while gap(b)<0:b*=2
                delta[s]=brentq(gap,a,b,xtol=1e-12)
            path[year]=delta;current=self.step(current,delta,lam=lam)['lu']
        return path

    def run(self,bau,name,basis='LU',price=0.,cap=None,halfD=False,price_path=None):
        current=self.l24.copy();q24=self.l24*(1. if basis=='LU' else self.tco2e_lu);Q24=float(self.w@q24)
        rows=[];farms=None
        for year in CFG['years']:
            lam=self.lam(year,halfD);status='fixed_price';target=np.nan
            p=price if price_path is None else price_path[year]
            if cap is not None:
                target=Q24*(1-cap*(year-CFG['baseline_year'])/(CFG['years'][-1]-CFG['baseline_year']))
                qq=lambda t:self.w@self.step(current,bau[year],t,basis,lam)['quantity']-target
                if qq(0.)<=0:p=0.;status='slack'
                else:
                    hi=10.
                    while qq(hi)>0 and hi<CFG['cap_max_price']:hi*=2
                    if qq(hi)>0:raise ValueError(f'{name}: cap infeasible below price ceiling in {year}')
                    p=brentq(qq,0,hi,xtol=1e-9,rtol=1e-13);status='binding'
            r=self.step(current,bau[year],p,basis,lam)
            pay=p*r['quantity'];revenue=float(self.w@pay)
            alloc=np.zeros(self.n) if cap is None else target*q24/Q24
            out=dict(P1_retained=r['ffi']-pay,P2_recycled=r['ffi']-pay+revenue/self.w.sum(),P4_grandfathered=r['ffi']-pay+p*alloc)
            rows.append(dict(scenario=name,year=year,status=status,price=p,target=target,
                quantity=float(self.w@r['quantity']),lu=float(self.w@r['lu']),ch4_t=float(self.w@(r['lu']*self.ch4_lu))/1000,
                revenue=revenue,allocation=float(self.w@alloc),
                **{f'lu_{s}':float(self.w[self.sys==s]@r['lu'][self.sys==s]) for s in SYSTEMS},
                **{f'ch4_t_{s}':float(self.w[self.sys==s]@(r['lu']*self.ch4_lu)[self.sys==s])/1000 for s in SYSTEMS}))
            if year==CFG['years'][-1]:
                farms=pd.DataFrame(dict(farm_id=self.base.farm_id,farm_system_h=self.sys,weight=self.w,lu24=self.l24,
                    lu=r['lu'],ch4_kg=r['lu']*self.ch4_lu,ffi24=self.f24,preinstrument_ffi=r['ffi'],payment=pay,
                    allocation=alloc,within_5pct=r['within_5pct'],**out))
            current=r['lu']
        return pd.DataFrame(rows),farms
