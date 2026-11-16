"""Step 5: BAU first, then LU tax, LU cap-and-trade, methane-based comparisons and HalfD.

Behaviour is the main model set in config/policy_v2.json (behaviour_spec).

Every scenario is compared with the same-year BAU of the same behavioural
setting. Cattle rearing runs under low/central/high income scenarios. Farm
results stay private; aggregate tables go to outputs/policy_v2/.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, sha256, write_json
from policy_engine import CFG, SYSTEMS, Engine, load_behaviour, load_economics, prepare_base

OUT=ROOT/'outputs/policy_v2';PRIVATE=ROOT/'data/processed/policy_v2'
NAMES={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other','ALL':'All'}


def base_population():
    sim=ROOT/'data/processed/choice_set_v1/simulation_2024_alternatives.csv'
    return prepare_base(pd.read_csv(sim).drop_duplicates('case_id').sort_values('case_id').reset_index(drop=True)),sha256(sim)


def trend_growth():
    d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_main_J20.csv')
    c=d.loc[d.sample_main.eq(1)&d.chosen.eq(1)]
    return c.groupby('farm_system_h').k.mean().to_dict()


def incidence(farms,bau_farms,tag):
    """2030 farm-income components per farm, aggregated by system as ratios of totals."""
    f=farms.merge(bau_farms[['farm_id','preinstrument_ffi','lu']].rename(columns={'preinstrument_ffi':'bau_ffi','lu':'bau_lu'}),on='farm_id')
    rows=[]
    for s in [*SYSTEMS,'ALL']:
        g=f if s=='ALL' else f.loc[f.farm_system_h.eq(s)]
        w=g.weight;W=w.sum();tot=lambda a:float(w@a)
        bau=tot(g.bau_ffi)
        row=dict(**tag,farm_system_h=s,system=NAMES[s],represented_farms=W,
            bau_ffi_per_farm=bau/W,destocking_loss_per_farm=tot(g.bau_ffi-g.preinstrument_ffi)/W,
            payment_per_farm=tot(g.payment)/W,allocation_value_per_farm=tot(g.P4_grandfathered-g.P1_retained)/W,
            herd_change_vs_bau_pct=(tot(g.lu)/tot(g.bau_lu)-1)*100)
        for p in ['P1_retained','P2_recycled','P4_grandfathered']:
            row[f'{p}_change_per_farm']=tot(g[p]-g.bau_ffi)/W
            row[f'{p}_change_pct_of_bau_ffi']=tot(g[p]-g.bau_ffi)/bau*100
        rows.append(row)
    return rows


def main():
    OUT.mkdir(parents=True,exist_ok=True);PRIVATE.mkdir(parents=True,exist_ok=True)
    base,base_hash=base_population();econ=load_economics()
    paths=[];inc=[];checks={};farm_files=[]
    for rearing in CFG['rearing_income_scenarios']:
        e=Engine(base,load_behaviour(rearing),econ)
        bau=e.calibrate_bau({s:0. for s in SYSTEMS})
        for halfD in [False,True]:
            tag0=dict(rearing=rearing,halfD=halfD,bau='flat')
            # HalfD gets its own flat BAU: it eases policy-induced destocking, not spontaneous destocking.
            bau_used=bau if not halfD else e.calibrate_bau({s:0. for s in SYSTEMS},halfD=True)
            b,bf=e.run(bau_used,'BAU',halfD=halfD)
            if not halfD:no_halfD_bau_farms=bf
            ref_farms=bf
            paths.append(b.assign(**tag0,instrument='none',level=0.))
            runs=[('LU_tax',dict(basis='LU',price=p),p) for p in CFG['lu_tax_eur_per_lu']]
            runs+=[('CH4_charge',dict(basis='CH4',price=p),p) for p in CFG['methane_charge_eur_per_tco2e']]
            runs+=[('LU_cap',dict(basis='LU',cap=c),c) for c in CFG['cap_reductions_2030_vs_2024']]
            runs+=[('CH4_cap',dict(basis='CH4',cap=c),c) for c in CFG['cap_reductions_2030_vs_2024']]
            for instrument,kw,level in runs:
                r,f=e.run(bau_used,f'{instrument}_{level}',halfD=halfD,**kw)
                tag=dict(**tag0,instrument=instrument,level=level)
                paths.append(r.assign(**tag));inc+=incidence(f,ref_farms,tag)
                farm_files.append(f.assign(**tag))
                if rearing=='central' and not halfD and instrument.endswith('cap') and level==.10:
                    m,_=e.run(bau,'matched',basis=kw['basis'],price_path=dict(zip(r.year,r.price)))
                    checks[f'matched_tax_equals_{instrument}_10pct_max_rel_diff']=float((abs(m.quantity-r.quantity)/r.quantity).max())
                    checks[f'{instrument}_10pct_allocation_equals_target']=float(abs(r.allocation-r.target).max())
                    checks[f'{instrument}_10pct_cleared_rel_gap']=float((abs(r.quantity-r.target)/r.target).max())
            if rearing=='central' and not halfD:
                checks['flat_bau_max_rel_drift']=float(max(abs(b[f'lu_{s}']/b[f'lu_{s}'].iloc[0]-1).max() for s in SYSTEMS))
                z,_=e.run(bau,'zero',price=0.)
                checks['zero_tax_equals_bau_max_abs_lu']=float(abs(z.lu-b.lu).max())
                f=farm_files[-1]
                checks['recycling_identity_max_abs']=float(abs(f.weight@(f.P2_recycled-f.P1_retained)-f.weight@f.payment))
        if rearing=='central':
            # HalfD sensitivity without recalibration: easing frictions also releases the BAU year terms.
            for instrument,kw,level in [('none',{},0.),('CH4_cap',dict(basis='CH4',cap=.10),.10)]:
                r,f=e.run(bau,f'{instrument}_{level}',halfD=True,**kw)
                tag=dict(rearing=rearing,halfD=True,bau='flat_halfD_release',instrument=instrument,level=level)
                paths.append(r.assign(**tag));inc+=incidence(f,no_halfD_bau_farms,tag)
            # Common methane target: the LU cap that cuts 2030 methane as much as the 10% methane cap.
            ch4_cap=[p for p in paths if p.scenario.iloc[0]=='CH4_cap_0.1' and p.rearing.iloc[0]=='central' and not p.halfD.iloc[0] and p.bau.iloc[0]=='flat'][0]
            goal=float(ch4_cap.ch4_t.iloc[-1])
            from scipy.optimize import brentq
            d=brentq(lambda c:float(e.run(bau,'probe',basis='LU',cap=c)[0].ch4_t.iloc[-1])-goal,.05,.30,xtol=1e-7)
            r,f=e.run(bau,f'LU_cap_same_CH4_{d:.4f}',basis='LU',cap=d)
            tag=dict(rearing=rearing,halfD=False,bau='flat',instrument='LU_cap_same_CH4',level=d)
            paths.append(r.assign(**tag));inc+=incidence(f,no_halfD_bau_farms,tag)
            checks['common_methane_target_lu_cap_reduction']=d
            checks['common_methane_target_ch4_gap_t']=float(r.ch4_t.iloc[-1]-goal)
            # BAU sensitivity: historical-trend reference for two headline instruments.
            tb=e.calibrate_bau(trend_growth())
            tr,tf=e.run(tb,'BAU_trend');paths.append(tr.assign(rearing=rearing,halfD=False,bau='historical_trend',instrument='none',level=0.))
            for instrument,kw,level in [('LU_tax',dict(basis='LU',price=100),100),('CH4_cap',dict(basis='CH4',cap=.10),.10)]:
                r,f=e.run(tb,f'{instrument}_{level}',**kw)
                tag=dict(rearing=rearing,halfD=False,bau='historical_trend',instrument=instrument,level=level)
                paths.append(r.assign(**tag));inc+=incidence(f,tf,tag)
            # Grid check on the headline methane cap.
            fine=Engine(base,load_behaviour(rearing),econ,nodes=2*CFG['grid_nodes'])
            r2,_=fine.run(fine.calibrate_bau({s:0. for s in SYSTEMS}),'fine',basis='CH4',cap=.10)
            r1=[p for p in paths if p.scenario.iloc[0]=='CH4_cap_0.1' and p.rearing.iloc[0]=='central' and not p.halfD.iloc[0] and p.bau.iloc[0]=='flat'][0]
            checks['grid_doubling_CH4_cap_10pct_max_rel_price_diff']=float((abs(r2.price.to_numpy()-r1.price.to_numpy())/r1.price.to_numpy().clip(1)).max())
    P=pd.concat(paths,ignore_index=True)
    P.to_csv(OUT/'policy_paths.csv',index=False)
    pd.DataFrame(inc).to_csv(OUT/'incidence_2030.csv',index=False)
    pd.concat(farm_files,ignore_index=True).to_csv(PRIVATE/'farm_results_2030_PRIVATE.csv',index=False)
    write_json(OUT/'engine_checks.json',dict(base_sha256=base_hash,farms=len(base),
        represented_farms=float(base.survey_weight.sum()),**checks))
    print(json.dumps(checks,indent=1))


if __name__=='__main__':main()
