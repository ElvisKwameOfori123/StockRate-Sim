"""Within-system distribution of farm-income changes, destocking and allowance trade under the 10% LU cap, 2030.

Reruns BAU and the 10% LU cap (central cattle-rearing scenario, flat BAU, no HalfD) with the adopted model,
checks the farm results against data/processed/policy_v2/farm_results_2030_PRIVATE.csv and the aggregate
incidence table, and writes weighted aggregates only (S_T9, S_T10) to outputs/tables_v2/.

Definitions (survey weights throughout; quantiles are weighted and linearly interpolated):
- FFI change = FFI under the allocation rule minus the farm's own same-year BAU FFI (EUR per farm).
- Percentage change uses BAU FFI as denominator and is computed only for farms with BAU FFI > 0;
  the share of farms with BAU FFI <= 0 is reported, not dropped silently from the EUR statistics.
- Net allowance position under grandfathering = 2030 allocation minus 2030 herd (LU); > 0 net seller.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT
from policy_engine import SYSTEMS, Engine, load_behaviour, load_economics, prepare_base

OUT=ROOT/'outputs/tables_v2'
NAME={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other','ALL':'All farms'}
RULES=[('P1_retained','Revenue retained'),('P2_recycled','Equal per-farm recycling'),('P4_grandfathered','Grandfathered allowances')]


def wq(x,w,q):
    o=np.argsort(x);x,w=np.asarray(x)[o],np.asarray(w)[o];c=(np.cumsum(w)-.5*w)/w.sum()
    return float(np.interp(q,c,x))


def simulate():
    sim=ROOT/'data/processed/choice_set_v1/simulation_2024_alternatives.csv'
    base=prepare_base(pd.read_csv(sim).drop_duplicates('case_id').sort_values('case_id').reset_index(drop=True))
    e=Engine(base,load_behaviour('central'),load_economics())
    bau=e.calibrate_bau({s:0. for s in SYSTEMS})
    _,bf=e.run(bau,'BAU')
    _,f=e.run(bau,'LU_cap_0.1',basis='LU',cap=.10)
    simulate.base=base
    return f.merge(bf[['farm_id','preinstrument_ffi','lu']].rename(columns={'preinstrument_ffi':'bau_ffi','lu':'bau_lu'}),on='farm_id')


def check(f):
    p=pd.read_csv(ROOT/'data/processed/policy_v2/farm_results_2030_PRIVATE.csv')
    p=p[(p.instrument=='LU_cap')&(p.level==.1)&(p.rearing=='central')&(~p.halfD)&(p.bau=='flat')].set_index('farm_id')
    g=f.set_index('farm_id').loc[p.index]
    for c in ['lu','payment','allocation','P1_retained','P2_recycled','P4_grandfathered']:
        assert np.allclose(g[c],p[c],rtol=1e-9,atol=1e-6),c
    I=pd.read_csv(ROOT/'outputs/policy_v2/incidence_2030.csv')
    I=I[(I.instrument=='LU_cap')&(I.level==.1)&(I.rearing=='central')&(~I.halfD)&(I.bau=='flat')].set_index('farm_system_h')
    for s in [*SYSTEMS,'ALL']:
        h=f if s=='ALL' else f[f.farm_system_h==s];w=h.weight
        for r,_ in RULES:
            pct=(w@(h[r]-h.bau_ffi))/(w@h.bau_ffi)*100
            assert abs(pct-I.loc[s,f'{r}_change_pct_of_bau_ffi'])<1e-6,(s,r)
    return len(p)


def tables(f):
    inc=[];dst=[]
    for s in [*SYSTEMS,'ALL']:
        h=f if s=='ALL' else f[f.farm_system_h==s];w=h.weight.to_numpy();W=w.sum()
        pos=h.bau_ffi>0
        for r,lab in RULES:
            d=(h[r]-h.bau_ffi).to_numpy();pc=((h[r]-h.bau_ffi)/h.bau_ffi*100)[pos].to_numpy();wp=w[pos.to_numpy()]
            inc.append({'System':NAME[s],'Allocation':lab,'Sample farms':f'{len(h):,}','Represented farms':f'{W:,.0f}',
                'Mean change (EUR/farm)':f'{w@d/W:,.0f}','Median change (EUR/farm)':f'{wq(d,w,.5):,.0f}',
                'P10 (EUR/farm)':f'{wq(d,w,.1):,.0f}','P90 (EUR/farm)':f'{wq(d,w,.9):,.0f}',
                'Farms losing income (%)':f'{w[d<0].sum()/W*100:.0f}',
                'Median change (% of BAU FFI)':f'{wq(pc,wp,.5):.1f}','P10 (%)':f'{wq(pc,wp,.1):.1f}','P90 (%)':f'{wq(pc,wp,.9):.1f}'})
        k=(h.lu/h.bau_lu-1).to_numpy()*100;net=(h.allocation-h.lu).to_numpy()
        dst.append({'System':NAME[s],'Sample farms':f'{len(h):,}','Represented farms':f'{W:,.0f}',
            'BAU FFI ≤ 0 (% of farms)':f'{w[~pos.to_numpy()].sum()/W*100:.0f}',
            'Median herd change (%)':f'{wq(k,w,.5):.1f}','P10 herd change (%)':f'{wq(k,w,.1):.1f}','P90 herd change (%)':f'{wq(k,w,.9):.1f}',
            'Farms cutting herd > 5% (%)':f'{w[k<-5].sum()/W*100:.0f}',
            'Net allowance sellers (%)':f'{w[net>0].sum()/W*100:.0f}','Net allowance buyers (%)':f'{w[net<0].sum()/W*100:.0f}',
            'Median net position (LU/farm)':f'{wq(net,w,.5):.1f}'})
    return pd.DataFrame(inc),pd.DataFrame(dst)


def baseline(base):
    """2024 starting population by system: model aggregates next to the published NFS 2024 family farm income."""
    pub=pd.read_csv(ROOT/'outputs/figures_v2/F1_baseline_validation_source.csv').set_index('system').teagasc_nfs_2024_ffi_k
    gw=float(base.survey_weight@(base.ch4_natmix_kg_per_lu0*base.lu0));glu=float(base.survey_weight@base.lu0);rows=[]
    for s in [*SYSTEMS,'ALL']:
        h=base if s=='ALL' else base[base.farm_system_h==s];w=h.survey_weight;W=w.sum()
        ch4=w@(h.ch4_natmix_kg_per_lu0*h.lu0)
        rows.append({'System':NAME[s],'Sample farms':f'{len(h):,}','Represented farms':f'{W:,.0f}',
            'Bovine LU per farm':f'{w@h.lu0/W:.1f}','Pasture ha per farm':f'{w@h.area0/W:.1f}','LU per ha':f'{(w@h.lu0)/(w@h.area0):.2f}',
            'FFI per farm, model (EUR 000)':f'{w@h.ffi0/W/1000:.1f}','FFI per farm, NFS 2024 report (EUR 000)':f'{pub[NAME[s]]:.1f}' if NAME[s] in pub else '–',
            'Methane per LU (t CO2e)':f'{ch4/(w@h.lu0)*28/1000:.2f}','Share of covered LU (%)':f'{(w@h.lu0)/glu*100:.1f}',
            'Share of covered methane (%)':f'{ch4/gw*100:.1f}'})
    return pd.DataFrame(rows)


def write(df,name,title,note):
    df.to_csv(OUT/f'{name}.csv',index=False)
    md=[f'# {title}','','| '+' | '.join(df.columns)+' |','| '+' | '.join(['---']*len(df.columns))+' |']
    md+=['| '+' | '.join(map(str,r))+' |' for r in df.itertuples(index=False)]
    (OUT/f'{name}.md').write_text('\n'.join(md+['',note])+'\n',encoding='utf-8')


if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    f=simulate();n=check(f)
    inc,dst=tables(f)
    write(baseline(simulate.base),'S_T12_baseline_2024','The 2024 starting population by farm system',
        'Covered farms observed in the 2024 NFS, weighted by survey weights. Pasture: area0 used in the economic equations. FFI: family farm income from observed 2024 accounts (real 2024 EUR); '
        'published values from the Teagasc National Farm Survey 2024 report (Dillon et al., 2025). Methane: bovine enteric and manure methane from farm-specific inventory factors, GWP100 = 28.')
    write(inc,'S_T9_income_distribution','Distribution of farm-income changes under a 10% LU cap, 2030, by system and allocation rule',
        'Change in family farm income (FFI) relative to the same farm\'s same-year BAU. Weighted by survey weights; P10 and P90 are weighted, interpolated percentiles. '
        'EUR statistics include all farms; percentage statistics use farms with positive BAU FFI only (shares with BAU FFI ≤ 0 in Table S10). '
        'Revenue retained: auction payments not returned. Equal recycling: total payments returned as an equal amount per represented farm. '
        'Grandfathered: allowances allocated on 2024 herds, reduced linearly to the cap. Central cattle-rearing scenario, flat BAU, real 2024 EUR.')
    write(dst,'S_T10_destocking_trade_distribution','Distribution of destocking and allowance trade under a 10% LU cap, 2030, by system',
        'Herd change: 2030 herd relative to the same farm\'s BAU herd. Net allowance position under grandfathering: 2030 allocation minus 2030 herd (LU); '
        'positive values are net sellers. Weighted by survey weights; percentiles weighted and interpolated. Central cattle-rearing scenario, flat BAU.')
    print(f'checked {n} farms against the private farm file and the incidence table')
    print(inc.to_string(index=False));print(dst.to_string(index=False))
