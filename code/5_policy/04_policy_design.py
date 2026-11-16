"""Aggregate facts for the destocking-design results: revenue, real cost vs transfers, allowance trade.

Reads Step 5 outputs (central cattle-rearing scenario, flat BAU, no HalfD). The farm-level
file is only aggregated here; the outputs are system totals.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, write_json

OUT=ROOT/'outputs/policy_v2'
SYS=['SO1','SO2A','SO2B']


def main():
    P=pd.read_csv(OUT/'policy_paths.csv');P=P[(P.rearing=='central')&(~P.halfD)&(P.bau=='flat')]
    I=pd.read_csv(OUT/'incidence_2030.csv');I=I[(I.rearing=='central')&(~I.halfD)&(I.bau=='flat')]
    F=pd.read_csv(ROOT/'data/processed/policy_v2/farm_results_2030_PRIVATE.csv')
    F=F[(F.rearing=='central')&(~F.halfD)&(F.bau=='flat')]
    rows=[]
    for inst,level in [('LU_tax',25),('LU_tax',50),('LU_tax',100),('LU_tax',200),('LU_tax',300),('LU_cap',.05),('LU_cap',.10),('LU_cap',.20),
                       ('CH4_charge',50),('CH4_charge',100),('CH4_cap',.10),('CH4_cap',.20)]:
        g=P[(P.instrument==inst)&(P.level==level)];a=I[(I.instrument==inst)&(I.level==level)&(I.farm_system_h=='ALL')].iloc[0]
        W=a.represented_farms
        rows.append(dict(instrument=inst,level=level,price_2030=float(g.price.iloc[-1]),
            revenue_2030_eur_m=float(g.revenue.iloc[-1])/1e6,revenue_2025_2030_eur_m=float(g.revenue.sum())/1e6,
            operating_loss_2030_eur_m=float(a.destocking_loss_per_farm*W)/1e6,payment_2030_eur_m=float(a.payment_per_farm*W)/1e6))
    agg=pd.DataFrame(rows);agg.to_csv(OUT/'design_aggregates_2030.csv',index=False)
    trade=[]
    for inst,level,price in [('LU_cap',.10,agg.query("instrument=='LU_cap' and level==0.1").price_2030.iloc[0]),
                             ('LU_cap',.20,agg.query("instrument=='LU_cap' and level==0.2").price_2030.iloc[0])]:
        g=F[(F.instrument==inst)&(F.level==level)]
        for s in SYS+['ALL']:
            x=g if s=='ALL' else g[g.farm_system_h==s];w=x.weight
            net=float(w@(x.allocation-x.lu))
            trade.append(dict(instrument=inst,level=level,farm_system_h=s,represented_farms=float(w.sum()),
                lu_2024=float(w@x.lu24),allowances_2030=float(w@x.allocation),lu_2030=float(w@x.lu),
                net_allowances_sold=net,net_sales_eur_m=net*price/1e6,
                share_net_sellers=float(w@(x.allocation>x.lu+1e-8))/float(w.sum()),
                share_net_buyers=float(w@(x.allocation<x.lu-1e-8))/float(w.sum())))
    T=pd.DataFrame(trade);T.to_csv(OUT/'allowance_trade_2030.csv',index=False)
    write_json(OUT/'design_facts.json',dict(note='central cattle-rearing scenario, flat BAU, 2030',
        trade_balances=float(T[(T.farm_system_h!='ALL')&(T.level==.10)].net_allowances_sold.sum())))
    print(agg.round(1).to_string(index=False));print(T.round(2).to_string(index=False))


if __name__=='__main__':main()
