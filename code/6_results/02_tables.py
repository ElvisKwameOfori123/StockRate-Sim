"""Paper tables (markdown + CSV) from aggregate Stage 1, Step 4 and Step 5 outputs, written to outputs/tables_v2/."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT

OUT=ROOT/'outputs/tables_v2'
SYS=['SO1','SO2A','SO2B'];NAME={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other','ALL':'All farms'}


def star(b,se):
    z=abs(b/se) if se else 0
    return '***' if z>3.291 else '**' if z>2.576 else '*' if z>1.96 else ''


def cell(b,se,d=3):return f'{b:.{d}f}{star(b,se)} ({se:.{d}f})'


def write(df,name,title,note):
    OUT.mkdir(parents=True,exist_ok=True);df.to_csv(OUT/f'{name}.csv',index=False)
    md='\n'.join(['| '+' | '.join(map(str,r))+' |' for r in [df.columns,['---']*df.shape[1],*df.astype(str).values]])
    (OUT/f'{name}.md').write_text(f'# {title}\n\n{md}\n\n{note}\n',encoding='utf-8')


def stage1():
    c=pd.read_csv(ROOT/'outputs/stage1_review/CRE_FE_native_coefficients.csv');c=c[c.estimator.eq('CRE')]
    e=pd.read_csv(ROOT/'outputs/stage1_review/CRE_principal/principal_elasticity_intervals.csv')
    labels={'econ_ln_sr':'ln stocking rate','econ_ln_sr2':'(ln stocking rate)^2','econ_ln_pasture':'ln pasture ha','econ_asinh_other':'asinh other grazing LU'}
    rows=[]
    for p,lab in labels.items():
        row={'Term':lab}
        for s in SYS:
            for t in ['output','cost']:
                x=c[(c.system==s)&(c.target==t)&(c.parameter==p)]
                row[f'{NAME[s]} {t}']=cell(x.coefficient.iloc[0],x.se.iloc[0]) if len(x) else ''
        rows.append(row)
    row={'Term':'SR elasticity at median [95% CI]'}
    for s in SYS:
        for t in ['output','cost']:
            x=e[(e.system==s)&(e.target==t)&(e.location=='p50')].iloc[0]
            row[f'{NAME[s]} {t}']=f'{x.elasticity:.3f} [{x.ci_lo:.3f}, {x.ci_hi:.3f}]'
    rows.append(row)
    write(pd.DataFrame(rows),'T1_stage1_CRE','Stage 1: livestock output and direct-cost equations (Mundlak CRE, 2000-2024)',
        'Dependent variables: log livestock gross output and log livestock direct costs (real 2024 EUR). Within-farm (CRE) coefficients; farm and year effects and Mundlak means not shown. Farm-clustered SEs in parentheses. *** p<0.001, ** p<0.01, * p<0.05.')


def behaviour():
    s=pd.read_csv(ROOT/'outputs/behaviour_v1/stata_clogit_coefficients.csv');s['term']=s.term.str.replace('chosen:','')
    m=s[(s.model=='A_hurdle')&(s.variant=='main_J20')&(s['sample']=='main')]
    labels={'inc':'Income change per inherited LU (EUR 100)','kdn2':'Contraction friction (k^2, k<0)','kup2':'Expansion friction (k^2, k>0)',
            'hdn':'Contraction hurdle (>5% cut)','hup':'Expansion hurdle (>5% rise)'}
    rows=[]
    for t,lab in labels.items():
        rows.append({'Term':lab,**{NAME[x]:cell(*m[(m.farm_system_h==x)&(m.term==t)][['b','se']].iloc[0]) for x in SYS}})
    n=pd.read_csv(ROOT/'outputs/behaviour_v1/estimation_samples.csv')
    n=n[(n.variant=='main_J20')&(n['sample']=='sample_main')].set_index('farm_system_h').cases
    for lab,f in [('Choice cases',lambda g:f'{int(n[g.farm_system_h.iloc[0]]):,}'),('Farms (clusters)',lambda g:f'{int(g.farms.iloc[0]):,}'),('Log-likelihood',lambda g:f'{g.ll.iloc[0]:.1f}')]:
        rows.append({'Term':lab,**{NAME[x]:f(m[m.farm_system_h==x]) for x in SYS}})
    write(pd.DataFrame(rows),'T2_behaviour_clogit','Farmer herd adjustment: conditional logit over 20 herd-change alternatives, 2015-2024',
        'Income-only comparison model, estimated on the main 2015-2024 sample. Year-specific terms on k not shown. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.')
    i=pd.read_csv(ROOT/'outputs/behaviour_v1/interpretable_summary.csv');i=i[i.model=='A_hurdle'].set_index('farm_system_h')
    rows=[]
    for lab,col in [('Money-equivalent friction, 10% cut (EUR/LU)','money_equivalent_friction_cut_10pct_eur_per_lu'),
                    ('Money-equivalent friction, 10% expansion (EUR/LU)','money_equivalent_friction_expand_10pct_eur_per_lu'),
                    ('One-year herd response to EUR 100/LU (%)','one_year_herd_response_pct_to_eur100_per_lu')]:
        rows.append({'Quantity':lab,**{NAME[x]:('–' if pd.isna(i.loc[x,col]) or (x=='SO2A') else f'{i.loc[x,col]:.0f}' if 'EUR/LU)' in lab else f'{i.loc[x,col]:.2f}') for x in SYS}})
    r=s[(s.term=='inc')&(s.model.isin(['A_hurdle','A_hurdle_insupport','B_hurdle_trend']))]
    spec={('A_hurdle','main_J20','main'):'Main (20 alternatives)',('A_hurdle','J10','main'):'10 alternatives',('A_hurdle','J40','main'):'40 alternatives',
          ('A_hurdle','narrow_J20','main'):'Narrow range 0.75-1.25',('A_hurdle_insupport','main_J20','main'):'In-support alternatives only',
          ('B_hurdle_trend','main_J20','main'):'Trend instead of year terms',('A_hurdle','main_J20','hist'):'Estimated 2001-2014',('A_hurdle','main_J20','all'):'Estimated 2001-2024'}
    rob=[{'Specification':lab,**{NAME[x]:cell(*r[(r.farm_system_h==x)&(r.model==k[0])&(r.variant==k[1])&(r['sample']==k[2])][['b','se']].iloc[0]) for x in SYS}} for k,lab in spec.items()]
    mx=pd.read_csv(ROOT/'outputs/behaviour_v1/stata_mixed_logit_income.csv');mx['term']=mx.term.str.replace('alt:','')
    rob.append({'Specification':'Mixed logit: mean income',**{NAME[x]:cell(*mx[(mx.farm_system_h==x)&(mx.term=='inc')][['b','se']].iloc[0]) for x in SYS}})
    rob.append({'Specification':'Mixed logit: SD income',**{NAME[x]:cell(*mx[(mx.farm_system_h==x)&(mx.term.str.contains('sd'))][['b','se']].iloc[0]) for x in SYS}})
    write(pd.DataFrame(rows),'T3_behaviour_interpretation','Behavioural results in comparable units',
        'Income-only model. Money equivalents are model-implied monetary equivalents of reduced-form adjustment resistance (friction and hurdle utility divided by the income coefficient), not costs farmers pay. –: not reported because the cattle-rearing income coefficient is negative.')
    write(pd.DataFrame(rob),'T4_behaviour_robustness','Income coefficient across specifications',
        'Each row re-estimates the conditional logit. Farm-clustered SEs in parentheses.')


def extension():
    """Selected behaviour models (adopted terms per system) and their interpretation; numbers only in cells."""
    import json
    import numpy as np
    s=pd.read_csv(ROOT/'outputs/behaviour_v1/extension_clogit_coefficients.csv');s['term']=s.term.str.replace('chosen:','')
    adopted=json.loads((ROOT/'outputs/behaviour_v1/extension_decision.json').read_text())['adopted']
    labels={'inc':'Income change per inherited LU (EUR 100)','dhrs':"Farmer's hours per inherited LU (100 h)",
            'kdn2':'Contraction resistance (k² if k < 0)','kup2':'Expansion resistance (k² if k > 0)',
            'kdn2_cap':'Capital × contraction resistance','kup2_cap':'Capital × expansion resistance',
            'hdn':'Contraction hurdle (cut > 5%)','hup':'Expansion hurdle (rise > 5%)'}
    m={x:s[(s.farm_system_h==x)&(s.model==adopted[x])] for x in SYS}
    rows=[]
    for t_,lab in labels.items():
        r={'Variable':lab}
        for x in SYS:
            g=m[x][m[x].term==t_];r[NAME[x]]=cell(g.b.iloc[0],g.se.iloc[0]) if len(g) else '–'
        rows.append(r)
    cases=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_extension.csv',usecols=['farm_system_h','case_id']).drop_duplicates().groupby('farm_system_h').size()
    rows.append({'Variable':'Choice cases',**{NAME[x]:f'{int(cases[x]):,}' for x in SYS}})
    rows.append({'Variable':'Farms',**{NAME[x]:f'{int(m[x].farms.iloc[0]):,}' for x in SYS}})
    rows.append({'Variable':'Log-likelihood',**{NAME[x]:f'{m[x].ll.iloc[0]:.1f}' for x in SYS}})
    h=pd.read_csv(ROOT/'outputs/behaviour_v1/hours_equation.csv').set_index('farm_system_h')
    write(pd.DataFrame(rows),'T2b_behaviour_main_leisure_capital','Selected behavioural models: conditional logit over 20 herd-change alternatives, 2015-2024',
        "Specifications selected by held-out-farm and 2022-2024 backcast performance: dairy includes the principal farmer's hours; cattle rearing and cattle other include capital-dependent adjustment resistance. –: term not in the selected specification. "
        f"Hours change from a within-farm hours elasticity of {h.loc['SO1','theta']:.3f} (dairy). Capital: buildings and machinery replacement value per inherited LU, log, standardised within system. "
        "The contemporary cattle-rearing income coefficient is not used in policy simulations; scenario values are applied. Year-specific terms on k not shown. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.")
    P=pd.read_csv(ROOT/'outputs/policy_v2/policy_paths.csv')
    y=P[(P.year==2025)&(P.rearing=='central')&(P.bau=='flat')&(~P.halfD)]
    b0=y[y.instrument=='none'].iloc[0];t1=y[(y.instrument=='LU_tax')&(y.level==100)].iloc[0]
    coef={x:dict(zip(m[x].term,m[x].b)) for x in SYS}
    beta={x:(coef[x]['inc'] if x!='SO2A' else 0.373) for x in SYS}
    rows=[]
    for lab,kk,fr,hu,z in [('10% herd reduction (EUR per LU)',np.log(.9),'kdn2','hdn',0),('10% herd expansion (EUR per LU)',np.log(1.1),'kup2','hup',0),
                           ('10% herd reduction, capital +1 SD (EUR per LU)',np.log(.9),'kdn2','hdn',1)]:
        r={'Quantity':lab}
        for x in SYS:
            g=coef[x]
            if z and fr+'_cap' not in g:
                r[NAME[x]]='–';continue
            r[NAME[x]]=f"{-((g[fr]+z*g.get(fr+'_cap',0))*kk**2+g[hu])/beta[x]*100:.0f}"
        rows.append(r)
    rows.append({'Quantity':"Implied value of the farmer's time (EUR per hour)",**{NAME[x]:(f"{-coef[x]['dhrs']/beta[x]:.1f}" if 'dhrs' in coef[x] else '–') for x in SYS}})
    rows.append({'Quantity':'First-year herd change under EUR 100/LU (% vs BAU)',**{NAME[x]:f"{(t1[f'lu_{x}']/b0[f'lu_{x}']-1)*100:.2f}" for x in SYS}})
    write(pd.DataFrame(rows),'T3b_behaviour_main_interpretation','Selected behavioural models in comparable units',
        'Rows 1-3: model-implied monetary equivalents of reduced-form adjustment resistance (resistance and hurdle utility divided by the income coefficient), not costs farmers pay. Cattle-rearing values use the central income scenario (0.373). –: term not in the selected specification. Last row: first simulation year (2025), flat BAU, central scenario.')


def policy():
    P=pd.read_csv(ROOT/'outputs/policy_v2/policy_paths.csv');y=P[(P.year==2030)&(P.bau=='flat')&(~P.halfD)]
    I=pd.read_csv(ROOT/'outputs/policy_v2/incidence_2030.csv');I=I[(I.bau=='flat')&(~I.halfD)&(I.farm_system_h=='ALL')]
    A=pd.read_csv(ROOT/'outputs/policy_v2/design_aggregates_2030.csv')
    spec=[('LU_tax',100,'LU tax, EUR 100/LU'),('LU_tax',300,'LU tax, EUR 300/LU'),('LU_cap',.10,'LU cap, -10%'),('LU_cap',.20,'LU cap, -20%'),
          ('CH4_charge',100,'Methane charge, EUR 100/tCO2e'),('CH4_cap',.10,'Methane cap, -10%')]
    rows=[];env=[]
    for inst,level,lab in spec:
        g={r:y[(y.rearing==r)&(y.instrument==inst)&(y.level==level)].iloc[0] for r in ['low','central','high']}
        b={r:y[(y.rearing==r)&(y.instrument=='none')].iloc[0] for r in ['low','central','high']}
        pct=lambda r,c:(g[r][c]/b[r][c]-1)*100
        ii=I[(I.rearing=='central')&(I.instrument==inst)&(I.level==level)].iloc[0]
        aa=A[(A.instrument==inst)&(A.level==level)].iloc[0]
        net2=ii.P4_grandfathered_change_pct_of_bau_ffi if 'cap' in inst else ii.P2_recycled_change_pct_of_bau_ffi
        rows.append({'Instrument':lab,'2030 price':f"{g['central'].price:.0f}",'Herd (%)':f"{pct('central','lu'):.1f}",
            'Methane (%)':f"{pct('central','ch4_t'):.1f}",'Operating-income loss (EUR m)':f'{aa.operating_loss_2030_eur_m:,.0f}',
            'Payments (EUR m)':f'{aa.payment_2030_eur_m:,.0f}','Net FFI, revenue retained (%)':f'{ii.P1_retained_change_pct_of_bau_ffi:.1f}',
            'Net FFI, revenue returned (%)':f'{net2:.1f}'})
        env.append({'Instrument':lab,'Price, low':f"{g['low'].price:.0f}",'Price, central':f"{g['central'].price:.0f}",'Price, high':f"{g['high'].price:.0f}",
            'Herd (%), low':f"{pct('low','lu'):.1f}",'Herd (%), central':f"{pct('central','lu'):.1f}",'Herd (%), high':f"{pct('high','lu'):.1f}"})
    write(pd.DataFrame(rows),'T5_policy_headline','Destocking instruments: outcomes in 2030 relative to same-year BAU',
        'Livestock-unit instruments (first four rows) are the principal instruments; methane-based obligations (last two rows) are a comparison. Central cattle-rearing scenario; 673 covered farms (65,359 represented); flat BAU; constant real 2024 prices. Prices in EUR/LU for LU instruments and EUR/tCO2e for methane instruments. Herd and methane: change in covered totals versus BAU. Operating-income loss: lost livestock operating income, all covered farms. Payments: tax or allowance obligations, all covered farms; revenue to government when retained. Revenue returned: equal per-farm recycling for taxes, grandfathered allocation on 2024 shares for caps (identical in aggregate). FFI changes are ratios of weighted totals; changes beyond -100% indicate payments exceeding BAU FFI and do not represent simulated farm exit.')
    write(pd.DataFrame(env),'T5b_rearing_envelope','Policy outcomes under the cattle-rearing income scenarios, 2030',
        'Low = 0, central = 0.373 (cattle rearing, income-only model, 2001-2014), high = 0.488 (cattle other, income-only model, 2015-2024). Scenario envelope, not confidence intervals. Herd: change in covered LU versus same-scenario BAU.')
    T=pd.read_csv(ROOT/'outputs/policy_v2/allowance_trade_2030.csv')
    rows=[]
    for s in SYS+['ALL']:
        r={'System':NAME[s]}
        for lev,tag in [(.10,'10% cap'),(.20,'20% cap')]:
            x=T[(T.level==lev)&(T.farm_system_h==s)].iloc[0]
            r[f'Allowances held, 2030 (000 LU), {tag}']=f'{x.allowances_2030/1000:,.0f}'
            r[f'Herd, 2030 (000 LU), {tag}']=f'{x.lu_2030/1000:,.0f}'
            r[f'Net allowances sold (000 LU), {tag}']=f'{x.net_allowances_sold/1000:+,.1f}'
            r[f'Net sales (EUR m), {tag}']=f'{x.net_sales_eur_m:+,.1f}'
            r[f'Net sellers (% of farms), {tag}']=f'{x.share_net_sellers*100:.0f}'
        rows.append(r)
    D=pd.DataFrame(rows).replace({'-0.0':'0.0','+0.0':'0.0'})
    keep=['System']+[c for c in D.columns if c.endswith('10% cap')]+[c for c in D.columns if c.endswith('20% cap') and ('sold' in c or 'sales' in c)]
    write(D[keep],'T6_allowance_trade','Allowance trade between farm systems under grandfathered LU cap-and-trade, 2030',
        'Allowances allocated in proportion to each farm\'s 2024 bovine LU, reduced linearly to the 2030 cap; farms trade at the market-clearing allowance price (EUR 439/LU for the 10% cap, EUR 986/LU for the 20% cap). Positive: net seller; negative: net buyer. Net trade sums to zero across systems. Central cattle-rearing scenario, flat BAU, all covered farms (65,359 represented).')


if __name__=='__main__':
    stage1();behaviour();extension();policy();print('tables in',OUT)
