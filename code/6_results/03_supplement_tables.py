"""Supplementary tables (markdown + CSV) from existing aggregate outputs; no estimation or simulation.

Stage 1 estimator comparison, hours equation, behavioural model comparison and validation,
full policy grid, HalfD, LU-cap robustness and engine checks. Written to outputs/tables_v2/ as S*.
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

spec=importlib.util.spec_from_file_location('t',Path(__file__).resolve().parent/'02_tables.py')
T=importlib.util.module_from_spec(spec);spec.loader.exec_module(T)
write,cell,SYS,NAME=T.write,T.cell,T.SYS,T.NAME
B=ROOT/'outputs/behaviour_v1';P2=ROOT/'outputs/policy_v2';R=ROOT/'outputs/robustness_v1'
ACC={'output':'output','cost':'direct costs'}


def estimators():
    c=pd.read_csv(ROOT/'outputs/models/panel_estimator_coefficients.csv')
    s=pd.read_csv(ROOT/'outputs/tables/panel_estimator_diagnostics.csv')
    rows=[]
    for x in SYS:
        for t in ['output','cost']:
            g=c[(c.farm_system_h==x)&(c.target==t)];n=s[(s.farm_system_h==x)&(s.target==t)]
            r={'System':NAME[x],'Account':ACC[t],'Form':g.form.iloc[0]}
            pre={'FE':'','RE':'','CRE':'xit_vars:','FD':'D.'}
            for est in ['FE','RE','CRE','FD']:
                a=g[(g.estimator==est)&(g.parameter==pre[est]+'econ_ln_sr')]
                r[f'ln SR, {est}']=cell(a.coefficient.iloc[0],a.se_cluster.iloc[0]) if len(a) else '–'
            q=g[(g.estimator=='CRE')&(g.parameter=='xit_vars:econ_ln_sr2')]
            r['(ln SR)², CRE']=cell(q.coefficient.iloc[0],q.se_cluster.iloc[0]) if len(q) else '–'
            m=n[n.estimator=='CRE'].iloc[0];fd=n[n.estimator=='FD']
            r['Farm-years']=f'{int(m.n):,}';r['Farms']=f'{int(m.farms):,}'
            r['FD pairs']=f'{int(fd.n.iloc[0]):,}' if len(fd) else '–'
            mk=n.dropna(subset=['mundlak_chi2'])
            r['Mundlak χ² (df)']=f'{mk.mundlak_chi2.iloc[0]:.1f} ({int(mk.mundlak_df.iloc[0])})' if len(mk) else '–'
            r['Mundlak p']=f'{mk.mundlak_p.iloc[0]:.2g}' if len(mk) else '–'
            rows.append(r)
    write(pd.DataFrame(rows),'S_T1_stage1_estimators','Stage 1 stocking-rate coefficients under four panel estimators, 2000–2024',
        'Dependent variables: log livestock gross output and log livestock direct costs (real 2024 EUR). All specifications include log pasture area, asinh of other grazing LU and year effects; CRE adds farm means (Mundlak). FD: first differences. FE and CRE within-farm coefficients coincide by construction. Quadratic term shown where the selected form is quadratic. Mundlak test: joint significance of the farm means (rejection of conventional RE). Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.')


def hours():
    h=pd.read_csv(B/'hours_equation.csv').set_index('farm_system_h')
    rows=[{'System':NAME[x],'Hours elasticity to stocking rate':cell(h.loc[x,'theta'],h.loc[x,'se']),
           'Farm-years':f"{int(h.loc[x,'n']):,}",'Farms':f"{int(h.loc[x,'farms']):,}"} for x in SYS]
    write(pd.DataFrame(rows),'S_T2_hours_equation','Within-farm response of the principal farmer\'s hours worked to stocking rate, 2000–2024',
        'Fixed-effects regression of log hours worked by the principal owner/manager (HOURS_WORKED) on log stocking rate, log pasture area, asinh of other grazing LU and year effects. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.')


def behaviour_models():
    s=pd.read_csv(B/'extension_clogit_coefficients.csv');s['term']=s.term.str.replace('chosen:','')
    v=pd.read_csv(B/'extension_validation.csv').pivot_table(index=['farm_system_h','model'],columns='exercise',values='mean_loglik')
    adopted=json.loads((B/'extension_decision.json').read_text())['adopted']
    names={'base':'Income only','L':'+ hours','LI':'+ hours, income × hours','C':'+ capital','LC':'+ hours and capital'}
    rows=[]
    for x in SYS:
        for m,lab in names.items():
            g=s[(s.farm_system_h==x)&(s.model==m)];b=dict(zip(g.term,zip(g.b,g.se)))
            f=lambda k:cell(*b[k]) if k in b else '–'
            rows.append({'System':NAME[x],'Model':lab,'Income':f('inc'),'Hours':f('dhrs'),'Income × hours':f('inc_dhrs'),
                'Capital × contraction':f('kdn2_cap'),'Capital × expansion':f('kup2_cap'),'Log-likelihood':f'{g.ll.iloc[0]:.1f}',
                'Held-out log-lik.':f"{v.loc[(x,m),'held_out_farms']:.4f}",'Backcast log-lik.':f"{v.loc[(x,m),'backcast_2022_2024']:.4f}",
                'Selected':'Yes' if adopted[x]==m else 'No'})
    write(pd.DataFrame(rows),'S_T3_behaviour_model_comparison','Behavioural specifications compared on a common sample, 2015–2024',
        'Conditional logit over 20 herd-change alternatives; all models include asymmetric adjustment resistance, 5% hurdles and year terms (not shown). Held-out: mean log-likelihood per case on farms excluded from estimation (five farm folds); backcast: fit 2015–2021, predict 2022–2024. A specification was selected only if it improved both. The income × hours model is reported as a check. Farm-clustered standard errors in parentheses. *** p<0.001, ** p<0.01, * p<0.05.')


def validation():
    inc=pd.read_csv(B/'validation.csv');ext=pd.read_csv(B/'extension_validation.csv')
    adopted=json.loads((B/'extension_decision.json').read_text())['adopted']
    rows=[]
    for x in SYS:
        for ex,lab in [('held_out_farms','Held-out farms'),('backcast_2022_2024','Backcast 2022–2024')]:
            sel=ext[(ext.farm_system_h==x)&(ext.model==adopted[x])&(ext.exercise==ex)].iloc[0]
            fo=inc[(inc.farm_system_h==x)&(inc.model=='A_frictions_only')&(inc.exercise==ex)].iloc[0]
            rows.append({'System':NAME[x],'Exercise':lab,'Cases':f'{int(sel.cases):,}',
                'Log-lik., selected':f'{sel.mean_loglik:.4f}','Log-lik., no income':f'{fo.mean_loglik:.4f}','Log-lik., uniform':f'{sel.uniform_loglik:.4f}',
                'Herd RMSE (LU), selected':f'{sel.rmse_lu:.2f}','Herd RMSE (LU), unchanged':f'{sel.rmse_lu_unchanged:.2f}',
                'Contraction Brier, selected':f'{sel.brier_contract:.3f}','Contraction Brier, frequency':f'{sel.brier_contract_training_frequency:.3f}',
                'Contraction share, predicted':f'{sel.predicted_contract_share:.3f}','Contraction share, observed':f'{sel.observed_contract_share:.3f}'})
    write(pd.DataFrame(rows),'S_T4_behaviour_validation','Out-of-sample performance of the selected behavioural models',
        "Selected: dairy with hours, cattle systems with capital-dependent resistance. No income: adjustment terms only (income-only sample). Unchanged: herd equal to the previous year's. Frequency: training-sample contraction share. Contraction: herd cut of more than 5%. Higher log-likelihood and lower RMSE and Brier scores indicate better prediction.")


def policy_grid():
    P=pd.read_csv(P2/'policy_paths.csv');y=P[(P.year==2030)&(P.bau=='flat')&(~P.halfD)&(P.rearing=='central')]
    I=pd.read_csv(P2/'incidence_2030.csv');I=I[(I.bau=='flat')&(~I.halfD)&(I.rearing=='central')&(I.farm_system_h=='ALL')]
    b=y[y.instrument=='none'].iloc[0];rows=[]
    spec=[('LU_tax',v,f'LU tax, EUR {v}/LU') for v in [25,50,100,200,300]]+[('LU_cap',v,f'LU cap, -{int(v*100)}%') for v in [.05,.10,.20]]+\
         [('CH4_charge',v,f'Methane charge, EUR {v}/tCO2e') for v in [10,25,50,100]]+[('CH4_cap',v,f'Methane cap, -{int(v*100)}%') for v in [.05,.10,.20]]
    for inst,level,lab in spec:
        r=y[(y.instrument==inst)&(y.level==level)].iloc[0];ii=I[(I.instrument==inst)&(I.level==level)].iloc[0];W=ii.represented_farms
        rows.append({'Instrument':lab,'2030 price':f'{r.price:.0f}','Herd, all (%)':f'{(r.lu/b.lu-1)*100:.1f}',
            **{f'Herd, {NAME[x]} (%)':f"{(r['lu_'+x]/b['lu_'+x]-1)*100:.1f}" for x in SYS},
            'Methane (%)':f'{(r.ch4_t/b.ch4_t-1)*100:.1f}','Operating-income loss (EUR m)':f'{ii.destocking_loss_per_farm*W/1e6:,.0f}',
            'Payments (EUR m)':f'{ii.payment_per_farm*W/1e6:,.0f}'})
    write(pd.DataFrame(rows),'S_T5_policy_grid','All simulated instruments: outcomes in 2030 relative to same-year BAU',
        'Central cattle-rearing scenario, flat BAU, constant real 2024 prices, 673 covered farms (65,359 represented). Prices in EUR/LU for LU instruments and EUR/tCO2e for methane instruments. Herd and methane: change in covered totals versus BAU. Operating-income loss: lost livestock operating income; payments: tax or allowance obligations (government revenue when retained).')


def halfd():
    P=pd.read_csv(P2/'policy_paths.csv');y=P[(P.year==2030)&(P.bau=='flat')&(P.rearing=='central')]
    rows=[]
    for inst,lab,unit in [('LU_cap','LU cap','EUR/LU'),('CH4_cap','Methane cap','EUR/tCO2e')]:
        for level in [.05,.10,.20]:
            a=y[(y.instrument==inst)&(y.level==level)&(~y.halfD)].price.iloc[0];h=y[(y.instrument==inst)&(y.level==level)&(y.halfD)].price.iloc[0]
            rows.append({'Instrument':f'{lab}, -{int(level*100)}% ({unit})','Price, estimated resistance':f'{a:.0f}','Price, HalfD':f'{h:.0f}','Change (%)':f'{(h/a-1)*100:.0f}'})
    write(pd.DataFrame(rows),'S_T6_halfD','Market-clearing prices in 2030 with estimated and halved contraction resistance',
        'HalfD: contraction resistance (quadratic term and hurdle) falls linearly to 50% of its estimated value by 2030, with BAU recalibrated so that no-policy herds are unchanged. Hypothetical scenario, not an evaluated programme. Central cattle-rearing scenario.')


def robustness():
    v=pd.read_csv(R/'policy_variants_2030.csv');d=pd.read_csv(R/'parameter_draws_2030.csv')
    lab={'main: leisure/capital model':'Selected model','income-only (A, J20, 2015-24)':'Income-only model','10 alternatives':'Income-only, 10 alternatives',
         '40 alternatives':'Income-only, 40 alternatives','narrow range 0.75-1.25':'Income-only, range 0.75–1.25','in-support alternatives':'Income-only, in-support alternatives',
         'trend instead of year terms':'Income-only, trend instead of year terms','estimated 2001-2014':'Income-only, estimated 2001–2014',
         'estimated 2001-2024':'Income-only, estimated 2001–2024','methane composition lo':'Selected, low methane composition','methane composition hi':'Selected, high methane composition'}
    rows=[]
    for k,l in lab.items():
        c=v[(v.label==k)&(v.instrument=='LU_cap_10')].iloc[0];t=v[(v.label==k)&(v.instrument=='LU_tax_100')].iloc[0]
        rows.append({'Specification':l,'10% LU cap price (EUR/LU)':f'{c.price_2030:.0f}','Methane under 10% LU cap (%)':f'{c.ch4_vs_bau_pct:.2f}','Herd under EUR 100/LU tax (%)':f'{t.lu_vs_bau_pct:.1f}',
                     'Grandfathered FFI change, 10% LU cap (%)':f'{c.grandfathered_change_pct:.1f}'})
    for q,ql in [(.05,'5th'),(.5,'50th'),(.95,'95th')]:
        c=d[d.instrument=='LU_cap_10'];t=d[d.instrument=='LU_tax_100']
        rows.append({'Specification':f'Parameter draws, {ql} percentile','10% LU cap price (EUR/LU)':f'{c.price_2030.quantile(q):.0f}','Methane under 10% LU cap (%)':f'{c.ch4_vs_bau_pct.quantile(q):.2f}',
            'Herd under EUR 100/LU tax (%)':f'{t.lu_vs_bau_pct.quantile(q):.1f}','Grandfathered FFI change, 10% LU cap (%)':f'{c.grandfathered_change_pct.quantile(q):.1f}'})
    write(pd.DataFrame(rows),'S_T7_robustness_lu','Robustness of the LU instrument results, 2030',
        'Income-only rows re-estimate the income-only behavioural model; parameter draws are 100 joint draws from the selected model\'s cluster-robust covariance and the Stage 1 CRE covariances (percentiles across draws describe coefficient uncertainty conditional on the specification, not confidence intervals for policy outcomes). Methane composition rows use the low and high bounds of the animal-composition assumption for methane per LU; they change methane only. Percentiles are taken column by column. Central cattle-rearing scenario, flat BAU.')


def annual_prices():
    P=pd.read_csv(P2/'policy_paths.csv');c=P[(P.bau=='flat')&(P.rearing=='central')];rows=[]
    for inst,lab,unit in [('LU_cap','LU cap','EUR/LU'),('CH4_cap','Methane cap','EUR/tCO2e')]:
        for halfD in [False,True]:
            for level in [.05,.10,.20]:
                g=c[(c.instrument==inst)&(c.level==level)&(c.halfD==halfD)].sort_values('year')
                rows.append({'Instrument':f"{lab}, -{int(level*100)}% ({unit})",'Resistance':'HalfD' if halfD else 'Estimated',
                             **{str(int(y)):f'{p:.0f}' for y,p in zip(g.year,g.price)}})
    write(pd.DataFrame(rows),'S_T11_annual_cap_prices','Annual market-clearing prices, 2025–2030',
        'Caps fall linearly from the 2024 covered quantity to the 2030 target. Estimated: contraction resistance as estimated. HalfD: contraction resistance (quadratic term and hurdle) falls linearly to 50% by 2030, with its own recalibrated flat BAU; hypothetical scenario. Central cattle-rearing scenario.')


def checks():
    e=json.loads((P2/'engine_checks.json').read_text());q=json.loads((R/'quick_audit.json').read_text())
    rows=[('Flat BAU: largest relative drift in system herds',f"{e['flat_bau_max_rel_drift']:.1e}"),
          ('Zero charge reproduces BAU: largest LU difference',f"{e['zero_tax_equals_bau_max_abs_lu']:.1e}"),
          ('10% LU cap: relative gap between demand and cap',f"{e['LU_cap_10pct_cleared_rel_gap']:.1e}"),
          ('10% LU cap: tax at clearing prices reproduces the cap (largest relative difference)',f"{e['matched_tax_equals_LU_cap_10pct_max_rel_diff']:.1e}"),
          ('10% LU cap: allocations minus cap (LU)',f"{e['LU_cap_10pct_allocation_equals_target']:.1e}"),
          ('Equal recycling: revenue identity (EUR)',f"{e['recycling_identity_max_abs']:.1e}"),
          ('Doubling the choice grid: change in 10% methane-cap price',f"{e['grid_doubling_CH4_cap_10pct_max_rel_price_diff']*100:.2f}%"),
          ('Expected-state recursion vs 100 simulated farm paths: largest methane gap',f"{q['max_particle_gap_pct']:.2f}%")]
    write(pd.DataFrame(rows,columns=['Check','Result']),'S_T8_engine_checks','Numerical checks of the policy simulation',
        'Checks of implementation under the specified model; they do not validate farmer responses to new instruments.')


if __name__=='__main__':
    estimators();hours();behaviour_models();validation();policy_grid();halfd();robustness();annual_prices();checks()
    print('supplementary tables written to',ROOT/'outputs/tables_v2')
