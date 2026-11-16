"""Paper figures from aggregate Step 1-6 outputs (PNG + PDF + source CSV), written to outputs/figures_v2/.

Colours: systems take fixed categorical slots (dairy blue, cattle rearing orange,
cattle other aqua); ordered incidence regimes use one blue ramp. One y-axis per
panel; different units go in separate panels.
"""
import importlib.util
import re
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT

OUT=ROOT/'outputs/figures_v2'
SYS=['SO1','SO2A','SO2B'];NAME={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other','ALL':'All farms'}
COL={'SO1':'#2a78d6','SO2A':'#eb6834','SO2B':'#1baf7a','ALL':'#52514e'}
RAMP=['#184f95','#3987e5','#9ec5f4']
INK,INK2,SURF='#0b0b0b','#52514e','#fcfcfb'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':INK2,'axes.labelcolor':INK,
    'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,
    'grid.color':'#e4e3df','grid.linewidth':.6,'axes.axisbelow':True,'figure.facecolor':SURF,'axes.facecolor':SURF,
    'legend.frameon':False,'lines.linewidth':2})


def save(fig,name,source):
    OUT.mkdir(parents=True,exist_ok=True)
    fig.savefig(OUT/f'{name}.png',dpi=300,bbox_inches='tight');fig.savefig(OUT/f'{name}.pdf',bbox_inches='tight')
    source.to_csv(OUT/f'{name}_source.csv',index=False);plt.close(fig)


def paths():
    P=pd.read_csv(ROOT/'outputs/policy_v2/policy_paths.csv')
    return P


def vs_bau(P,cond):
    y=P[cond].copy()
    b=P[(P.instrument=='none')].set_index(['rearing','halfD','bau','year'])
    for c in ['lu','ch4_t',*[f'lu_{s}' for s in SYS],*[f'ch4_t_{s}' for s in SYS]]:
        y[c+'_pct']=[(r[c]/b.loc[(r.rearing,r.halfD,r.bau,r.year),c]-1)*100 for _,r in y.iterrows()]
    return y


def fig_baseline():
    b=pd.read_csv(ROOT/'data/processed/choice_set_v1/simulation_2024_alternatives.csv').drop_duplicates('case_id')
    model={s:float(g.survey_weight@g.ffi0/g.survey_weight.sum())/1000 for s,g in b.groupby('farm_system_h')}
    teagasc={'SO1':108.7,'SO2A':13.8,'SO2B':18.2}
    src=pd.DataFrame([dict(system=NAME[s],model_ffi_k=model[s],teagasc_nfs_2024_ffi_k=teagasc[s]) for s in SYS])
    fig,ax=plt.subplots(layout='constrained',figsize=(5.2,3.2));x=np.arange(3)
    ax.bar(x-.18,src.model_ffi_k,.34,color=RAMP[0],label='StockRate-Sim 2024 baseline (673 farms, weighted)')
    ax.bar(x+.18,src.teagasc_nfs_2024_ffi_k,.34,color=RAMP[2],label='Teagasc NFS 2024 report')
    for i,(m,t) in enumerate(zip(src.model_ffi_k,src.teagasc_nfs_2024_ffi_k)):
        ax.text(i-.18,m+2,f'{m:.1f}',ha='center',color=INK,fontsize=8);ax.text(i+.18,t+2,f'{t:.1f}',ha='center',color=INK,fontsize=8)
    ax.set_xticks(x,src.system);ax.set_ylabel('Family farm income per farm (EUR 000)');ax.grid(axis='x',visible=False)
    ax.legend(loc='upper right',fontsize=8);ax.set_title('Baseline farm income: model and published survey',loc='left',color=INK)
    save(fig,'F1_baseline_validation',src)


def fig_behaviour_fit():
    """Observed vs predicted herd adjustment from the adopted (main) behaviour models."""
    spec=importlib.util.spec_from_file_location('x',ROOT/'code/4_behaviour/06_main_model_selection.py')
    x=importlib.util.module_from_spec(spec);spec.loader.exec_module(x);v=x.v
    import json
    adopted=json.loads((ROOT/'outputs/behaviour_v1/extension_decision.json').read_text())['adopted']
    d=pd.read_csv(ROOT/'data/processed/behaviour_v1/bh_extension.csv')
    label={'L':'income + farmer hours','C':'income + capital-shifted frictions'}
    rows=[]
    for s in SYS:
        m=v.CL(d.loc[d.farm_system_h.eq(s)],adopted[s]).fit();_,_,p=m.loglik(m.b)
        obs=np.bincount(m.chosen,minlength=m.J)/m.n;pred=p.mean(0);ratio=np.exp(np.median(m.k,axis=0))
        rows+=[dict(system=NAME[s],model=label[adopted[s]],band=j+1,median_herd_ratio=ratio[j],observed_share=obs[j],predicted_share=pred[j],cases=m.n) for j in range(m.J)]
    src=pd.DataFrame(rows)
    fig,axes=plt.subplots(1,3,layout='constrained',figsize=(9,2.9),sharey=True)
    for ax,s in zip(axes,SYS):
        g=src[src.system==NAME[s]]
        ax.bar(g.band,g.observed_share,.8,color=COL[s],alpha=.35,label='Observed choices')
        ax.plot(g.band,g.predicted_share,color=COL[s],marker='o',markersize=3,label='Fitted (selected model)')
        ax.set_xticks([1,6,11,16,20],[f'{r:.2f}' for r in g.median_herd_ratio.iloc[[0,5,10,15,19]]],fontsize=7)
        ax.set_title(f"{NAME[s]} ({g.model.iloc[0]})",loc='left',color=INK,fontsize=8);ax.set_xlabel('Herd relative to previous year');ax.grid(axis='x',visible=False)
    axes[0].set_ylabel('Share of farm-year choices');axes[0].legend(fontsize=7,loc='upper left')
    save(fig,'F2_behaviour_fit',src)


def wq(x,w,q):
    """Weighted quantile."""
    o=np.argsort(x);c=np.cumsum(w[o])/w.sum()
    return float(np.interp(q,c,x[o]))


def fig_counterfactual_ffi():
    """Change in modelled FFI per inherited LU against herd change, 2024 covered farms."""
    import sys
    sys.path.insert(0,str(ROOT/'code'))
    from policy_engine import Engine,load_behaviour,load_economics,prepare_base
    base=prepare_base(pd.read_csv(ROOT/'data/processed/choice_set_v1/simulation_2024_alternatives.csv').drop_duplicates('case_id').sort_values('case_id').reset_index(drop=True))
    e=Engine(base,load_behaviour(),load_economics())
    pct=np.arange(-50,51,2.5);r=1+pct/100
    d=(e.ffi(e.l24[:,None]*r[None,:])[0]-e.f24[:,None])/e.l24[:,None]
    rows=[]
    for s in SYS:
        m=e.sys==s;w=e.w[m]
        for j,pp in enumerate(pct):
            x=d[m,j];rows.append(dict(system=NAME[s],herd_change_pct=pp,mean=float(w@x/w.sum()),p25=wq(x,w,.25),p75=wq(x,w,.75),farms=int(m.sum())))
    src=pd.DataFrame(rows)
    fig,axes=plt.subplots(1,3,layout='constrained',figsize=(9,3),sharey=True)
    for ax,s in zip(axes,SYS):
        g=src[src.system==NAME[s]]
        ax.fill_between(g.herd_change_pct,g.p25,g.p75,color=COL[s],alpha=.22,linewidth=0,label='Interquartile range')
        ax.plot(g.herd_change_pct,g['mean'],color=COL[s],label='Weighted mean')
        ax.axhline(0,color=INK2,linewidth=.8);ax.axvline(0,color=INK2,linewidth=.8,linestyle=':')
        ax.set_title(NAME[s],loc='left',color=INK);ax.set_xlabel('Change in herd vs inherited LU (%)')
    axes[0].set_ylabel('Change in FFI per inherited LU (EUR)');axes[0].legend(fontsize=7,loc='upper left')
    save(fig,'F2a_counterfactual_ffi',src)


def fig_price_response(P):
    y=vs_bau(P,(P.year==2030)&(P.bau=='flat')&(~P.halfD)&(P.instrument.isin(['LU_tax','CH4_charge'])))
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(8.6,3.2))
    rows=[]
    for ax,(inst,unit) in zip(axes,[('LU_tax','EUR per LU'),('CH4_charge','EUR per tCO2e')]):
        g=y[y.instrument==inst]
        for s in SYS:
            c=g[g.rearing=='central'].sort_values('level')
            x=np.r_[0,c.level];v=np.r_[0,c[f'ch4_t_{s}_pct']]
            ax.plot(x,v,color=COL[s],label=NAME[s])
            if inst=='LU_tax':ax.text(x[-1]*1.01,v[-1],NAME[s],color=INK2,fontsize=7,va='center')
        env=g.pivot_table(index='level',columns='rearing',values='ch4_t_pct')
        x=np.r_[0,env.index];ax.fill_between(x,np.r_[0,env.low],np.r_[0,env.high],color=COL['ALL'],alpha=.18,linewidth=0)
        ax.plot(x,np.r_[0,env.central],color=COL['ALL'],linestyle='--',label='All farms (band: rearing envelope)')
        ax.set_xlabel(f'Charge in 2030 ({unit})');ax.set_title('LU tax' if inst=='LU_tax' else 'Methane charge',loc='left',color=INK)
        ax.set_xlim(0,x[-1]*(1.3 if inst=='LU_tax' else 1.05))
        rows+= [dict(instrument=inst,level=l,**{f'{NAME[s]}_ch4_pct':g[(g.rearing=='central')&(g.level==l)][f'ch4_t_{s}_pct'].iloc[0] for s in SYS},
                     all_low=env.loc[l,'low'],all_central=env.loc[l,'central'],all_high=env.loc[l,'high']) for l in env.index]
    axes[0].set_ylabel('Covered methane vs BAU, 2030 (%)');axes[1].legend(fontsize=7,loc='lower left')
    fig.suptitle('Methane response to fixed charges (constant 2024 prices, flat BAU)',x=.01,ha='left',color=INK)
    save(fig,'F3_price_response',pd.DataFrame(rows))


def fig_cap_prices(P):
    y=P[(P.instrument.isin(['LU_cap','CH4_cap']))&(P.bau=='flat')&(P.rearing=='central')]
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(8.6,3.2))
    for ax,(inst,unit) in zip(axes,[('LU_cap','EUR per LU'),('CH4_cap','EUR per tCO2e')]):
        for level,c in zip([.05,.10,.20],RAMP[::-1]):
            for h,ls in [(False,'-'),(True,':')]:
                g=y[(y.instrument==inst)&(y.level==level)&(y.halfD==h)].sort_values('year')
                ax.plot(g.year,g.price,color=c,linestyle=ls,marker='o' if not h else None,markersize=3,
                        label=f'{int(level*100)}% cap'+(' + HalfD' if h else ''))
        ax.set_title('LU cap-and-trade' if inst=='LU_cap' else 'Methane cap-and-trade',loc='left',color=INK)
        ax.set_ylabel(f'Clearing allowance price ({unit})');ax.set_xlabel('Year')
    axes[1].legend(fontsize=7,ncol=2,loc='upper left')
    fig.suptitle('Allowance prices for 2030 caps below 2024 (solid) and with HalfD (dotted)',x=.01,ha='left',color=INK)
    save(fig,'F4_cap_prices',y[['instrument','level','halfD','year','price']])


def fig_incidence():
    I=pd.read_csv(ROOT/'outputs/policy_v2/incidence_2030.csv')
    g=I[(I.rearing=='central')&(~I.halfD)&(I.bau=='flat')&(I.instrument.isin(['LU_cap','CH4_cap']))&(I.level==.10)]
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(8.6,3.4),sharey=True);order=SYS+['ALL']
    labels=[('P1_retained','Auction or tax, revenue retained'),('P2_recycled','Revenue recycled equally per farm'),('P4_grandfathered','Grandfathered allowances')]
    for ax,inst in zip(axes,['LU_cap','CH4_cap']):
        h=g[g.instrument==inst].set_index('farm_system_h').loc[order];x=np.arange(len(order))
        for j,((col,lab),c) in enumerate(zip(labels,RAMP)):
            ax.bar(x+(j-1)*.26,h[f'{col}_change_pct_of_bau_ffi'],.24,color=c,label=lab)
        ax.axhline(0,color=INK2,linewidth=.8);ax.set_xticks(x,[NAME[s] for s in order],fontsize=8);ax.grid(axis='x',visible=False)
        ax.set_title('10% LU cap' if inst=='LU_cap' else '10% methane cap',loc='left',color=INK)
    axes[0].set_ylabel('Change in 2030 FFI vs BAU (% of BAU FFI)');fig.legend(*axes[0].get_legend_handles_labels(),fontsize=7,loc='outside lower center',ncol=3)
    fig.suptitle('Who bears the cost depends on what happens to the allowance value',x=.01,ha='left',color=INK)
    save(fig,'F5_income_incidence',g)


def fig_common_target(P):
    y=vs_bau(P,(P.year==2030)&(P.rearing=='central')&(~P.halfD)&(P.bau=='flat')&(((P.instrument=='CH4_cap')&(P.level==.10))|(P.instrument=='LU_cap_same_CH4')))
    rows=[]
    for _,r in y.iterrows():
        for s in SYS:rows.append(dict(instrument='Methane cap 10%' if r.instrument=='CH4_cap' else f'LU cap {r.level*100:.1f}% (same methane)',
            system=NAME[s],herd_pct=r[f'lu_{s}_pct'],methane_pct=r[f'ch4_t_{s}_pct']))
    src=pd.DataFrame(rows)
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(8.6,3.2),sharey=True);x=np.arange(3)
    for ax,col,title in zip(axes,['herd_pct','methane_pct'],['Herd (LU)','Methane']):
        for j,(inst,c) in enumerate(zip(src.instrument.unique(),[RAMP[0],RAMP[2]])):
            g=src[src.instrument==inst];ax.bar(x+(j-.5)*.36,g[col],.34,color=c,label=inst)
        ax.set_xticks(x,[NAME[s] for s in SYS]);ax.axhline(0,color=INK2,linewidth=.8);ax.grid(axis='x',visible=False)
        ax.set_title(title,loc='left',color=INK)
    axes[0].set_ylabel('Change vs BAU, 2030 (%)');axes[1].legend(fontsize=7,loc='lower left')
    fig.suptitle('Same total methane cut: where the destocking falls',x=.01,ha='left',color=INK)
    save(fig,'F6_common_methane_target',src)


def fig_least_cost():
    f=ROOT/'outputs/robustness_v1/least_cost_curve.csv'
    if not f.exists():return
    c=pd.read_csv(f);c=c[c.ch4_cut_pct<=40];P=paths()
    sel=lambda d:d[(d.rearing=='central')&(~d.halfD)&(d.bau=='flat')]
    cap=sel(P)[(sel(P).instrument=='CH4_cap')&(sel(P).year==2030)]
    b=sel(P)[(sel(P).instrument=='none')&(sel(P).year==2030)].ch4_t.iloc[0]
    I=pd.read_csv(ROOT/'outputs/policy_v2/incidence_2030.csv');I=sel(I)[(sel(I).instrument=='CH4_cap')&(sel(I).farm_system_h=='ALL')]
    beh=pd.DataFrame(dict(level=cap.level.to_numpy(),cut=((1-cap.ch4_t/b)*100).to_numpy(),price=cap.price.to_numpy(),
        loss=I.set_index('level').loc[cap.level,'destocking_loss_per_farm'].to_numpy()))
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(8.6,3.3))
    for ax,(col,bcol,lab) in zip(axes,[('price_eur_per_tco2e','price','Allowance price (EUR per tCO2e)'),('ffi_loss_per_farm','loss','Lost operating income per farm (EUR)')]):
        ax.plot(c.ch4_cut_pct,c[col],color=RAMP[0],marker='o',markersize=3,label='Frictionless least-cost destocking')
        ax.scatter(beh.cut,beh[bcol],color=COL['SO2A'],s=36,zorder=3,label='Behavioural model (methane cap)')
        for _,r in beh.iterrows():ax.annotate(f"{r.level*100:.0f}% cap",(r.cut,r[bcol]),xytext=(5,-10),textcoords='offset points',fontsize=7,color=INK2)
        ax.set_xlabel('Covered methane cut, 2030 (%)');ax.set_ylabel(lab);ax.set_xlim(0,max(25,beh.cut.max()+3))
    axes[0].set_ylim(0,450);axes[1].set_ylim(0,max(beh.loss.max(),c[c.ch4_cut_pct<=25].ffi_loss_per_farm.max())*1.15)
    axes[0].legend(fontsize=7,loc='upper left')
    fig.suptitle('Similar allowance prices, but frictions spread destocking to farms where it costs more',x=.01,ha='left',color=INK)
    save(fig,'F7_least_cost_benchmark',pd.concat([c.assign(kind='frictionless'),beh.assign(kind='behavioural')]))


def fig_robustness():
    f=ROOT/'outputs/robustness_v1/policy_variants_2030.csv'
    if not f.exists():return
    v=pd.read_csv(f)
    # methane-composition variants change methane only, not the LU-cap price
    v=v[(v.instrument=='LU_cap_10')&~v.label.str.startswith('methane composition')].reset_index(drop=True)
    lab={'main: leisure/capital model':'Selected model','income-only (A, J20, 2015-24)':'Income-only model'}
    v['label']=v.label.map(lambda s:lab.get(s,'Income-only, '+re.sub(r'(\d)-(\d)',r'\1–\2',s)))
    d=ROOT/'outputs/robustness_v1/parameter_draws_2030.csv'
    fig,ax=plt.subplots(layout='constrained',figsize=(6,3.6));y=np.arange(len(v))[::-1]
    ax.scatter(v.price_2030,y,color=RAMP[0],s=24,zorder=3)
    ax.set_yticks(y,v.label,fontsize=7);ax.axvline(v.price_2030.iloc[0],color=INK2,linewidth=.8,linestyle='--')
    src=v[['label','price_2030']].copy()
    if d.exists():
        q=pd.read_csv(d);q=q[q.instrument=='LU_cap_10'].price_2030
        lo,hi=q.quantile([.05,.95]);ax.hlines(y[0],lo,hi,color=RAMP[0],linewidth=3,alpha=.4)
        ax.text(hi,y[0]+.3,f'5-95% of {len(q)} parameter draws',fontsize=7,color=INK2,ha='right')
        src=pd.concat([src,pd.DataFrame([dict(label='parameter draws p5',price_2030=lo),dict(label='parameter draws p95',price_2030=hi)])])
    ax.set_xlabel('10% LU cap: allowance price in 2030 (EUR per LU)');ax.grid(axis='y',visible=False)
    ax.set_title('Robustness of the LU allowance price',loc='left',color=INK)
    save(fig,'F8_robustness_lu_cap_price',src)


def fig_resistance():
    """Income per inherited LU that offsets the estimated adjustment resistance, by herd change (selected models)."""
    from policy_engine import load_behaviour
    B=load_behaviour('central');h=np.log(1.05)
    pct=np.linspace(-30,30,601);k=np.log1p(pct/100)
    fig,ax=plt.subplots(layout='constrained',figsize=(6.4,3.8));src=[]
    for s in SYS:
        b=B[s]
        for z,ls in ([(0,'-')] if s=='SO1' else [(0,'-'),(-1,':'),(1,'--')]):
            gdn=b['kdn2']+b['kdn2_cap']*z;gup=b['kup2']+b['kup2_cap']*z
            u=np.where(k<0,gdn*k**2,gup*k**2)+b['hdn']*(k<-h)+b['hup']*(k>h)
            eur=-u/b['inc']*100
            lab=NAME[s] if z==0 else f'{NAME[s]}, capital {z:+d} SD'
            ax.plot(pct,eur,color=COL[s],linestyle=ls,linewidth=1.8 if z==0 else 1,label=lab)
            src.append(pd.DataFrame(dict(system=NAME[s],capital_sd=z,herd_change_pct=pct,eur_per_inherited_lu=eur)))
    ax.axvline(0,color=INK2,linewidth=.6);ax.set_xlabel('Herd change relative to inherited herd (%)')
    ax.set_ylabel('Resistance (EUR per inherited LU)');ax.legend(fontsize=7,frameon=False,ncol=2)
    ax.set_title('Contraction and expansion are resisted differently',loc='left',color=INK)
    save(fig,'F15_adjustment_resistance',pd.concat(src,ignore_index=True)[lambda d:d.herd_change_pct.round(1).mod(1).eq(0)])


def fig_choices_and_income():
    """Observed herd choices and modelled FFI change across the 20 herd-change bands (2001-2024 choice sets), black and white."""
    d=pd.read_csv(ROOT/'outputs/choice_set_v1/alternatives_by_system_and_band.csv');d=d[d.variant=='main_J20'].copy()
    d['pct']=(d.median_herd_ratio-1)*100
    sty={'SO1':('-','o'),'SO2A':('--','s'),'SO2B':(':','^')}
    edges=(np.exp(np.linspace(np.log(.5),np.log(2),21))-1)*100
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(10,4.2))
    for ax in axes:
        for e in edges:ax.axvline(e,color='#d9d9d9',linewidth=.5,zorder=0)
        ax.axvline(0,color='black',linewidth=.8,linestyle=(0,(4,3)),zorder=1)
        ax.set_xlim(-52,102);ax.set_xticks([-50,-25,0,25,50,75,100],['−50%','−25%','0%','+25%','+50%','+75%','+100%'])
        ax.set_xlabel('Change in livestock units relative to inherited herd (%)',color='black')
        ax.grid(False);ax.set_facecolor('white')
        for sp in ['top','right']:ax.spines[sp].set_visible(False)
    for s in SYS:
        g=d[d.farm_system_h==s].sort_values('pct');ls,m=sty[s]
        lab=f"{NAME[s]} ({int(g.cases.max()):,} choices)"
        axes[0].plot(g.pct,g.chosen_share,color='black',linestyle=ls,marker=m,markersize=3.5,markerfacecolor='white',linewidth=1.2,label=lab)
        axes[1].plot(g.pct,g.median_delta_ffi_eur/1000,color='black',linestyle=ls,marker=m,markersize=3.5,markerfacecolor='white',linewidth=1.2,label=NAME[s])
    axes[0].set_ylabel('Share of observed choices',color='black');axes[0].set_ylim(0,None)
    axes[0].set_title('A. Observed herd choices by herd-change band',loc='left',color='black',fontsize=10)
    axes[0].legend(frameon=False,fontsize=8,title='Grey lines: the 20 bands',title_fontsize=7.5,alignment='left')
    axes[1].axhline(0,color='black',linewidth=.6)
    axes[1].set_ylabel('Median change in family farm income (EUR 000 per farm)',color='black')
    axes[1].set_title('B. Modelled income change of each alternative',loc='left',color='black',fontsize=10)
    axes[1].legend(frameon=False,fontsize=8,loc='upper left')
    fig.patch.set_facecolor('white')
    save(fig,'F16_choices_and_income',d[['farm_system_h','alt','cases','median_herd_ratio','pct','chosen_share','median_delta_ffi_eur']])


def fig_decomposition():
    """Two panels: (A) EUR components per farm, (B) net FFI change by allocation rule. 10% methane cap, 2030."""
    I=pd.read_csv(ROOT/'outputs/policy_v2/incidence_2030.csv')
    g=I[(I.rearing=='central')&(~I.halfD)&(I.bau=='flat')&(I.instrument=='LU_cap')&(I.level==.10)].set_index('farm_system_h').loc[SYS+['ALL']]
    src=pd.DataFrame(dict(system=[NAME[s] for s in g.index],bau_ffi_per_farm=g.bau_ffi_per_farm,
        operating_income_loss_eur=-g.destocking_loss_per_farm,gross_allowance_payment_eur=-g.payment_per_farm,
        free_allocation_value_eur=g.allocation_value_per_farm,net_retained_pct=g.P1_retained_change_pct_of_bau_ffi,
        net_equal_recycling_pct=g.P2_recycled_change_pct_of_bau_ffi,net_grandfathered_pct=g.P4_grandfathered_change_pct_of_bau_ffi))
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(9.6,3.9));x=np.arange(len(src));w=.26
    ax=axes[0]
    for j,(col,lab) in enumerate([('operating_income_loss_eur','Operating-income loss'),('gross_allowance_payment_eur','Gross allowance payment'),
                                  ('free_allocation_value_eur','Value of free allocation')]):
        ax.bar(x+(j-1)*w,src[col]/1000,w*.95,color=RAMP[j],label=lab)
    ax.axhline(0,color=INK2,linewidth=.8);ax.set_xticks(x,src.system,fontsize=8);ax.grid(axis='x',visible=False)
    ax.set_ylabel('EUR 000 per farm, 2030');ax.set_title('A. Components of the income change',loc='left',color=INK,fontsize=9)
    ax.legend(fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.1),ncol=3,handlelength=1.2,columnspacing=.8)
    ax=axes[1]
    for j,(col,lab) in enumerate([('net_retained_pct','Revenue retained (tax or auction)'),('net_equal_recycling_pct','Equal per-farm recycling'),
                                  ('net_grandfathered_pct','Grandfathered allowances')]):
        ax.bar(x+(j-1)*w,src[col],w*.95,color=RAMP[j],label=lab)
    ax.axhline(0,color=INK2,linewidth=.8);ax.set_xticks(x,src.system,fontsize=8);ax.grid(axis='x',visible=False)
    ax.set_ylabel('Net change in FFI vs BAU (% of BAU FFI)');ax.set_title('B. Net FFI change by allocation rule',loc='left',color=INK,fontsize=9)
    ax.legend(fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.1),ncol=3,handlelength=1.2,columnspacing=.8)
    save(fig,'F9_incidence_decomposition',src)


def fig_rearing_envelope(P):
    y=P[(P.instrument.isin(['LU_cap','CH4_cap']))&(P.bau=='flat')&(~P.halfD)&(P.year==2030)]
    src=y.pivot_table(index=['instrument','level'],columns='rearing',values='price').reset_index()
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(7.6,2.9))
    for ax,(inst,unit) in zip(axes,[('LU_cap','EUR per LU'),('CH4_cap','EUR per tCO2e')]):
        g=src[src.instrument==inst];x=np.arange(len(g))
        ax.vlines(x,g.high,g.low,color=COL['SO2A'],linewidth=3,alpha=.45)
        ax.scatter(x,g.central,color=COL['SO2A'],s=30,zorder=3,label='Central (0.37)')
        ax.scatter(x,g.low,marker='v',color=INK2,s=18,zorder=3,label='Low (0): no money response')
        ax.scatter(x,g.high,marker='^',color=INK2,s=18,zorder=3,label='High (0.49)')
        ax.set_xticks(x,[f'{l*100:.0f}% cap' for l in g.level]);ax.grid(axis='x',visible=False)
        ax.set_ylabel(f'2030 allowance price ({unit})');ax.set_title('LU cap' if inst=='LU_cap' else 'Methane cap',loc='left',color=INK)
    fig.legend(*axes[0].get_legend_handles_labels(),fontsize=7,loc='outside lower center',ncol=3)
    fig.suptitle('Cattle-rearing money-response envelope (scenarios, not confidence intervals)',x=.01,ha='left',color=INK)
    save(fig,'F10_rearing_envelope',src)


def fig_dot_by_system(P):
    """Methane change by system at each price level (after Tarruella-Cayuela et al. 2026, Fig. B)."""
    y=vs_bau(P,(P.year==2030)&(P.bau=='flat')&(~P.halfD)&(P.rearing=='central')&(P.instrument.isin(['LU_tax','CH4_charge'])))
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(8.2,2.8),sharey=True);rows=[]
    for ax,(inst,levels,unit) in zip(axes,[('LU_tax',[100,200,300],'EUR/LU'),('CH4_charge',[25,50,100],'EUR/tCO2e')]):
        for i,s in enumerate(SYS[::-1]):
            v=[y[(y.instrument==inst)&(y.level==l)][f'ch4_t_{s}_pct'].iloc[0] for l in levels]
            ax.hlines(i,min(v),0,color='#d6d5d0',linewidth=1.2)
            for l,val,c in zip(levels,v,RAMP[::-1]):
                ax.scatter(val,i,color=c,s=34,zorder=3,label=f'{l} {unit}' if i==0 else None)
                rows.append(dict(instrument=inst,level=l,system=NAME[s],ch4_pct=val))
        ax.axvline(0,color=INK2,linewidth=.8);ax.set_yticks(range(3),[NAME[s] for s in SYS[::-1]]);ax.grid(axis='y',visible=False)
        ax.set_xlabel('Covered methane vs BAU, 2030 (%)');ax.set_title('LU tax' if inst=='LU_tax' else 'Methane charge',loc='left',color=INK)
        ax.legend(fontsize=7,loc='upper left')
    save(fig,'F11_methane_change_by_system',pd.DataFrame(rows))


def fig_stacked_methane(P):
    """Covered methane by system per scenario, with total change annotated (after Tarruella-Cayuela et al. 2026)."""
    sel=[('BAU','none',0.,'BAU'),('LU tax\n100','LU_tax',100.,None),('LU tax\n300','LU_tax',300.,None),('LU cap\n10%','LU_cap',.10,None),
         ('LU cap\n20%','LU_cap',.20,None),('CH4 charge\n100','CH4_charge',100.,None),('CH4 cap\n10%','CH4_cap',.10,None)]
    y=P[(P.year==2030)&(P.bau=='flat')&(~P.halfD)&(P.rearing=='central')];rows=[]
    for label,inst,level,_ in sel:
        r=y[(y.instrument==inst)&(y.level==level)].iloc[0]
        rows.append(dict(scenario=label,**{NAME[s]:r[f'ch4_t_{s}']*28/1e6 for s in SYS},total=r.ch4_t*28/1e6))
    src=pd.DataFrame(rows);base=src.total.iloc[0]
    fig,ax=plt.subplots(layout='constrained',figsize=(7.4,3.6));x=np.arange(len(src));bottom=np.zeros(len(src))
    for s in SYS:
        v=src[NAME[s]].to_numpy();ax.bar(x,v,.62,bottom=bottom,color=COL[s],label=NAME[s],edgecolor=SURF,linewidth=1)
        for i in range(len(src)):ax.text(i,bottom[i]+v[i]/2,f'{v[i]:.2f}',ha='center',va='center',fontsize=7,color='white')
        bottom+=v
    for i,t in enumerate(src.total):
        if i:ax.text(i,base*1.035,f'{(t/base-1)*100:+.1f}%',ha='center',fontsize=8,color=INK)
    ax.axhline(base,color=INK2,linewidth=.8,linestyle='--');ax.text(-.3,base*1.035,'Change vs BAU:',fontsize=7,color=INK2,ha='left');ax.set_ylim(0,base*1.1)
    ax.set_xticks(x,src.scenario,fontsize=8);ax.set_ylabel('Covered bovine methane, 2030 (Mt CO2e, GWP100 = 28)');ax.grid(axis='x',visible=False)
    fig.legend(*ax.get_legend_handles_labels(),fontsize=7,loc='outside lower center',ncol=3)
    ax.axvline(4.5,color=INK2,linewidth=.6,linestyle=':');ax.text(4.55,base*.04,'methane-based\ncomparison',fontsize=7,color=INK2)
    save(fig,'F12_methane_by_scenario_stacked',src)


def fig_tax_cap(P):
    """Destocking under the LU tax (herd response by system) and the LU cap (allowance price paths)."""
    y=vs_bau(P,(P.year==2030)&(P.bau=='flat')&(~P.halfD)&(P.instrument=='LU_tax'))
    fig,axes=plt.subplots(1,2,layout='constrained',figsize=(9,3.3));rows=[]
    ax=axes[0]
    for s in SYS:
        c=y[(y.rearing=='central')].sort_values('level');x=np.r_[0,c.level];v=np.r_[0,c[f'lu_{s}_pct']]
        ax.plot(x,v,color=COL[s],marker='o',markersize=3,label=NAME[s])
        rows+=[dict(panel='A',system=NAME[s],lu_tax=a,herd_change_pct=b) for a,b in zip(x,v)]
    env=y.pivot_table(index='level',columns='rearing',values='lu_pct');x=np.r_[0,env.index]
    ax.fill_between(x,np.r_[0,env.low],np.r_[0,env.high],color=COL['ALL'],alpha=.15,linewidth=0)
    ax.plot(x,np.r_[0,env.central],color=COL['ALL'],linestyle='--',label='All farms')
    ax.axhline(0,color=INK2,linewidth=.8);ax.set_xlabel('LU tax in 2030 (EUR per LU)');ax.set_ylabel('Herd (LU) vs BAU, 2030 (%)')
    ax.set_title('A. LU tax: herd response',loc='left',color=INK,fontsize=9);ax.legend(fontsize=7,loc='lower left')
    ax=axes[1];c=P[(P.instrument=='LU_cap')&(P.bau=='flat')&(P.rearing=='central')&(~P.halfD)]
    for level,col in zip([.05,.10,.20],RAMP[::-1]):
        g=c[c.level==level].sort_values('year')
        ax.plot(g.year,g.price,color=col,marker='o',markersize=3,label=f'{int(level*100)}% cap')
        rows+=[dict(panel='B',cap_pct=level*100,year=a,price=b) for a,b in zip(g.year,g.price)]
    ax.set_xlabel('Year');ax.set_ylabel('Allowance price (EUR per LU)')
    ax.set_title('B. LU cap-and-trade: allowance price',loc='left',color=INK,fontsize=9);ax.legend(fontsize=7,loc='upper left')
    save(fig,'F14_lu_tax_and_cap',pd.DataFrame(rows))


def fig_design():
    """Same 10% destocking under three revenue designs: real cost vs transfers, net FFI by system, allowance trade."""
    A=pd.read_csv(ROOT/'outputs/policy_v2/design_aggregates_2030.csv').query("instrument=='LU_cap' and level==0.1").iloc[0]
    I=pd.read_csv(ROOT/'outputs/policy_v2/incidence_2030.csv')
    g=I[(I.rearing=='central')&(~I.halfD)&(I.bau=='flat')&(I.instrument=='LU_cap')&(I.level==.10)].set_index('farm_system_h').loc[SYS+['ALL']]
    T=pd.read_csv(ROOT/'outputs/policy_v2/allowance_trade_2030.csv').query("level==0.1 and farm_system_h!='ALL'").set_index('farm_system_h').loc[SYS]
    designs=['Revenue\nretained','Revenue\nrecycled','Grandfathered\nand traded']
    loss=A.operating_loss_2030_eur_m;govt=[A.payment_2030_eur_m,0.,0.]
    fig,axes=plt.subplots(1,3,layout='constrained',figsize=(11,3.5),gridspec_kw=dict(width_ratios=[1,1.35,1]))
    ax=axes[0];x=np.arange(3)
    ax.bar(x,[loss]*3,.55,color=RAMP[0],label='Lost operating income')
    ax.bar(x,govt,.55,bottom=[loss]*3,color=RAMP[2],label='Net payment to government')
    for i,v in enumerate(govt):ax.text(i,loss+v+40,f'{loss+v:,.0f}',ha='center',fontsize=7,color=INK)
    ax.set_xticks(x,designs,fontsize=7);ax.set_ylabel('EUR million, 2030 (all farms)');ax.grid(axis='x',visible=False)
    ax.set_title('A. Real cost and transfers',loc='left',color=INK,fontsize=9);ax.legend(fontsize=7,loc='upper right')
    ax=axes[1];xs=np.arange(len(g));w=.26
    for j,(col,lab) in enumerate([('P1_retained_change_pct_of_bau_ffi',designs[0]),('P2_recycled_change_pct_of_bau_ffi',designs[1]),('P4_grandfathered_change_pct_of_bau_ffi',designs[2])]):
        ax.bar(xs+(j-1)*w,g[col],w*.95,color=RAMP[j],label=lab.replace('\n',' '))
    ax.axhline(0,color=INK2,linewidth=.8);ax.set_xticks(xs,[NAME[s] for s in g.index],fontsize=7);ax.grid(axis='x',visible=False)
    ax.set_ylabel('Net FFI change vs BAU (% of BAU FFI)');ax.set_title('B. Net farm income by system',loc='left',color=INK,fontsize=9)
    ax.legend(fontsize=6.5,loc='upper center',bbox_to_anchor=(.5,-.13),ncol=3,handlelength=1)
    ax=axes[2];v=T.net_sales_eur_m.to_numpy()
    ax.bar(np.arange(3),v,.55,color=[COL[s] for s in SYS])
    for i,(e,lu) in enumerate(zip(v,T.net_allowances_sold)):
        ax.text(i,e+(3 if e>=0 else -3),f'{e:+.0f}\n({lu/1000:+.0f}k LU)',ha='center',va='bottom' if e>=0 else 'top',fontsize=7,color=INK)
    ax.axhline(0,color=INK2,linewidth=.8);ax.set_xticks(np.arange(3),[NAME[s] for s in SYS],fontsize=7);ax.grid(axis='x',visible=False)
    ax.set_ylabel('Net allowance sales, EUR million');ax.set_ylim(min(v)*1.6,max(v)*1.6)
    ax.set_title('C. Allowance trade (grandfathered)',loc='left',color=INK,fontsize=9)
    src=pd.DataFrame(dict(item=['lost_operating_income_eur_m','payment_eur_m'],value=[loss,A.payment_2030_eur_m]))
    save(fig,'F13_same_destocking_designs',pd.concat([src,g.reset_index(),T.reset_index()],ignore_index=True))


def stage1_curves():
    """Figure S1: CRE stocking-rate elasticities with 95% intervals (from 2_regressions/05)."""
    iv=pd.read_csv(ROOT/'outputs/stage1_review/CRE_principal/principal_elasticity_intervals.csv')
    names={'SO1':'Dairy','SO2A':'Cattle rearing','SO2B':'Cattle other'}
    fig,axes=plt.subplots(2,3,figsize=(11,6.8),layout='constrained')
    for j,(s,name) in enumerate(names.items()):
        for r,target in enumerate(['output','cost']):
            ax=axes[r,j];e=iv[(iv.system==s)&(iv.target==target)]
            g=e[e.location=='curve'].sort_values('sr');p=e[e.location!='curve']
            ax.plot(g.sr,g.elasticity,color='#0072B2');ax.fill_between(g.sr,g.ci_lo,g.ci_hi,color='#0072B2',alpha=.18)
            ax.scatter(p.sr,p.elasticity,color='black',s=14,zorder=3)
            ax.axhline(0,color='grey',linewidth=.7);ax.set_title(name+' '+target);ax.set_xlabel('Bovine LU per pasture ha')
            ax.set_ylabel('CRE conditional stocking elasticity');ax.grid(alpha=.2)
    for ext in ['png','pdf']:fig.savefig(OUT/f'F0_stage1_elasticity_curves.{ext}',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    P=paths()
    fig_baseline();fig_counterfactual_ffi();fig_behaviour_fit();fig_price_response(P);fig_cap_prices(P);fig_incidence();fig_common_target(P)
    fig_least_cost();fig_robustness();fig_decomposition();fig_rearing_envelope(P);fig_dot_by_system(P);fig_stacked_methane(P);fig_tax_cap(P);fig_design();fig_resistance();fig_choices_and_income();stage1_curves()
    print('figures in',OUT)
