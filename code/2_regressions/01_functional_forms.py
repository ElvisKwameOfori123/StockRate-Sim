"""Within-farm account relationships; select on 2020-21, test once on 2022-24.

These are conditional account predictions using observed/scenario current SR,
area and other LU. They are NOT ex ante forecasts of stocking choices or causal
stocking elasticities. Unknown future year effects are frozen at the training end.
"""
import json
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, sha256, write_json

TARGETS={'output':'r24_livestock_output_eur','cost':'r24_lstock_costs_eur'}


def design(d,form,cutoff,start=2014):
    columns=['econ_ln_sr','econ_ln_pasture','econ_asinh_other']
    if form=='quadratic':columns+=['econ_ln_sr2']
    x=d[columns].copy()
    for year in range(start+1,cutoff+1):x['econ_y'+str(year)]=d.year.clip(upper=cutoff).eq(year).astype(float)
    return x.astype(float)


def fit(d,system,target,form,cutoff,stage):
    start=2000 if stage=='full_history' else 2014
    flag='econ_full_sample' if stage=='full_history' else 'econ_sample'
    mask=d[flag].eq(1)&d.farm_system_h.eq(system)&d.year.between(start,cutoff)
    train=d.loc[mask].copy()
    n=train.groupby('farm_id').farm_id.transform('size')
    train=train.loc[n.ge(2)]
    x=design(train,form,cutoff,start);y=train['econ_ln_'+target]
    xw=x-x.groupby(train.farm_id).transform('mean');yw=y-y.groupby(train.farm_id).transform('mean')
    beta,_,rank,_=np.linalg.lstsq(xw.to_numpy(),yw.to_numpy(),rcond=None)
    assert rank==x.shape[1],(stage,system,target,form,'rank deficiency')
    alpha=(y-x.to_numpy()@beta).groupby(train.farm_id).mean()
    fallback=float(train.farm_id.map(alpha).mean())
    residual=y-(x.to_numpy()@beta+train.farm_id.map(alpha))
    smear=float(np.exp(residual).mean())
    return dict(stage=stage,farm_system_h=system,target=target,form=form,cutoff=cutoff,start_year=start,
        regressors=list(x.columns),coefficients=beta.tolist(),intercept=fallback,smearing=smear,
        training_rows=len(train),training_farms=int(train.farm_id.nunique()),
        training_sr_min=float(train.sr_bovine_pasture.min()),training_sr_max=float(train.sr_bovine_pasture.max()),
        training_sr_p01=float(train.sr_bovine_pasture.quantile(.01)),training_sr_p99=float(train.sr_bovine_pasture.quantile(.99))),alpha


def predict(d,model,alpha):
    x=design(d,model['form'],model['cutoff'],model['start_year'])
    farm_effect=d.farm_id.map(alpha)
    loghat=x.to_numpy()@np.asarray(model['coefficients'])+farm_effect.fillna(model['intercept'])
    assert np.isfinite(loghat).all() and np.abs(loghat).max()<700
    return np.exp(loghat)*model['smearing'],farm_effect.notna()


def metric(g,prediction):
    error=g[prediction]-g.actual
    w=g.survey_weight.to_numpy();e=error.to_numpy()
    return dict(n=len(g),mae=float(np.abs(e).mean()),rmse=float(np.sqrt((e*e).mean())),
        bias_prediction_minus_actual=float(e.mean()),weighted_mae=float(np.average(np.abs(e),weights=w)),
        weighted_rmse=float(np.sqrt(np.average(e*e,weights=w))))


def main():
    source=ROOT/'data/processed/nfs_economic_inputs_v0_7.dta';before=sha256(source)
    d=pd.read_stata(source,convert_categoricals=False)
    models=[];coefficients=[];predictions=[];scores=[];selected=[]
    systems=['SO1','SO2A','SO2B']
    def store(model):
        models.append(model)
        for name,value in zip(model['regressors']+['_cons'],model['coefficients']+[model['intercept']]):
            coefficients.append({k:model[k] for k in ['stage','farm_system_h','target','form','cutoff']}|dict(variable=name,coefficient=value))
    for system in systems:
        for target,col in TARGETS.items():
            validation=d.loc[d.econ_sample.eq(1)&d.farm_system_h.eq(system)&d.year.between(2020,2021)].copy()
            candidate_scores=[]
            for form in ['linear','quadratic']:
                model,alpha=fit(d,system,target,form,2019,'development');store(model)
                prediction,seen=predict(validation,model,alpha)
                out=validation[['farm_id','year','farm_system_h','survey_weight','econ_persist_'+target]].copy()
                out=out.rename(columns={'econ_persist_'+target:'persistence'})
                out['stage']='validation';out['target']=target;out['form']=form;out['actual']=validation[col]
                out['predicted']=prediction;out['seen_training']=seen.astype('int8')
                predictions.append(out)
                # Same adjacent-year observations for both candidates and benchmark.
                common=out.loc[out.persistence.notna()]
                assert len(common)>0
                score=metric(common,'predicted')
                candidate_scores.append(dict(form=form,**score))
                scores.append(dict(stage='validation',farm_system_h=system,target=target,form=form,**score))
            # Exact ties favour the parsimonious candidate. No test-year values enter selection.
            best=min(candidate_scores,key=lambda r:(r['rmse'],r['form']!='linear'))
            chosen=best['form']
            model,alpha=fit(d,system,target,chosen,2021,'final');store(model)
            benchmark=metric(out.loc[out.persistence.notna()],'persistence')
            selected.append(dict(farm_system_h=system,target=target,selected_form=chosen,
                selection_years='2020-2021',validation_rmse=best['rmse'],validation_persistence_rmse=benchmark['rmse'],
                validation_beats_persistence=best['rmse']<benchmark['rmse'],test_years='2022-2024'))
            test=d.loc[d.econ_sample.eq(1)&d.farm_system_h.eq(system)&d.year.between(2022,2024)].copy()
            prediction,seen=predict(test,model,alpha)
            out=test[['farm_id','year','farm_system_h','survey_weight','econ_persist_'+target]].copy().rename(columns={'econ_persist_'+target:'persistence'})
            out['stage']='test';out['target']=target;out['form']=chosen;out['actual']=test[col]
            out['predicted']=prediction;out['seen_training']=seen.astype('int8');predictions.append(out)
            # Main economic coefficients use the full eligible historical panel.
            # This post-validation refit is not scored as an out-of-sample test.
            full_model,_=fit(d,system,target,chosen,2024,'full_history');store(full_model)
    p=pd.concat(predictions,ignore_index=True)
    p.to_csv(ROOT/'outputs/models/economic_conditional_predictions.csv',index=False)
    pd.DataFrame(coefficients).to_csv(ROOT/'outputs/models/economic_coefficients_python.csv',index=False)
    pd.DataFrame(selected).to_csv(ROOT/'outputs/tables/economic_model_selection.csv',index=False)
    jobs=pd.DataFrame([{k:m[k] for k in ['stage','farm_system_h','target','form','cutoff','start_year']} for m in models])
    jobs.to_csv(ROOT/'outputs/models/economic_fit_jobs.csv',index=False)
    write_json(ROOT/'outputs/models/economic_models_python.json',models)
    metrics=[]
    for (stage,system,target,form),g in p.groupby(['stage','farm_system_h','target','form']):
        for scope,h in [('all',g),('seen',g.loc[g.seen_training.eq(1)]),('new',g.loc[g.seen_training.eq(0)])]:
            if len(h):metrics.append(dict(stage=stage,farm_system_h=system,target=target,form=form,scope=scope,
                comparison='all_available_conditional_predictions',method='FE_response',**metric(h,'predicted')))
        common=g.loc[g.persistence.notna()]
        for method,col in [('FE_response','predicted'),('persistence','persistence')]:
            metrics.append(dict(stage=stage,farm_system_h=system,target=target,form=form,scope='common',
                comparison='same_adjacent_year_rows',method=method,**metric(common,col)))
    pd.DataFrame(metrics).to_csv(ROOT/'outputs/tables/economic_prediction_metrics.csv',index=False)
    yearly=[]
    for key,g in p.loc[p.stage.eq('test')].groupby(['year','farm_system_h','target','form']):
        yearly.append(dict(zip(['year','farm_system_h','target','form'],key),**metric(g,'predicted')))
    pd.DataFrame(yearly).to_csv(ROOT/'outputs/tables/economic_test_metrics_by_year.csv',index=False)
    assert sha256(source)==before
    write_json(ROOT/'outputs/checks/economic_fit_audit.json',dict(input_sha256=before,source_unchanged=True,
        fitted_models=len(models),primary_period=[2000,2024],validation_fit_period=[2014,2021],development_end=2019,selection_years=[2020,2021],
        final_training_end=2021,test_years=[2022,2024],test_used_for_selection=False,
        model='system-specific farm fixed effects, year effects, SR and area/portfolio controls',
        prediction='conditional on observed current SR/area/other LU; future year effects frozen at training end',
        retransformation='training-residual Duan smearing',new_farm_effect='training-row-weighted mean intercept',
        causal_interpretation=False,behavioural_choice_estimated=False))
    print('Fitted 6 main full-history equations, 12 development candidates and 6 recent validation refits. No behavioural choice model.')


if __name__=='__main__':main()
