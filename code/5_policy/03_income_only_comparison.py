"""Policy headline with the leisure/capital extension (adopted terms per system).

Adopted by the validation rule: dairy = leisure (hours), cattle rearing and cattle
other = capital-shifted frictions. Cattle rearing keeps the central income
scenario. Results are compared with the main model on the same 673 farms.
"""
import importlib.util
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.runtime'))
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py, policy_engine.py
from common import ROOT, write_json
from policy_engine import CFG, SYSTEMS, Engine, load_behaviour, load_economics


def module(name,file):
    spec=importlib.util.spec_from_file_location(name,ROOT/'code'/file)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m


def main():
    rob=module('rob','5_policy/02_robustness.py')
    base=rob.base_population()  # includes 2024 hours, theta and the capital index (prepare_base)
    adopted=json.loads((ROOT/'outputs/behaviour_v1/extension_decision.json').read_text())['adopted']
    ext=pd.read_csv(ROOT/'outputs/behaviour_v1/extension_clogit_coefficients.csv');ext['term']=ext.term.str.replace('chosen:','')
    beh={}
    for s in SYSTEMS:
        g=ext[(ext.farm_system_h==s)&(ext.model==adopted[s])];b=dict(zip(g.term,g.b))
        beh[s]={k:b.get(k,0.) for k in ['inc','kdn2','kup2','hdn','hup','dhrs','kdn2_cap','kup2_cap']}
    beh['SO2A']['inc']=CFG['rearing_income_scenarios']['central']
    econ=load_economics()
    main_rows=rob.headline(Engine(base,load_behaviour(spec='income_only'),econ),'income-only model')
    ext_rows=rob.headline(Engine(base,beh,econ),'leisure/capital extension')
    out=pd.DataFrame(main_rows+ext_rows)
    out.to_csv(ROOT/'outputs/robustness_v1/policy_extension_2030.csv',index=False)
    write_json(ROOT/'outputs/robustness_v1/policy_extension_audit.json',dict(adopted=adopted,coefficients=beh,
        hours_imputed_farms=int(base.hours_imputed.sum()),capital_index_missing_set_to_mean=int(base.capz.eq(0).sum())))
    print(out[['label','instrument','price_2030','lu_vs_bau_pct','ch4_vs_bau_pct','destocking_loss_per_farm','grandfathered_change_pct',
               'lu_vs_bau_pct_SO1','lu_vs_bau_pct_SO2A','lu_vs_bau_pct_SO2B']].round(2).to_string(index=False))


if __name__=='__main__':main()
