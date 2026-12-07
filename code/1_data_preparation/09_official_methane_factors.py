"""Full-precision official factors + independent national cattle reconstruction.

Read XLSX members in memory, never execute or extract archive paths. National
replication validates inventory arithmetic, not individual farm exposure or diet.
"""
import io
import json
import re
import zipfile
import numpy as np
import pandas as pd
from openpyxl import load_workbook
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, INPUTS, sha256, write_json

DIRECT={'dairy cows':'dairy_cow','beef cows (suckler cows)':'suckler_cow',
        'beef cows(suckler cows)':'suckler_cow','dairy heifers':'dairy_incalf',
        'beef heifers':'beef_incalf','bulls for breeding':'breeding_bull'}
POPS={'Dairy Cows':'dairy_cow','Other Cows':'suckler_cow','Dairy Heifers':'dairy_incalf',
      'Other Heifers':'beef_incalf','Cattle < 1 yrs - male':'male_lt1',
      'Cattle < 1 yrs - female':'female_lt1','Cattle 1 - 2 yrs - male':'male_1_2',
      'Cattle 1 - 2 yrs - female':'female_1_2','Cattle > 2 yrs - male':'male_gt2',
      'Cattle > 2 yrs - female':'female_gt2','Bulls':'breeding_bull'}


def yearcols(sheet):
    return {c.column:int(str(c.value).strip()) for row in sheet.iter_rows(min_row=3,max_row=3)
            for c in row if re.fullmatch(r'20(?:0\d|1\d|2[0-4])',str(c.value).strip())}


def main():
    folder=ROOT/'data/external/official_downloads'
    archive=INPUTS/'epa/nid_2026/Annex-3.1-3.5-Ireland-NID-2026.zip'
    with zipfile.ZipFile(archive) as z:
        workbook=load_workbook(io.BytesIO(z.read('Annex 3.3 Ireland NID 2026.xlsx')),read_only=True,data_only=True)
    rows=[]
    for comp,title in [('enteric','3.3.B CH4 EFs Enteric'),('manure',"3.3.C CH4 EF's Manure Mgment")]:
        s=workbook[title];cols=yearcols(s)
        assert set(cols.values())==set(range(2000,2025))
        sex=None;section=''
        for row in s.iter_rows(min_row=4):
            label=str(row[1].value or '').strip();lower=label.lower()
            if lower in ['cattle','sheep','pigs','poultry']:section=lower
            if section!='cattle':continue
            if 'female' in lower:sex='female'
            elif 'male' in lower:sex='male'
            cat=DIRECT.get(lower)
            if sex and (lower.startswith('<') or lower.startswith('1 -') or lower.startswith('>')):
                cat=sex+('_lt1' if lower.startswith('<') else '_gt2' if lower.startswith('>') else '_1_2')
            if not cat:continue
            for col,year in cols.items():
                cell=row[col-1];assert isinstance(cell.value,(float,int)) and cell.value>0
                rows.append(dict(year=year,category=cat,pathway=comp,value=float(cell.value),
                    sheet=title,cell=cell.coordinate))
    full=pd.DataFrame(rows)
    assert len(full)==550 and not full.duplicated(['year','category','pathway']).any()
    old=json.loads((ROOT/'config/methane_factors_2026_supplied.json').read_text())
    full['supplied_rounded']=[old[r.pathway][r.category][r.year-2000] for r in full.itertuples()]
    full['rounding_difference']=full.value-full.supplied_rounded
    assert full.rounding_difference.abs().max()<=.00500001
    full.to_csv(ROOT/'outputs/checks/official_full_precision_factor_check.csv',index=False)
    factors=full.pivot(index=['year','category'],columns='pathway',values='value').reset_index()
    factors=factors.rename(columns={'enteric':'enteric_kg_ch4_head_year','manure':'manure_kg_ch4_head_year'})
    factors['total_kg_ch4_head_year']=factors.enteric_kg_ch4_head_year+factors.manure_kg_ch4_head_year
    factors['source_id']='EPA_NID_2026_ANNEX_3_3'
    factors['source_sha256']=sha256(archive)
    factors.to_csv(ROOT/'data/external/methane_factors_2026_official_precision.csv',index=False)
    s=workbook['3.3.A Animal Populations'];cols=yearcols(s);activity=[]
    for row in s.iter_rows(min_row=4,max_row=48):
        label=str(row[1].value or '').strip()
        if label not in POPS and label!='Total Cattle':continue
        for col,year in cols.items():
            cell=row[col-1];assert isinstance(cell.value,(float,int))
            activity.append(dict(year=year,category=POPS.get(label,'total_cattle'),
                population_thousand_heads=float(cell.value),sheet=s.title,cell=cell.coordinate))
    activity=pd.DataFrame(activity)
    activity.to_csv(ROOT/'data/external/epa_nid2026_cattle_activity.csv',index=False)
    assert len(activity)==300
    mixture=activity.pivot(index='year',columns='category',values='population_thousand_heads')
    assert np.allclose(mixture[list(POPS.values())].sum(axis=1),mixture.total_cattle,atol=1e-7)
    mix=pd.DataFrame({'year':mixture.index,
        'national_calf_male_share':mixture.male_lt1/(mixture.male_lt1+mixture.female_lt1),
        'national_incalf_dairy_share':mixture.dairy_incalf/(mixture.dairy_incalf+mixture.beef_incalf)}).reset_index(drop=True)
    mix.to_csv(ROOT/'data/external/epa_national_composition_assumptions.csv',index=False)
    benchmark=[]
    with zipfile.ZipFile(INPUTS/'epa/crt_2026/IRL-CRT-2026-V1.0.zip') as z:
        for year in range(2000,2025):
            w=load_workbook(io.BytesIO(z.read(f'IRL-CRT-2026-V1.0-{year}.xlsx')),read_only=True,data_only=True)
            both=activity.loc[activity.year.eq(year)].merge(factors.loc[factors.year.eq(year)],on=['year','category'],validate='one_to_one')
            for comp,sheet,col in [('enteric','Table3.A',7),('manure','Table3.B(a)',11)]:
                # Thousand heads * kg/head /1000 = kt CH4, matching CRT units.
                computed=(both.population_thousand_heads*both[comp+'_kg_ch4_head_year']).sum()/1000
                cells=next(w[sheet].iter_rows(min_row=10,max_row=10,max_col=11))
                reported=float(cells[col-1].value);pop=float(cells[2].value)
                benchmark.append(dict(year=year,pathway=comp,computed_kt_ch4=computed,
                    reported_kt_ch4=reported,difference_kt=computed-reported,
                    relative_difference=(computed/reported-1),crt_sheet=sheet,crt_cell=f'{chr(64+col)}10',
                    population_difference_thousand=float(mixture.loc[year,'total_cattle']-pop)))
            w.close()
    workbook.close()
    b=pd.DataFrame(benchmark)
    b.to_csv(ROOT/'outputs/checks/national_inventory_reconstruction.csv',index=False)
    passed=bool(np.allclose(b.computed_kt_ch4,b.reported_kt_ch4,rtol=1e-7,atol=1e-8))
    report=dict(official_full_precision_values=550,max_rounding_difference=float(full.rounding_difference.abs().max()),
        national_year_pathway_checks=len(b),national_replication_passed=passed,
        max_absolute_kt_difference=float(b.difference_kt.abs().max()),
        max_absolute_relative_difference=float(b.relative_difference.abs().max()),
        max_population_difference_thousand=float(b.population_difference_thousand.abs().max()),
        interpretation='National inventory arithmetic verified; farm distributions/exposure still assumptions',
        full_precision_factor_source_sha256=sha256(archive),crt_source_sha256=sha256(INPUTS/'epa/crt_2026/IRL-CRT-2026-V1.0.zip'))
    write_json(ROOT/'outputs/checks/official_inventory_replication.json',report)
    print(report)
    assert passed,'Inspect national_inventory_reconstruction.csv before relying on factors.'


if __name__=='__main__':main()
