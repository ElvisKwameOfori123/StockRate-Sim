"""Check downloaded EPA tables and narrow exposure claims to supporting evidence.

Cow average-head convention supported. Remaining non-cow rates are inventory-
factor proxies, not independently validated farm-specific annual emission rates.
No additional duration discount is applied to already averaged NFS headcounts.
"""
import json
import re
import numpy as np
import pandas as pd
from pypdf import PdfReader
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, INPUTS, sha256, write_json

NAMES={'Dairy cows':'dairy_cow','Suckler cows':'suckler_cow',
       'Male cattle < 1 year':'male_lt1','Male cattle 1 - 2 years':'male_1_2',
       'Male cattle > 2 years':'male_gt2','Female cattle < 1 year':'female_lt1',
       'Female cattle 1 - 2 years':'female_1_2','Female cattle > 2 years':'female_gt2',
       'Bulls for breeding':'breeding_bull','Dairy in-calf heifers':'dairy_incalf',
       'Beef in-calf heifers':'beef_incalf'}


def main():
    path=INPUTS/'reports/epa/nid/EPA_2026_NID_Ireland_1990-2024.pdf'
    before=sha256(path)
    pdf=PdfReader(path)
    cfg=json.loads((ROOT/'config/methane_factors_2026_supplied.json').read_text())
    checks=[]
    for component,page in [('enteric',187),('manure',193)]:
        text=pdf.pages[page-1].extract_text()
        lines=[' '.join(x.split()) for x in text.splitlines()]
        years=[int(v) for v in next(x for x in lines if x.startswith('1990 1995 2000')).split()]
        assert len(years)==15 and years[-1]==2024
        for label,cat in NAMES.items():
            row=next(x for x in lines if x.startswith(label+' '))
            vals=[float(v) for v in row[len(label):].split()]
            assert len(vals)==len(years),(label,page)
            for year,value in zip(years,vals):
                if year<2000:continue
                expected=cfg[component][cat][year-2000]
                checks.append(dict(pathway=component,category=cat,year=year,official_pdf_value=value,
                    imported_value=expected,difference=value-expected,pdf_page=page,printed_page=page-16))
    checked=pd.DataFrame(checks)
    assert len(checked)==286 and checked.difference.abs().max()<1e-10
    checked.to_csv(ROOT/'outputs/checks/factors_official_pdf_crosscheck.csv',index=False)
    replication=json.loads((ROOT/'outputs/checks/official_inventory_replication.json').read_text())
    assert replication['national_replication_passed']
    official=pd.read_csv(ROOT/'data/external/methane_factors_2026_official_precision.csv')
    assert len(official)==275
    # Use authoritative full precision in the newest dataset; retain earlier
    # rounded ch4p_* outputs as historical comparison columns, never overwrite.
    for comp in ['enteric','manure']:
        for cat in cfg[comp]:
            g=official.loc[official.category.eq(cat)].sort_values('year')
            assert g.year.tolist()==list(range(2000,2025))
            cfg[comp][cat]=g[comp+'_kg_ch4_head_year'].tolist()
    # Source evidence is explicit about cows; do not generalise it to every cohort.
    methodology=pdf.pages[182].extract_text()
    assert all(s in methodology.lower() for s in ['june','december','breeding cattle','average'])
    decisions={
        'inventory_source_sha256':before,'inventory_source':'EPA Ireland NID 2026',
        'source_url':cfg['reference_url'],'cow_population_evidence':{'pdf_page':183,'printed_page':167},
        'noncow_cohort_evidence':{'pdf_pages':[184,185,186],'printed_pages':[168,169,170]},
        'nfs_evidence':{'source':'0052-02_nfs_2018_2024_including_variable_listing.xlsx',
            'sheet':'Variable Listing','dairy_average':'A61:C61','cattle_average':'A67:C67','total_cattle':'A66:C66'},
        'cow_average_head_convention':'supported for national-factor proxy; not farm-specific diet/management validation',
        'duration_rule':'Do not discount NFS annual-average cows again for time on farm',
        'noncow_convention':'cohort/lifetime-derived inventory rates retained as conditional proxies',
        'remaining_mapping':'calf sex, heifer purpose, age/in-calf overlap and dairy-bull coverage',
        'kg_ch4_primary_unit':True,'gwp_selected':False,
        'estimation_scope':'economic estimation can proceed with verified price inputs; full-herd CH4 policy results remain assumption-dependent',
        'official_pdf_factor_values_checked':len(checked),
        'official_spreadsheet_factor_values_verified':550,
        'national_inventory_year_pathway_reproductions':50,
        'national_inventory_reproduction_passed':True,
        'default_conditional_scenario':'national calf sex and in-calf heifer purpose mix; explicit assumption',
        'heifer_sensitivity':'farm cow-enterprise share; national fallback where no valid cows',
        'full_herd_method':'national-inventory-consistent proxy, with explicit farm allocation and exposure assumptions'}
    write_json(ROOT/'config/emissions_method_decisions.json',decisions)
    original=pd.read_stata(ROOT/'data/processed/nfs_verified_prices_v0_5.dta',convert_categoricals=False).copy()
    mix=pd.read_csv(ROOT/'data/external/epa_national_composition_assumptions.csv')
    d=original.merge(mix,on='year',how='left',validate='many_to_one',sort=False).copy()
    def factor(cat,col):return d.year.map(dict(zip(range(2000,2025),cfg[col][cat])))
    fixed={'dairy_cows_n':'dairy_cow','cattle_cows_n':'suckler_cow',
        'male_cattle_1_2y_n':'male_1_2','female_cattle_1_2y_n':'female_1_2',
        'male_cattle_gt2y_n':'male_gt2','female_gt2_inventory_n':'female_gt2','beef_bulls_n':'breeding_bull'}
    complete=d.ch4p_counts_complete.eq(1)
    calves=d.calf_lt6m_n+d.calf_6_12m_n
    cowtotal=d.dairy_cows_n+d.cattle_cows_n
    cowshare=d.dairy_cows_n/cowtotal.where(cowtotal.gt(0))
    cowshare=cowshare.where(d.dairy_cows_n.ge(0)&d.cattle_cows_n.ge(0))
    d['incalf_cowmix_fallback']=cowshare.isna().astype('int8')
    cowshare=cowshare.fillna(d.national_incalf_dairy_share)
    for comp in ['enteric','manure','total']:
        def f(cat):
            return factor(cat,comp) if comp!='total' else factor(cat,'enteric')+factor(cat,'manure')
        base=sum(d[col]*f(cat) for col,cat in fixed.items())
        calf=pd.concat([f('male_lt1'),f('female_lt1')],axis=1)
        heifer=pd.concat([f('dairy_incalf'),f('beef_incalf')],axis=1)
        d['ch4v_'+comp+'_lo_kg']=(base+calves*calf.min(axis=1)+d.heifer_incalf_n*heifer.min(axis=1)).where(complete)
        d['ch4v_'+comp+'_hi_kg']=(base+calves*calf.max(axis=1)+d.heifer_incalf_n*heifer.max(axis=1)).where(complete)
        calf_mix=d.national_calf_male_share*f('male_lt1')+(1-d.national_calf_male_share)*f('female_lt1')
        heifer_mix=d.national_incalf_dairy_share*f('dairy_incalf')+(1-d.national_incalf_dairy_share)*f('beef_incalf')
        central=(base+calves*calf_mix+d.heifer_incalf_n*heifer_mix).where(complete)
        d['ch4v_'+comp+'_natmix_kg']=central
        assert (central[complete]>=d.loc[complete,'ch4v_'+comp+'_lo_kg']-1e-7).all()
        assert (central[complete]<=d.loc[complete,'ch4v_'+comp+'_hi_kg']+1e-7).all()
        if comp=='total':
            d['ch4v_total_cowmix_kg']=(base+calves*calf_mix+d.heifer_incalf_n*(
                cowshare*f('dairy_incalf')+(1-cowshare)*f('beef_incalf'))).where(complete)
    ok=d[['dairy_cows_n','cattle_cows_n']].notna().all(axis=1)&d[['dairy_cows_n','cattle_cows_n']].ge(0).all(axis=1)
    for comp in ['enteric','manure']:
        d['ch4_cows_'+comp+'_kg']=(d.dairy_cows_n*factor('dairy_cow',comp)
            +d.cattle_cows_n*factor('suckler_cow',comp)).where(ok)
    d['ch4_cows_total_kg']=d.ch4_cows_enteric_kg+d.ch4_cows_manure_kg
    d['ch4_cow_basis_supported']=ok.astype('int8')
    # Bounds on cow share of the conditional total are diagnostics, not uncertainty intervals.
    d['ch4_cow_share_lo']=d.ch4_cows_total_kg/d.ch4v_total_hi_kg.where(d.ch4v_total_hi_kg.gt(0))
    d['ch4_cow_share_hi']=d.ch4_cows_total_kg/d.ch4v_total_lo_kg.where(d.ch4v_total_lo_kg.gt(0))
    d['ch4_inventory_proxy_available']=complete.astype('int8')
    pd.testing.assert_frame_equal(original,d[original.columns])
    with pd.read_stata(ROOT/'data/processed/nfs_verified_prices_v0_5.dta',iterator=True,convert_categoricals=False) as r:
        labels=r.variable_labels()
    labels.update({c:'Cow CH4 national-factor proxy, kg/year; average-head convention supported'
                   for c in d if c.startswith('ch4_cows_')})
    labels['ch4_cow_basis_supported']='Nonnegative average cow counts; matching population convention, not measured CH4'
    labels.update({c:'Full-precision national inventory CH4 proxy kg/year; composition scenario'
                   for c in d if c.startswith('ch4v_')})
    d.to_stata(ROOT/'data/processed/nfs_research_inputs_v0_6.dta',write_index=False,
        version=118,variable_labels=labels,data_label='Verified CSO prices/CPI + supported cow basis + conditional noncow proxy')
    summary=[]
    for sys,g in d.loc[d.year.eq(2024)&d.ch4p_inventory_screen.eq(1)].groupby('farm_system_h'):
        summary.append(dict(farm_system_h=sys,n=len(g),mean_cow_ch4_kg=g.ch4_cows_total_kg.mean(),
            cow_share_low_mean=g.ch4_cow_share_lo.mean(),cow_share_high_mean=g.ch4_cow_share_hi.mean()))
    pd.DataFrame(summary).to_csv(ROOT/'outputs/tables/cow_component_coverage_2024.csv',index=False)
    mapping=pd.read_csv(ROOT/'config/methane_category_mapping.csv')
    mapping['cow_average_head_basis_supported']=mapping.nfs_variable.isin(['dairy_cows_n','cattle_cows_n']).astype('int8')
    mapping['review_note']='See emissions_method_decisions.json; no automatic full-herd approval'
    mapping.to_csv(ROOT/'config/methane_mapping_reviewed.csv',index=False)
    assert sha256(path)==before
    write_json(ROOT/'outputs/checks/emissions_basis_audit.json',dict(
        official_factor_values_checked=len(checked),max_difference=float(checked.difference.abs().max()),
        official_full_precision_values=550,national_replication_checks=50,national_replication_passed=True,
        cow_average_head_basis_supported=True,additional_cow_time_discount_applied=False,
        noncow_exposure_fully_resolved=False,full_farm_ghg_validated=False,
        conditional_inventory_proxy_available=True,default_composition='national shares, not observed farm shares',
        original_rows_preserved=len(d),inventory_pdf_sha256=before))
    print(f'Official PDF independently matches {len(checked)} factor values. Cow average-head basis supported; no second time discount applied.')


if __name__=='__main__':main()
