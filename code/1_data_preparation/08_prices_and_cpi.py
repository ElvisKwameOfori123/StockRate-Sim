"""CSO-verified CPI and explicit overlap-linked agricultural indices, 2000-2024.

This is an analyst-linked series across four official base vintages, not a claim
that CSO published the complete linked series. No interpolation or future values
enter lagged price information. Cached snapshots make runs reproducible offline.
"""
import itertools
import json
import shutil
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, INPUTS, CONFIG, initialise, read_cube, sha256, write_json

SERIES={'agri_output':'01','animal_output':'012','milk':'01221','cattle':'01211',
        'cattle_excalves':'012111','calves':'012112','agri_input':'02','feed':'026',
        'fertiliser':'023','energy':'022','veterinary':'025'}


def main():
    initialise()
    c,cm=read_cube('CPA01')
    c=c.loc[c.STATISTIC.eq('CPA01C01') & c.C01779V03424.eq('-')].copy()
    c['year']=c['TLIST(A1)'].astype(int)
    c=c.loc[c.year.between(2000,2024),['year','value']].rename(columns={'value':'cpi_cso_dec2016_100'})
    assert len(c)==25 and c.year.is_unique and c.cpi_cso_dec2016_100.gt(0).all()
    c['cpi_cso_factor_2024']=c.loc[c.year.eq(2024),'cpi_cso_dec2016_100'].item()/c.cpi_cso_dec2016_100
    # The CPI is CSO CPA01 throughout; config/official_tables/cpi_official_verification.csv records that it equals
    # the inherited IFT BioSim CPI in every year (difference 0), so that comparison is not repeated.
    cubes={}; metadata=[]; raw_rows=[]
    for code in ['AHA02','AHA03','AHA04','AHA05']:
        frame,meta=read_cube(code)
        frame['year']=frame['TLIST(A1)'].astype(int)
        assert not frame.duplicated(['year','C02818V03389']).any()
        cubes[code]=frame.set_index(['year','C02818V03389']).value
        for name,cat in SERIES.items():
            part=frame.loc[frame.C02818V03389.eq(cat)]
            raw_rows.extend(dict(year=int(r.year),series_id=name,source_id=code,raw_index=r.value)
                            for r in part.itertuples())
        metadata.append(dict(source_id=code,updated=meta['updated'],
            unit=next(iter(meta['dimension']['STATISTIC']['category']['unit'].values()))['label'],
            sha256=sha256(INPUTS/'cso/pxstat'/code/f'{code}.json'),
            url=f'https://data.cso.ie/table/{code}'))
    # New vintages take over in their base year; old vintages back-linked at that year.
    links=[]; long=[]; overlap=[]
    for name,cat in SERIES.items():
        def val(code,year):
            v=float(cubes[code].loc[(year,cat)])
            assert np.isfinite(v) and v>0,(code,year,cat)
            return v
        scale={'AHA05':100/val('AHA05',2020)}
        for old,new,anchor in [('AHA04','AHA05',2020),('AHA03','AHA04',2015),('AHA02','AHA03',2010)]:
            scale[old]=scale[new]*val(new,anchor)/val(old,anchor)
            links.append(dict(series_id=name,category_code=cat,older=old,newer=new,
                anchor_year=anchor,older_anchor=val(old,anchor),newer_anchor=val(new,anchor),
                older_multiplier=scale[old],newer_multiplier=scale[new]))
            common=sorted(set(y for y,k in cubes[old].index if k==cat) & set(y for y,k in cubes[new].index if k==cat))
            for y in common:
                overlap.append(dict(series_id=name,older=old,newer=new,year=y,
                    older_linked=val(old,y)*scale[old],newer_linked=val(new,y)*scale[new],
                    difference_pct=100*(val(old,y)*scale[old]/(val(new,y)*scale[new])-1)))
        for year in range(2000,2025):
            vintage='AHA05' if year>=2020 else 'AHA04' if year>=2015 else 'AHA03' if year>=2010 else 'AHA02'
            raw=val(vintage,year)
            long.append(dict(year=year,series_id=name,category_code=cat,source_id=vintage,
                raw_index=raw,link_multiplier=scale[vintage],value=raw*scale[vintage],
                unit='analyst-linked index, 2020=100',quality_flag='official_observation_explicit_overlap_link',
                source_url=f'https://data.cso.ie/table/{vintage}'))
    prices=pd.DataFrame(long)
    pd.DataFrame(raw_rows).to_csv(ROOT/'data/external/cso_agricultural_raw_observations.csv',index=False)
    assert len(prices)==25*len(SERIES) and not prices.duplicated(['year','series_id']).any()
    np.testing.assert_allclose(prices.loc[prices.year.eq(2020),'value'],100,atol=1e-10)
    for x in links:
        assert abs(x['older_anchor']*x['older_multiplier']-x['newer_anchor']*x['newer_multiplier'])<1e-8
    prices.to_csv(ROOT/'data/external/annual_prices_cso_linked_long.csv',index=False)
    pd.DataFrame(links).to_csv(ROOT/'outputs/checks/price_link_factors.csv',index=False)
    pd.DataFrame(overlap).to_csv(ROOT/'outputs/checks/price_vintage_overlap_differences.csv',index=False)
    annual=prices.pivot(index='year',columns='series_id',values='value').add_prefix('pidx_').reset_index()
    annual=annual.merge(c,on='year',validate='one_to_one').sort_values('year')
    # outputs/checks/inherited_prices_cso_comparison.csv (kept) compares these series with the inherited
    # IFT BioSim 2000-2017 register, which is no longer an input.
    for name in SERIES:
        # Build on complete annual calendar, before farm merge, including entrants.
        annual['lpidx_'+name]=annual['pidx_'+name].shift()
    annual['cpi_source_verified']=np.int8(1)
    annual.to_csv(ROOT/'data/external/annual_prices_cso_linked_2000_2024.csv',index=False)
    annual.to_stata(ROOT/'data/external/annual_prices_cso_linked_2000_2024.dta',write_index=False,version=118)
    source=ROOT/'data/processed/nfs_bovine_ch4_proxy_v0_4.dta'
    before=sha256(source)
    original=pd.read_stata(source,convert_categoricals=False)
    d=original.merge(annual,on='year',how='left',validate='many_to_one',sort=False).copy()
    pd.testing.assert_frame_equal(original,d[original.columns])
    np.testing.assert_allclose(d.cpi_factor_2024,d.cpi_cso_factor_2024,atol=1e-12)
    n_real=0
    for col in original:
        if col.startswith('r24_') and col[4:] in original:
            np.testing.assert_allclose(d[col],d[col[4:]]*d.cpi_cso_factor_2024,equal_nan=True,atol=1e-7)
            n_real+=1
    # Component constant-price expenditure proxies; no double CPI deflation.
    component_map={'feed':'purchased_feed_eur','fertiliser':'fert_cost_eur'}
    proxy_notes=[]
    for idx,col in component_map.items():
        if col not in d: continue
        out='cv24_'+idx+'_eur'
        base=annual.loc[annual.year.eq(2024),'pidx_'+idx].item()
        d[out]=d[col]*base/d['pidx_'+idx]
        proxy_notes.append(dict(variable=out,nominal_source=col,deflator='pidx_'+idx,
            interpretation='2024-price expenditure proxy; not physical quantity; not CPI-deflated again'))
    with pd.read_stata(source,iterator=True,convert_categoricals=False) as reader: labels=reader.variable_labels()
    for col in d:
        if col.startswith('pidx_'): labels[col]='CSO-source analyst-linked annual index 2020=100; explicit vintage splices'
        if col.startswith('lpidx_'): labels[col]='Prior-calendar-year CSO linked price index; missing only in 2000'
        if col.startswith('r24_'): labels[col]=('2024 purchasing-power EUR; CPI verified against CSO CPA01: '+col[4:])[:80]
    for row in proxy_notes: labels[row['variable']]=row['interpretation'][:80]
    d.to_stata(ROOT/'data/processed/nfs_verified_prices_v0_5.dta',write_index=False,
        version=118,variable_labels=labels,data_label='NFS + official verified CPI and explicit CSO-linked price indices')
    assert sha256(source)==before
    pd.DataFrame(proxy_notes).to_csv(ROOT/'outputs/checks/constant_price_proxy_definitions.csv',index=False)
    # Recorded check (config/official_tables): CSO CPA01 equals the inherited IFT BioSim CPI in every year.
    cpi_check=pd.read_csv(ROOT/'config/official_tables/cpi_official_verification.csv')
    pd.testing.assert_series_equal(cpi_check.cpi_cso_dec2016_100,c.cpi_cso_dec2016_100.reset_index(drop=True),check_names=False)
    shutil.copyfile(ROOT/'config/official_tables/cpi_official_verification.csv',ROOT/'outputs/checks/cpi_official_verification.csv')
    write_json(ROOT/'outputs/checks/official_prices_audit.json',dict(
        rows=len(d),years=25,agricultural_series=len(SERIES),price_values=len(prices),cpi_years_verified=25,
        max_cpi_index_difference=float(cpi_check.index_difference.abs().max()),
        existing_real_euro_columns_checked=n_real,source_unchanged=True,input_sha256=before,
        sources=metadata,cpi_source_updated=cm['updated'],
        price_status='official-source values, explicit analyst linking across base vintages',
        splice_years=[2010,2015,2020],agricultural_prices_missing_years=[],
        retrospective_vintage_caution='2026 retrieved revisions; lagged dates prevent outcome-year use but are not real-time vintage data',
        identification='national annual prices collinear with full year effects in single-system models',
        absolute_product_prices='not required for aggregate-account preparation; not acquired',
        cpi_verified=True))
    print(f'Verified all 25 CPI values; linked {len(SERIES)} official agricultural series across 25 years; checked {n_real} existing real-euro columns.')


if __name__=='__main__':main()
