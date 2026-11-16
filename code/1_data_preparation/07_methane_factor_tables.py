"""Parse new tab-delimited annex pastes; compare all 550 bovine coefficients.

Cross-table agreement checks transcription, not independent scientific validity.
Other species remain catalogued for context; no scope expansion or invented maps.
"""
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, sha256, write_json


def main():
    sources = {
        'enteric': ROOT / 'data/external/official_downloads/IIR2026_annex_enteric_CH4_factors.txt',
        'manure': ROOT / 'data/external/official_downloads/IIR2026_annex_manure_CH4_factors.txt'}
    config = json.loads((ROOT/'config/methane_factors_2026_supplied.json').read_text())
    direct = {'dairy cows':'dairy_cow', 'beef cows (suckler cows)':'suckler_cow',
              'beef cows(suckler cows)':'suckler_cow', 'dairy heifers':'dairy_incalf',
              'beef heifers':'beef_incalf', 'bulls for breeding':'breeding_bull'}
    catalogue, checks = [], []
    for component,path in sources.items():
        before = sha256(path)
        rows = [line.split('\t') for line in path.read_text(encoding='utf-8-sig').splitlines()]
        header = next(row for row in rows if '1990' in row and '2024' in row)
        columns = {i:int(v.strip()) for i,v in enumerate(header) if re.fullmatch(r'\d{4}',v.strip())}
        sex, section = None, ''
        seen = set()
        for lineno,row in enumerate(rows,1):
            nonempty = [v.strip() for v in row if v.strip()]
            if not nonempty: continue
            label = nonempty[0]
            lower = label.lower()
            if lower in ['cattle','sheep','pigs','poultry']:
                section = lower
            if section == 'cattle' and 'female' in lower: sex = 'female'
            elif section == 'cattle' and 'male' in lower: sex = 'male'
            if len(row) <= max(columns): continue
            # Section headings and headers do not have numeric coefficient cells.
            vals = [row[i].strip() for i in columns]
            if not all(re.fullmatch(r'\d+(?:\.\d+)?|NE|NA|NO|IE',v) for v in vals): continue
            if label in ['Animal Category','1990'] or all(v.isdigit() and int(v) >= 1990 for v in vals): continue
            cat = direct.get(lower)
            if section == 'cattle' and sex and (lower.startswith('<') or lower.startswith('1 -') or lower.startswith('>')):
                cat = sex+('_lt1' if lower.startswith('<') else '_gt2' if lower.startswith('>') else '_1_2')
            for col,year in columns.items():
                if not 2000 <= year <= 2024: continue
                value = row[col].strip()
                numeric = bool(re.fullmatch(r'\d+(?:\.\d+)?',value))
                catalogue.append(dict(component=component,year=year,source_label=label,
                    mapped_bovine_category=cat or '', kg_ch4_head_year=float(value) if numeric else None,
                    missing_code='' if numeric else value, source_path=str(path),
                    source_sha256=before, source_line=lineno))
                if cat:
                    assert numeric
                    expected = config[component][cat][year-2000]
                    checks.append(dict(component=component,category=cat,year=year,
                        chapter_table_value=expected,annex_paste_value=float(value),difference=float(value)-expected))
                    seen.add((cat,year))
            # Do not carry an age/sex interpretation into other livestock.
        assert len(seen) == 275, (component,len(seen))
        assert sha256(path) == before
    c = pd.DataFrame(checks)
    assert len(c) == 550 and not c.duplicated(['component','category','year']).any()
    np.testing.assert_allclose(c.chapter_table_value,c.annex_paste_value,rtol=0,atol=1e-10)
    c.to_csv(ROOT/'outputs/audit/factor_table_crosscheck.csv',index=False)
    pd.DataFrame(catalogue).to_csv(ROOT/'data/external/annex33_factor_catalogue.csv',index=False)
    write_json(ROOT/'outputs/audit/factor_table_crosscheck.json',dict(
        checked_values=len(c),max_absolute_difference=float(c.difference.abs().max()),
        source_files={k:{'path':str(v),'sha256':sha256(v)} for k,v in sources.items()},
        status='all bovine coefficients agree between supplied chapter and annex tables',
        limitation='agreement within supplied inventory tables; not independent factor or farm-exposure validation'))
    print(f'All {len(c)} bovine factor values match the additional supplied annex tables exactly.')


if __name__ == '__main__':
    main()
