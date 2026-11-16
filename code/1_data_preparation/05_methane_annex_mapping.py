"""Read supplied IIR annex without editing it; build traceable mapping candidates.

National population data are context, not farm emission factors. An inventory
category match alone does not approve census factors for annual NFS exposure.
"""
from pathlib import Path
import re
import pandas as pd
from openpyxl import load_workbook
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, initialise, sha256, write_json


def main():
    initialise()
    p = ROOT / 'data/external/official_downloads/Annex-E-IE-IIR-2026.xlsx'
    before = sha256(p)
    w = load_workbook(p, read_only=True, data_only=True)
    sheets, hits, populations = [], [], []
    for s in w:
        sheets.append(dict(sheet=s.title, rows=s.max_row, columns=s.max_column))
        for row in s:
            for c in row:
                if isinstance(c.value, str) and re.search(r'methane|\bCH4\b|CH₄|enteric', c.value, re.I):
                    hits.append(dict(sheet=s.title, cell=c.coordinate, text=c.value))
    s = w['E.1(a) Animal Population']
    # Early headers are strings, later headers numeric in this supplied file.
    yearcols = {c.column: int(str(c.value).strip()) for row in s.iter_rows(min_row=1, max_row=3)
                for c in row if re.fullmatch(r'20(?:0\d|1\d|2[0-4])', str(c.value).strip())}
    assert set(yearcols.values()) == set(range(2000, 2025))
    for row in s.iter_rows(min_row=4, max_row=48):
        category = row[0].value
        if category is None:
            continue
        for column, year in yearcols.items():
            cell = row[column-1]
            numeric = isinstance(cell.value, (int, float))
            populations.append(dict(year=year, category=str(category).strip(),
                population_thousand_heads=cell.value if numeric else None,
                source_missing_code='' if numeric else str(cell.value),
                sheet=s.title, cell=cell.coordinate, source_sha256=before))
    pd.DataFrame(sheets).to_csv(ROOT/'outputs/audit/annex_e_sheet_inventory.csv', index=False)
    pd.DataFrame(populations).to_csv(ROOT/'data/external/iir2026_livestock_population_2000_2024.csv', index=False)
    mapping = [
        ('dairy_cows_n', 'Dairy cows', 'A5', 'direct_category_candidate', 'Verify annual average heads and cow-factor exposure basis'),
        ('cattle_cows_n', 'Suckler/other cows', 'A7', 'direct_category_candidate', 'Verify cattle enterprise cows equal suckler inventory category'),
        ('calf_lt6m_n + calf_6_12m_n', 'Male and female cattle under 1 year', 'A11:A12', 'split_required', 'NFS age counts do not identify sex; no silent 50:50 allocation'),
        ('male_cattle_1_2y_n', 'Male cattle 1-2 years', 'A14', 'exposure_review', 'Census/lifetime partition factors may differ from annual-average exposure'),
        ('female_cattle_1_2y_n', 'Female cattle 1-2 years', 'A15', 'exposure_and_overlap_review', 'Check whether in-calf heifers excluded from this source age group'),
        ('male_cattle_gt2y_n', 'Male cattle over 2 years', 'A17', 'exposure_review', 'Check breeding bulls excluded and annual exposure compatibility'),
        ('female_gt2_inventory_n', 'Female cattle over 2 years', 'A18', 'release_and_overlap_review', '2023+ breeding+fattening reconstruction; check cow/heifer exclusions'),
        ('heifer_incalf_n', 'Dairy and beef in-calf heifers', 'A8:A9', 'split_and_overlap_required', 'No dairy/beef split observed; do not assign by farm system alone'),
        ('beef_bulls_n', 'Bulls for breeding', 'A19', 'definition_review', 'Check whether dairy bulls also represented; do not add aggregate LU bulls'),
        ('cattle_n', 'Total cattle', 'A4', 'reconciliation_only', 'Aggregate denominator; never add again to the category sum'),
        ('lu_bovine', 'Bovine livestock units', '', 'intensity_only', 'LU are not animal heads; do not multiply by kg CH4 per head factors'),
    ]
    rows = [dict(nfs_variable=a, inventory_category=b, annex_population_cell=c,
                 mapping_status=e, unresolved_check=f, factor_approved=0)
            for a,b,c,e,f in mapping]
    pd.DataFrame(rows).to_csv(ROOT/'config/methane_category_mapping.csv', index=False)
    # Empty contract ready for verified factors, with no placeholder zero factors.
    factorpath = ROOT/'data/external/methane_factors_verified.csv'
    if not factorpath.exists():
        pd.DataFrame(columns=['year','category','enteric_kg_ch4_head_year',
            'manure_kg_ch4_head_year','exposure_basis','source_url','source_table',
            'mapping_approved']).to_csv(factorpath,index=False)
    audit = dict(source_file=str(p), source_sha256=before, source_unchanged=sha256(p)==before,
        sheets=len(sheets), methane_text_hits=hits, population_records=len(populations),
        years=[2000,2024], role='IIR air-pollutant context and activity data; not approved CH4 factors',
        methane_factors_imported=0, farm_methane_estimated=False)
    write_json(ROOT/'outputs/audit/annex_e_review.json',audit)
    w.close()
    print(f'Reviewed {len(sheets)} sheets; {len(hits)} methane/CH4/enteric text hits. '
          f'Extracted {len(populations)} national category-year context records; no farm methane calculated.')


if __name__ == '__main__':
    main()
