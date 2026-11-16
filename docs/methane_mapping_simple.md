# Simple farm methane accounting

For each accounting year:

**Bovine methane = sum of animal heads × (enteric CH4 factor + manure CH4 factor).**

The output is **kg CH4 per year**, not tonnes CO2e and not total farm GHG.
Use that year's factors. Livestock units describe stocking intensity; they do not
replace heads in an equation whose factors are kg per head.

| NFS count | Inventory factor group | Treatment in current code |
|---|---|---|
| Dairy cows | Dairy cows | Average-head convention supported; national factor proxy |
| Cattle-enterprise cows | Suckler cows | Average-head convention supported; national factor proxy |
| Male cattle 1–2 years | Male 1–2 years | Match age and sex |
| Female cattle 1–2 years | Female 1–2 years | Match age and sex; check heifer exclusions |
| Male cattle over 2 | Male over 2 | Check breeding-bull exclusion |
| Female cattle over 2 | Female over 2 | Raw count through 2022; breeding + fattening from 2023 |
| Breeding bulls | Breeding bulls | Check whether dairy bulls also covered |
| Calves under 6 months + calves 6–12 months | Male/female under 1 | Sex unknown: lower/upper composition cases |
| In-calf heifers | Dairy/beef in-calf heifers | Purpose unknown: lower/upper composition cases |
| Total cattle | None added | Reconciliation check only; never count twice |

For a simple arithmetic illustration using the supplied 2024 tables:

- Dairy cow: 120.15 + 13.01 = **133.16 kg CH4/head/year**.
- Suckler cow: 72.87 + 8.41 = **81.28 kg CH4/head/year**.
- Ten dairy cows therefore contribute **1,331.6 kg CH4** under that factor method.

The code retains enteric and manure separately, and sums the remaining covered
groups in the same way. It does not assume every animal on a dairy farm is a
dairy animal, nor silently divide calves or heifers equally between types.

The current output is a **conditional inventory-factor proxy**. The average-head
convention for cows is supported by the NFS dictionary and EPA methodology:
do not apply a second time-on-farm discount. Non-cow factors are national
cohort-derived rates applied as proxies. Farm-specific feeding, movements and
group overlap are not independently validated by a national accounting check.

For the missing farm calf-sex and heifer-purpose split, the main conditional
scenario uses the observed national proportions for that year. A heifer
sensitivity uses the farm's dairy/suckler cow mix, falling back to national
proportions where no valid cows are recorded. These are stated assumptions,
not observed farm splits. The lower/upper cases cover composition only, not
all uncertainty. This method supports theoretical policy scenarios under
those assumptions; it does not turn the estimates into measured farm emissions.

Tables 5.3–5.5 and supplied Annex 3.3.B/C are the factor/classification references.
All 550 bovine factor values for 2000–2024 have now been checked against the
official full-precision spreadsheet, and multiplying official activity by these
rates reproduces all 50 national cattle methane totals for 2000–2024.
The separate Annex E IIR workbook supplies activity/context data;
its air-pollutant emission-factor sheets were not used as methane factors.

Official publication: [EPA Ireland NID 2026](https://www.epa.ie/publications/monitoring--assessment/climate-change/air-emissions/irelands-national-inventory-submissions-2026.php).

The reviewed mapping is `config/methane_mapping_reviewed.csv`, the factors are
`data/external/methane_factors_2026_official_precision.csv`, and the latest
farm-level inputs are in `data/processed/nfs_research_inputs_v0_6.dta`.
Use `ch4v_total_natmix_kg` for the national-composition scenario and
`ch4v_total_cowmix_kg` for the alternative heifer allocation. Earlier `ch4p_*`
columns remain historical rounded-factor outputs. See `verified_research_inputs.md`.
