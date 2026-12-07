# Verified research inputs: current status

Updated 29 October 2026. This supersedes the price and emissions-input status in the earlier v0.1-v0.4 preparation notes.

## What is now resolved

- All **25 annual CPI values (2000-2024)** match official CSO CPA01 exactly. All **105 existing real-euro columns** were rechecked against that source.
- Eleven official agricultural index series now cover every year from 2000 to 2024: milk, cattle, cattle excluding calves, calves, animal output, total agricultural output/input, feed, fertiliser, energy and veterinary prices.
- The new price panel has no missing observed-year index values. Prior-year indices are built on a complete calendar before the farm merge, so farm entrants and survey gaps do not lose publicly available past prices.
- All **550 annual bovine factor coefficients** were checked against the downloaded official EPA Annex 3.3. The latest dataset uses full spreadsheet precision; old rounded outputs remain for comparison.
- Multiplying the official animal populations by those factors reproduces **all 50 national cattle methane totals** (enteric/manure, 2000-2024) in the independently downloaded CRT tables to floating-point precision.
- Cow exposure is clarified: NFS dairy cows are 12-month averages; cattle-enterprise cows are average counts. The EPA cow factors use average populations. No second duration discount is applied.
- Python/Stata independently agree on all **275 linked index values** and the three 2024 cow-component summaries. Native checks also cover CPI conversions, price timing and methane calculations.

## Price construction and limits

The agricultural price panel is an **analyst-linked series from official CSO observations**, not a claim that CSO supplied one harmonised historical series. It uses AHA02 before 2010, AHA03 for 2010-2014, AHA04 for 2015-2019 and AHA05 from 2020. Overlap links at 2010, 2015 and 2020 put every series on 2020=100; raw values and multipliers are retained.
Different base vintages do not give identical histories after simple rescaling. The maximum linked overlap difference is 4.81%; all differences are exported for sensitivity review. This reflects source/vintage/category-weight changes and is not automatically a data error.
For five comparable inherited indices, the maximum difference after common 2015 normalisation is 2.68%. The inherited file is retained; the new sourced panel supersedes it for analysis.
CPI converts purchasing power. Agricultural indices represent price movements; feed/fertiliser constant-price expenditures are proxies, not physical quantities. The code does not deflate an account by CPI and an agricultural index in succession.
Milk/cattle price indices are sufficient for this aggregate-account preparation. Absolute EUR/litre or EUR/kg prices become necessary only if a specification needs observed product quantities or physical unit revenues, which the combined accounts do not supply.
The snapshots include revisions available when retrieved in 2026. Prior-year timing avoids using current-year prices as expectations but does not create historical real-time data vintages. Describe prospective tests as retrospective temporal validation.
National annual price levels are collinear with full year effects in a single-system equation. Do not drop year effects merely to obtain a price coefficient or claim a causal price response.

## Farm methane: an explicit operational method

**Latest method:** year-specific, full-precision national inventory factors multiplied by mapped NFS animal-category counts, in kg CH4/year. Cows have a supported average-head population convention. Non-cow rates remain national cohort-derived proxies, not individually measured farm emission rates.
The default conditional composition scenario uses that year's national calf-sex and in-calf-heifer-purpose proportions. These are **assumptions about missing farm detail**, not observed farm characteristics. Both proportions and their source are saved.
A second heifer scenario uses the farm's observed dairy/suckler cow mix, with an explicit national fallback where the farm has no valid cows. The lower/upper composition cases are retained. Agreement with national totals does not establish the missing farm compositions or eliminate exposure, feeding or management uncertainty.
The method is available for conditional theoretical policy modelling. Present results as inventory-factor estimates under stated assumptions and compare the scenarios. This is not empirical validation of farm-specific emissions.
Use `ch4v_total_natmix_kg` for the explicitly assumed national-composition scenario, `ch4v_total_cowmix_kg` for the heifer-allocation sensitivity, and `ch4v_total_lo_kg` / `ch4v_total_hi_kg` for the composition bounds. The older `ch4p_*` columns use rounded factors and are retained only as historical audit outputs.
Other livestock, N2O, energy, upstream emissions and leakage remain outside this bovine CH4 boundary. No GWP or CO2e conversion is activated by default.

## What this permits next

The missing-price and unverified-CPI gates are closed. Economic response estimation can proceed on the audited samples. Conditional methane policy calculations now have an independently reconstructed national accounting method and explicit farm-composition scenarios.
Next estimate the livestock output and adjustable-cost relationships, validate withheld-year predictions against persistence, and examine whether the proposed behavioural parameters are identifiable. Methane-factor agreement does not validate preferences or counterfactual economic elasticities.
Keep land and system fixed in the policy experiments. Compute income changes around observed FFI without adding existing supports twice; separate methane payments, allowance transfers and recycling. No farm-exit or alternative-land-use model is introduced.

## Main files

- Latest dataset: `data/processed/nfs_research_inputs_v0_6.dta` (all 25,448 rows retained).
- Verified annual prices: `data/external/annual_prices_cso_linked_2000_2024.csv`.
- Official full-precision factors: `data/external/methane_factors_2026_official_precision.csv`.
- National reconstruction: `outputs/checks/national_inventory_reconstruction.csv`.
- Farm composition assumptions: `data/external/epa_national_composition_assumptions.csv`.
- Method decisions: `config/emissions_method_decisions.json`.
- Source snapshots and hashes: `data/external/official_downloads/source_manifest.json`.
- One-command rebuild: PowerShell `& .\code\tools\run_all_preparation.ps1`. Normal reruns use cached official sources.

## Official sources

[CSO CPA01](https://data.cso.ie/table/CPA01), [CSO AHA02](https://data.cso.ie/table/AHA02), [CSO AHA03](https://data.cso.ie/table/AHA03), [CSO AHA04](https://data.cso.ie/table/AHA04), [CSO AHA05](https://data.cso.ie/table/AHA05).
[EPA 2026 National Inventory submission, Annex 3.3 and CRT tables](https://www.epa.ie/publications/monitoring--assessment/climate-change/air-emissions/irelands-national-inventory-submissions-2026.php).
NFS definitions: supplied `0052-02_nfs_2018_2024_including_variable_listing.xlsx`, Variable Listing A61:C61, A66:C68.
