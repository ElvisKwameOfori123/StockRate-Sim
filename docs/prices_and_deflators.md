# Prices and deflators

**Execution update, 29 October 2026:** all 25 CPI values match CSO CPA01 exactly.
Eleven official-source agricultural series now cover 2000-2024 through documented
overlap links. They are merged into `nfs_research_inputs_v0_6.dta`; see
`verified_research_inputs.md`. The original inventory and acquisition plan below
records the earlier preparation state; price acquisition is now completed.

Milk and cattle prices are useful for separating market movements from farm
production changes, setting economic scenarios, and testing response sensitivity.
Absolute c/L and c/kg series are not the same as output indices. A slaughter-steer
price is a proxy for cattle-rearing returns, not automatically the correct price
for every cattle enterprise. Check calves/store-cattle coverage before selection.

Three distinct uses:

1. Agricultural output/input indices: price-volume decompositions and component
   cost scenarios where the accounts support them. Deflated expenditure is a proxy,
   not a physical quantity. An output index does not recover separate dairy output
   from total livestock output.
2. CPI: express monetary income in common purchasing-power euros. Preserve nominal
   values. The current inherited series permits provisional real-2024 copies.
3. Prospective price expectations: lagged/rolling information available at the
   decision date; construct on a complete annual calendar before merging to farms.

Do not CPI-deflate an agricultural index itself, or apply CPI and an agricultural
deflator successively to claim the same quantity measure. Keep transformations named.
An annual national price and full year indicators are collinear in a single-system
equation. Replacing year effects to obtain a price coefficient is not automatically
credible identification. Farm exposure interactions need separate justification.

## Inherited sources found

- IFT-BioSim `IFT_BioSim_Ireland_Price_Register_2000_2017.csv`: ten agricultural
  indices, IE, nominal indices labelled 2015=100; original source verification pending.
- IFT-BioSim `IFT_BioSim_CPI_2000_2024.csv`: annual CPI and real-2024 factors.

Neither IFT-BioSim file is read by the current model: the CPI is CSO CPA01 (identical in every year,
`config/official_tables/cpi_official_verification.csv`, copied to `outputs/checks/`) and the agricultural indices are CSO AHA02–AHA05.
- Hybrid `pricesadded.do`: absolute annual milk/R3 steer prices to 2020; beef
  2003/2004 explicitly estimated. Do not label this complete official 2000-2024 data.

## Required acquisition and checks

Verify official series codes and categories; obtain 2000-2024 milk, cattle, aggregate
input, feed, fertiliser and energy indices, with veterinary costs if usable. Prefer
one verified vintage or chain-link overlapping bases explicitly. Record source URL,
download date, units, base, coverage, revision and estimated-value flags. Independently
verify CPI. Absolute milk/beef prices are additional inputs where the equation needs
physical output pricing, not prerequisites for every reduced-form specification.

Official starting points checked 2026-10-29:
- https://www.cso.ie/en/statistics/agriculture/agriculturalpriceindices/
- https://www.cso.ie/en/releasesandpublications/ep/p-api/agriculturalpriceindicesdecemberandyear2024/
- https://www.cso.ie/en/releasesandpublications/ep/p-api/agriculturalpriceindicesdecemberandyear2025/

Published releases contain revisions: do not splice preliminary/final values silently.
No new external series has yet been downloaded or merged in this preparation stage.
