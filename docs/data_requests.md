# Data requests and input checklist

**Current update:** CPI verification and acquisition of 11 explicitly linked
agricultural indices for 2000-2024 are complete. Official full-precision methane
factors and 50 national inventory reproductions are complete. No new price or
factor files are requested from the user. Farm-composition assumptions are
recorded in `verified_research_inputs.md`; remaining work is modelling/validation.
The inventory below also records older preparation states.

No new data is needed to preserve the prepared panel or finish the project plan.
Do not manually edit prices into the prepared Stata data. Keep supplied source
files under `data/external/` and their original names/metadata.

## Already available

| Input | Availability | Remaining check |
|---|---|---|
| NFS farm-year panel 2000-2024 | Present, prepared | Native Stata and substantive definition audits |
| System harmonisation documentation | Present | Sensitivity to historical labels and training leakage |
| IFT naming register | Present, reused | Review units/names for newer fields |
| Annual CPI 2000-2024 | Present | Independent official-source reproduction |
| Ten agricultural indices 2000-2017 | Present | Verify sources/linking and extend to 2024 |
| Historical absolute milk/beef series | Located in old code/data | Units, suitability, estimates and recent coverage |
| Animal categories and LU | Present | Missingness, overlap and 2023-2024 break |
| Old methane constants and NIR2023 | Located; source tables reviewed | Activity compatibility and newer-vintage reconciliation |
| 2026 Tables 5.3-5.5 and Annex 3.3.B/C | Supplied; annual coefficients imported; 550 bovine values match | Exposure/category approval; no repeat request for factors |
| Annex-E-IE-IIR-2026.xlsx | Reviewed; national livestock context extracted | Context only; its NFR factors are not CH4 factors |
| NFS Sustainability Report2024 and three modelling references | Supplied and relevant sections reviewed | Apply methods to available extract rather than copy assumptions |
| Original NFS dictionaries and release Updates sheet | Supplied and reviewed 2026-10-29 | Reconcile definitions to accounts; see variable_definition_findings.md |

## Highest-value information from the user

The supplied workbooks resolve the earlier enterprise-account question: use the
available combined livestock accounts and estimate system-specific responses.
Separate enterprise accounts would be an optional future enhancement, not a
prerequisite or a technical question the user must answer. Variable dictionaries
and release notes have now been supplied and reviewed.

The user has supplied NIR2023 and the earlier methodological references. Source
provenance is partly resolved; the remaining factor/activity checks are analyst
work, not another request for the same files. EPA's2026 submission covering1990-2024
has been located publicly. The supplied annual chapter/annex coefficients are now
imported and cross-checked. No further factor table is requested. See
`model_foundation_status.md` and `methane_mapping_simple.md` for executed work and
the remaining category/exposure checks.

## Prices to add when convenient

An official source export with metadata is preferable to a manually typed series.
Supply whatever years exist; we will identify gaps. A complete 2000-2024 table is
the eventual requirement for full-history price-dependent specifications.

| Series | Purpose | Priority |
|---|---|---|
| Milk output index | Price-adjusted output and milk-price scenarios | Core |
| Cattle output index; category detail if available | Cattle economics and scenarios | Core |
| Aggregate agricultural input index | Broad cost sensitivity | Core |
| Feed, fertiliser and energy indices | Component cost movements | Core where accounts support it |
| Annual CPI | Common-euro income | Verify existing series |
| Absolute milk price, c/L or EUR/L | Physical product-pricing equations | Conditional on quantities/specification |
| Absolute beef/store-cattle/calf prices | Product-specific economic equations | Conditional on enterprise and data |
| Veterinary/other cost indices | More detailed cost scenarios | Optional |

We can obtain public official price series later; the user need not supply data
already available from public sources. Do not supply banking or account credentials.
No need for 2025/2026 farm microdata to use the existing 2000-2024 panel.

## Before policy simulation, choose together

- Baseline year/reference population and simulation horizon.
- Illustrative methane prices and annual covered-emissions reduction targets.
- Which fiscal/allocation comparisons belong in the main paper.

These are study-design choices, not missing raw-data files. Technical adoption,
farm exit, rental-market data and spatial land-conversion data are not requested
for the current scope.
