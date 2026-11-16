# NFS variable documentation: decisions from the supplied workbooks

Read-only review, 29 October 2026. Sources:

- `List NFS Variables Data Portal UCD V2 (1).xlsx` (NFS codebook, not distributed)
- `0052-02_nfs_2018_2024_including_variable_listing.xlsx` (NFS codebook, not distributed)

Reviewed both variable listings, coding-sheet structure, the recent workbook's
data headers and its Updates sheet. No source workbook was edited. Definitions
contain occasional apparent mistakes (the total-LU description mentions deer),
so use definitions alongside reconciliation rather than uncritically.

## Accounts available and main modelling choice

The recent workbook's data headers contain combined livestock output, direct costs
and gross margin; no separate dairy or cattle gross-output accounts appear.
Variable Listing A40:C42 defines combined accounts across dairy, cattle, sheep,
pigs and poultry; the older listing has corresponding definitions in A29:C31.
Herd inventory values and dairy/cattle subsidies are not enterprise output accounts.

Proceed with livestock output and cost response relationships at farm level,
allowing differences by dairy, cattle-rearing and cattle-other system. Examine
other livestock composition and a predominantly bovine-farm subsample. A system
label does not imply the farm produces only that commodity. Do not fabricate
enterprise splits or describe total livestock output / dairy LU as milk yield.
Check that the covered bovine adjustment can be isolated credibly; if not, narrow
the sample or interpretation before policy estimation. Extra enterprise accounts
would be optional improvements, not a question the user must resolve now.

## Income and subsidies

New Variable Listing A39:C39 / older A24:C24: farm gross output includes
non-capital grants/subsidies and inventory changes, with inter-enterprise transfers
deducted. It is not simply cash sales. Do not add total subsidies again to reported
farm gross output. The placement of individual payments within livestock output
still requires reconciliation before constructing market-only components.

Anchor incidence to observed FFI, then model changes in covered output and
adjustable costs. Hold existing supports fixed in the initial experiment unless
eligibility changes are explicitly modelled. Apply output-price shocks to the
price-exposed component, not automatically to subsidies. Account separately for
new tax payments, recycling, allowance value and trading transfers.

## Labour and capital

New A119:C119 / older A85:C85: standard man-days are calculated labour requirements
based on hectares and animal categories. A standard day is eight hours; 250 days
is one labour unit. A times-eight conversion gives required standard hours, not
observed hours worked. Because this requirement is partly constructed from animal
activity, do not automatically interpret its choice coefficient as an independently
identified leisure preference. Distinguish observed labour inputs where available.

New A37:C37 / older A90:C90: `D_INVESTMENT_IN_BUILDINGS` is an end-year valuation
based on replacement-cost methodology, despite its name. Treat as a stock valuation,
subject to construction checks, not annual investment expenditure. Keep capital
stock, depreciation, investment flows and service costs distinct. Do not transfer
the old positive capital-utility interpretation without renewed justification.

## Physical boundary and release changes

New A14:C14 / older A13:C13: pasture includes hay/silage but excludes rough grazing.
Compare pasture and UAA denominators before selecting a stocking margin.
New A66:C66: total cattle includes dairy and cattle-enterprise animals. Do not add
dairy cows to this total a second time. Reconcile non-overlapping animal categories
before methane calculations, especially the 2023-2024 break.

The Updates sheet records regrouped support payments and removal from the recent
release of family-labour value, management/investment income and labour/management/
investment income. Do not require those removed fields across the full panel or
fill them forward silently. Total subsidies and several components are rounded to
EUR100, and some capital grants to EUR500: use appropriate reconciliation tolerances.

## User requests resolved

Variable documentation is now supplied. The enterprise-output question is resolved
for this release; plan around its combined livestock accounts. No further user
input is needed to complete this review. Prices may be added later, and original
methane-factor references remain useful. Public source acquisition can be done by
the analyst rather than delegated to the user.
