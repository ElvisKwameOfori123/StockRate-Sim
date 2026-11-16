# Study specification: initial working decisions

## Question and scope

How can methane charges and emissions cap-and-trade induce destocking through
stocking-rate changes, and how do adjustment constraints and allocation rules
affect methane reduction, required prices and income consequences?

Core: dairy, cattle-rearing and cattle-other farms; fixed land and farm system
during the initial policy experiment. Exclude farm exit and land reallocation.
Released land capacity may be reported, but no alternative-use benefit is credited.
Methane is estimated from animal activity and documented emission factors, not
direct farm measurements. Do not reuse a full-GHG multiplier as measured emissions.

## Sequence and evidence gates

1. Prepare the full panel without dropping difficult observations. Candidate flags
   are not final estimation samples. Preserve official and harmonised systems.
2. Verify economic identities, money units and labour units. Livestock output / LU
   is not an enterprise yield unless the numerator actually measures that enterprise.
   Separate direct margin, Family Farm Income, capital stocks and capital costs.
3. Compare bovine LU / pasture and bovine LU / UAA; select a main definition only
   after validating its accounting and policy boundary. Account consistently for
   dairy replacements and other cattle. Do not convert LU to animal counts twice.
4. Document enteric and manure CH4 factors by animal category; reconcile headcounts
   and the 2023-2024 definition break before calculating emissions. Report CH4 mass
   and methane CO2e separately, with an explicit GWP convention.
5. Describe actual consecutive-year adjustment and compare persistence, discrete
   choice and continuous adjustment candidates. Hold out recent years and prevent
   leakage through economic attributes, farm means, and classification preprocessing.
   Evaluate full-history versus contemporary estimates and high-confidence labels.
6. Compare policy at equal marginal prices and matched methane outcomes. A stochastic
   choice model clears expected emissions, not necessarily realised emissions.
7. Compare retained revenue, fixed lump-sum recycling and grandfathered allocation.
   Treat effects on behaviour consistently with assumptions about liquidity/income.
8. HalfD remains conditional: scale the full applicable contraction penalty,
   including system interactions; hold expansion friction fixed. Give each friction
   pathway its own no-price reference and also show common-reference changes.
   Reduced permit prices do not establish lower total public or social costs.

## Validation and reporting

Provisional temporal holdout: 2022-2024, selected before specification tuning.
Assess levels, changes, expansion/contraction and system aggregates, against naive
persistence. Reserve separate tests for previously unseen farms. Refit the selected
model only after validation. Bootstrap at farm level where appropriate and include
generated-regressor uncertainty across stages.

Report annual and cumulative methane, LU, stocking intensity, prices, pre-transfer
and final income, transfers, revenue and heterogeneity. Use euro changes and special
treatment of zero/negative baseline income rather than misleading percentages.
State the represented population and do not repair the 2012 weight break with year
effects alone. Future scenario years and target schedules remain to be fixed.

No target result, coefficient sign, minimum fit, or cap price is prescribed.
