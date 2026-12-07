* Read existing six CRE and FE models. No new estimation.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
clear all
set more off
args root
if `"`root'"'=="" local root "."
capture log close _all
log using "`root'/logs/stata/04_cre_coefficients.log", text replace
tempname cp vp ip
tempfile coefs covars intervals
postfile `cp' str6 system str8 target str10 form str3 estimator str32 parameter double coefficient se using "`coefs'", replace
postfile `vp' str6 system str8 target str3 estimator str32 parameter1 str32 parameter2 double covariance using "`covars'", replace
postfile `ip' str6 system str8 target str10 form str3 estimator str8 location double sr elasticity se ci_lo ci_hi df using "`intervals'", replace
foreach system in SO1 SO2A SO2B {
 foreach target in output cost {
  local form linear
  if "`system'"=="SO1" | ("`system'"=="SO2A" & "`target'"=="output") local form quadratic
  use "`root'/data/processed/nfs_stage1_review.dta", clear
  keep if farm_system_h=="`system'" & s1_a==1
  bysort farm_id: keep if _N>=2
  quietly summarize econ_ln_sr, detail
  local lo=r(p1)
  local hi=r(p99)
  local p10=r(p10)
  local p50=r(p50)
  local p90=r(p90)
  foreach estimator in FE CRE {
   estimates use "`root'/outputs/models/compare_`system'_`target'_`estimator'.ster"
   local prefix
   if "`estimator'"=="CRE" local prefix "xit_vars:"
   local pars econ_ln_sr econ_ln_pasture econ_asinh_other
   if "`form'"=="quadratic" local pars `pars' econ_ln_sr2
   matrix VV=e(V)
   foreach par of local pars {
    local full `prefix'`par'
    post `cp' ("`system'") ("`target'") ("`form'") ("`estimator'") ("`par'") (_b[`full']) (_se[`full'])
    local j=colnumb(VV,"`full'")
    assert `j'<.
    foreach par2 of local pars {
     local full2 `prefix'`par2'
     local k=colnumb(VV,"`full2'")
     post `vp' ("`system'") ("`target'") ("`estimator'") ("`par'") ("`par2'") (VV[`j',`k'])
    }
   }
   foreach q in 10 50 90 {
    local z=`p`q''
    if "`form'"=="quadratic" quietly lincom _b[`prefix'econ_ln_sr] + (2*`z')*_b[`prefix'econ_ln_sr2]
    else quietly lincom _b[`prefix'econ_ln_sr]
    post `ip' ("`system'") ("`target'") ("`form'") ("`estimator'") ("p`q'") (exp(`z')) (r(estimate)) (r(se)) (r(lb)) (r(ub)) (r(df))
   }
   forvalues j=0/40 {
    local z=`lo'+(`hi'-`lo')*`j'/40
    if "`form'"=="quadratic" quietly lincom _b[`prefix'econ_ln_sr] + (2*`z')*_b[`prefix'econ_ln_sr2]
    else quietly lincom _b[`prefix'econ_ln_sr]
    post `ip' ("`system'") ("`target'") ("`form'") ("`estimator'") ("curve") (exp(`z')) (r(estimate)) (r(se)) (r(lb)) (r(ub)) (r(df))
   }
  }
 }
}
postclose `cp'
postclose `vp'
postclose `ip'
use "`coefs'", clear
export delimited using "`root'/outputs/stage1_review/CRE_FE_native_coefficients.csv", replace
use "`covars'", clear
export delimited using "`root'/outputs/stage1_review/CRE_FE_native_covariances.csv", replace
use "`intervals'", clear
export delimited using "`root'/outputs/stage1_review/CRE_FE_native_intervals.csv", replace
display as result "STAGE1_CRE_PROVENANCE_COMPLETED"
log close
