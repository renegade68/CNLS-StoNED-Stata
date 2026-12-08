* Run from examples/bank-review in a fresh Stata session. Supply a new output directory.
version 16
clear all
set more off
args out
if `"`out'"'=="" error 198
mkdir "`out'"
adopath ++ "../../ado"
import delimited "bank_residuals.csv", clear asdouble
isid id year
assert _N==135
foreach fit in stata_default stata_precise official independent {
    stoned `fit', frontier(cost) generate(bc_`fit')
    assert "`e(score_definition)'"=="bc" & e(estimate_valid)==1
    if inlist("`fit'","stata_default","stata_precise") {
        assert abs(bc_`fit'-expected_`fit'_bc)<1e-10
    }
}
tempname post
postfile `post' str16 fit int N double(mean minimum maximum max_abs_vs_public) using "`out'/table7.dta"
foreach fit in stata_default stata_precise official independent {
    quietly gen double gap=abs(bc_`fit'-bc_official)
    quietly summarize gap, meanonly
    local maxgap=r(max)
    quietly summarize bc_`fit', meanonly
    post `post' ("`fit'") (r(N)) (r(mean)) (r(min)) (r(max)) (`maxgap')
    drop gap
}
postclose `post'
keep id year bc_*
rename bc_* *
export delimited using "`out'/bank_scores.csv"
correlate stata_precise independent
gen double gap=abs(stata_precise-independent)
summarize gap, meanonly
display "Figure 4 maximum absolute difference = " %12.8g r(max)
use "`out'/table7.dta", clear
list, noobs
export delimited using "`out'/table7.csv"
do fig4_bank.do "`out'"
