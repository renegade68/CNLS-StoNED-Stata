* Run from the repository root: do tests/contextci_jk2011.do
version 16
clear all
adopath ++ "ado"
set seed 1207
set obs 50
gen double x = runiform()
gen double z = rnormal()
gen double h = rnormal()
gen double y = sqrt(x) - .2*z + .3*h + .1*rnormal()
quietly convnls y if _n <= 45, inputs(x) context(z h, ci(jk2011)) level(90) init(ele)
matrix ci = e(context_ci)
matrix b = e(b)
assert e(context_ci_level)==90 & e(N)==45
assert "`e(context_ci_method)'"=="jk2011" & "`e(vce)'"=="none"
gen double w = y - (_convnls_fitted - b[1,1]*z - b[1,2]*h) if e(sample)
quietly regress w z h
local j = 0
foreach v in z h {
    local ++j
    assert abs(ci[`j',1] - _b[`v']) < 1e-4
    assert reldif(ci[`j',2],_se[`v']) < 1e-12
    assert reldif(ci[`j',3],ci[`j',1]-invnormal(.95)*_se[`v']) < 1e-12
    assert reldif(ci[`j',4],ci[`j',1]+invnormal(.95)*_se[`v']) < 1e-12
}
quietly convnls y if _n <= 45, inputs(x) context(z h, ci(kjs2015)) level(90) init(ele)
matrix kjs = e(context_ci)
assert "`e(context_ci_method)'"=="kjs2015" & e(context_ci_level)==90
quietly regress w z h if e(sample), level(90)
matrix aux = r(table)
forvalues j=1/2 {
    foreach pair in "1 1" "2 2" "3 5" "4 6" {
        gettoken col row : pair
        assert reldif(kjs[`j',`col'],aux[`row',`j']) < 1e-12
    }
}
quietly convnls y if _n <= 45, inputs(x) context(z h) init(ele)
assert "`e(context_ci_method)'"=="" & "`e(inference_status)'"=="not_validated"
quietly convnls y if _n <= 45, inputs(x) context(z h, ci(jk2011)) init(ele) vce(robust) level(90)
matrix with_robust = e(context_ci)
assert mreldif(ci, with_robust) < 1e-12
assert "`e(context_diagnostic)'"=="robust"
clonevar oldfit = _convnls_fitted
capture noisily convnls y, inputs(x) context(z h, ci(jk2011)) maxiter(1) maxcut(1)
assert _rc==430
assert _convnls_fitted==oldfit
capture noisily convnls y, inputs(x) context(z, ci(unknown))
assert _rc==198
capture noisily convnls y, inputs(x) contextci(jk2011)
assert _rc==198
capture noisily convnls y, inputs(x) context(z, ci(jk2011)) rts(crs)
assert _rc==198
display "contextci_jk2011 checks passed"
