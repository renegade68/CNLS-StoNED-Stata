* Run from the repository root: do tests/contextci_coverage.do
version 16
clear all
adopath ++ "ado"
set seed 20261207
tempfile draws
tempname receipt
postfile `receipt' double(rho rep rc lo hi estimate se) using `draws'
foreach rho in 0 .5 .8 {
    forvalues rep = 1/100 {
        clear
        quietly set obs 40
        quietly gen double x = runiform()
        quietly gen double z = `rho'*sqrt(12)*(x-.5)+sqrt(1-`rho'^2)*rnormal()
        quietly gen double y = sqrt(x)-.2*z+.15*rnormal()
        capture quietly convnls y, inputs(x) context(z) contextci(jk2011) init(ele)
        local rc = _rc
        if `rc'==0 {
            matrix c = e(context_ci)
            post `receipt' (`rho') (`rep') (0) (c[1,3]) (c[1,4]) (c[1,1]) (c[1,2])
        }
        else post `receipt' (`rho') (`rep') (`rc') (.) (.) (.) (.)
    }
}
postclose `receipt'
use `draws', clear
isid rho rep
assert _N==300
gen covered = inrange(-.2,lo,hi) if rc==0
collapse (count) valid=covered (mean) coverage=covered se (sd) sd=estimate, by(rho)
assert valid>0
list, clean
