* Finnish electricity firms, pyStoNED 0.7.3, pystoned/data/electricityFirms.csv
* do electricity_cost_crs.do "/path/to/CNLS-StoNED-Stata" "/path/to/electricityFirms.csv"
version 16
args root source
confirm file "`source'"
adopath ++ "`root'/ado"
preserve
import delimited using "`source'", case(lower) asdouble clear
assert _N==89 & !missing(totex,energy) & totex>0 & energy>0

* One-output cost function: total expenditure as a function of energy supplied.
convnls totex, inputs(energy) frontier(cost) cet(mult) rts(crs) fitted(costfit) generate(logeps)
assert e(converged)==1 & e(N)==89
display "Estimated cost per unit of energy = " %9.5f _convnls_beta1[1]

* Reload the saved first-stage log residual for standalone MM/BC scoring.
tempfile stage1
save "`stage1'"
ereturn clear
use "`stage1'", clear
stoned logeps, frontier(cost) fitvar(costfit) frontierhat(bestcost) generate(bc)
assert "`e(source_status)'"=="cnls_strict" & "`e(stage1_rts)'"=="crs"
assert e(estimate_valid)==1 & inrange(bc,0,1)
display "Best-practice cost per unit of energy = " %9.5f bestcost[1]/energy[1]
summarize bc
restore
