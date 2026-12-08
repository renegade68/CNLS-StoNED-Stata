* Figure 4. Run after replay_tables.py and pass the directory with bank_scores.csv.
version 16
clear all
set more off
args score_dir
confirm file "`score_dir'/bank_scores.csv"
import delimited using "`score_dir'/bank_scores.csv", clear asdouble
isid id year
assert _N == 135
assert inrange(stata_precise, .48, .94) & inrange(independent, .48, .94)
twoway (function y=x, range(.48 .94) lcolor(gs8) lpattern(dash)) ///
    (scatter independent stata_precise, msymbol(Oh) msize(vsmall) mcolor(black)), ///
    xtitle("Stata BC score") ytitle("Independent Python BC score") ///
    xlabel(0.5(0.1)0.9, format(%3.1f)) ylabel(0.5(0.1)0.9, format(%3.1f) angle(0)) ///
    xscale(range(.48 .94)) yscale(range(.48 .94)) aspectratio(1) ///
    legend(off) graphregion(color(white)) xsize(4.5) ysize(4.5) scheme(s1mono)
graph export "`score_dir'/fig_crossval_te.pdf", replace
graph export "`score_dir'/fig_crossval_te.eps", replace
display "Figure 4 complete. 135 matched bank-year observations."
