* From a fresh Stata session:
* do electricity_ddf_qle.do "/path/to/CNLS-StoNED-Stata" "/path/to/electricityFirms.csv"
* Input: electricityFirms.csv shipped with pyStoNED 0.7.3, in its original order.
version 16
args root source
confirm file "`source'"
adopath ++ "`root'/ado"
preserve
import delimited using "`source'", case(lower) asdouble clear
assert _N==89
gen int row_id=_n
assert customers==24 if row_id==29
foreach var in opex capex energy customers {
    assert !missing(`var') & `var'>0
    quietly summarize `var', meanonly
    gen double s_`var'=`var'/r(mean)
}
cnlsddf, inputs(s_opex s_capex) outputs(s_energy s_customers) gx(0 0) gy(1 1) ///
    distance(d) residual(eps) tolerance(.001)
assert e(converged)==1 & e(N)==89
stonedddf, implementation(legacy) method(qle) generate(q) targets(t) noiseadjusted(n)
assert r(converged)==1 & r(boundary)==0
assert r(noise_negative)==1 & r(target_negative)==0
assert n_negative==(row_id==29) & t_negative==0
assert abs(t_y1-n_y1-q_u)<1e-12 & abs(t_y2-n_y2-q_u)<1e-12
quietly summarize customers, meanonly
gen double target_customers=t_y2*r(mean)
list row_id customers s_customers n_y2 t_y2 target_customers if row_id==29, noobs
restore
