*! Experimental scalar multiplicative CNLS, 08dec2026
program define _convnls_mult, eclass sortpreserve
    version 16
    syntax varname(numeric) [if] [in], INputs(varname numeric) CET(string) ///
        [FRONTier(string) RTS(string) GENerate(name) FITted(name) ///
         TOLerance(real 1e-7) MAXiter(integer 2000)]
    if !inlist(lower("`frontier'"), "", "production") | !inlist(lower("`rts'"), "", "vrs") {
        di as error "cet(mult) supports a monotone production frontier with VRS"
        exit 198
    }
    if missing(`tolerance') | `tolerance'<=0 | missing(`maxiter') | `maxiter'<1 error 198
    marksample touse
    markout `touse' `inputs'
    quietly count if `touse'
    local N=r(N)
    if `N'<2 error 2001
    quietly count if `touse' & `varlist'<=0
    if r(N) {
        di as error "cet(mult) requires strictly positive outcomes"
        exit 459
    }
    if "`generate'"=="" local generate _convnls_resid
    if "`fitted'"=="" local fitted _convnls_fitted
    local outputs `generate' `fitted' _convnls_alpha _convnls_beta1
    local unique : list uniq outputs
    local protected `varlist' `inputs'
    local conflicts : list outputs & protected
    if "`unique'"!="`outputs'" | "`conflicts'"!="" error 198
    foreach name of local outputs {
        capture confirm variable `name', exact
        if _rc confirm new variable `name', exact
    }
    tempvar residual level intercept slope
    tempname stats
    foreach tmp in residual level intercept slope {
        quietly gen double ``tmp''=.
    }
    mata: _cnls_mult_fit("`inputs'", "`varlist'", "`touse'", "`residual' `level' `intercept' `slope'", ///
        `tolerance', `maxiter', "`stats'")
    if missing(`stats'[1,1]) {
        di as error "multiplicative fit failed its numerical checks; outputs were not saved"
        exit 430
    }
    quietly _datasignature `residual', nonames
    local signature "`r(datasignature)'"
    foreach name of local outputs {
        capture confirm variable `name', exact
        if !_rc drop `name'
    }
    rename (`residual' `level' `intercept' `slope') (`outputs')
    label variable `generate' "CNLS log residual: log(y) - log(fitted)"
    label variable `fitted' "Multiplicative CNLS fitted level"
    label variable _convnls_alpha "Level-scale supporting line intercept"
    label variable _convnls_beta1 "Level-scale supporting slope for `inputs'"
    char `generate'[cnls_schema] "1"
    char `generate'[cnls_version] "0.5.4-mult1"
    char `generate'[cnls_converged] "1"
    char `generate'[cnls_inner_status] "1"
    char `generate'[cnls_frontier] "production"
    char `generate'[cnls_rts] "vrs"
    char `generate'[cnls_n] "`N'"
    char `generate'[cnls_stop_reason] "optimality_bound"
    char `generate'[cnls_signature] "`signature'"
    char `generate'[cnls_cet] "mult"
    ereturn post, esample(`touse') properties("")
    ereturn scalar N=`N'
    ereturn scalar rss=`stats'[1,1]
    ereturn scalar inner_iter=`stats'[1,2]
    ereturn scalar n_knots=`stats'[1,3]
    ereturn scalar logfit_error_bound=`stats'[1,4]
    ereturn scalar max_viol=`stats'[1,5]
    ereturn scalar converged=1
    ereturn local depvar "`varlist'"
    ereturn local inputs "`inputs'"
    ereturn local resid_var "`generate'"
    ereturn local fitted_var "`fitted'"
    ereturn local residual_schema "1"
    ereturn local residual_signature "`signature'"
    ereturn local version "0.5.4-mult1"
    ereturn local stop_reason "optimality_bound"
    ereturn local frontier production
    ereturn local rts vrs
    ereturn local cet mult
    ereturn local cmd convnls
    di as text "Multiplicative CNLS (production VRS), N = " as result e(N) ///
        as text "   log-residual RSS = " as result %12.7g e(rss)
end

version 16
mata:
mata set matastrict on
// The diagonal curvature of the weighted log least-squares objective bounds
// distance to the optimum by the primal-dual gap. The capped ramp at knot j
// is the only basis column with a slope change there.
real rowvector _cnls_mult_certificate(real colvector knots,
    real colvector coef, real colvector f, real colvector weight, real colvector err,
    real colvector gradient)
{
    real scalar k,j,gap,viol,ratio,avg,slack,curv,lam,bound
    real colvector station,logfit
    k=rows(knots)
    station=weight:*err
    logfit=ln(f)
    // Bound the log-fit error by strong convexity of weighted log SSE.
    // Active level constraints yield multipliers for the corresponding
    // convex log-shape inequalities. An inactive multiplier is zero.
    viol=0
    for (j=2;j<=k;j++) {
        if (j<k) {
            ratio=(knots[j+1]-knots[j])/(knots[j+1]-knots[j-1])
            avg=ratio*f[j-1]+(1-ratio)*f[j+1]
            slack=ln(avg)-logfit[j]
            curv=ratio*((knots[j]-knots[j-1])/(knots[j]-knots[1]))
        }
        else {
            avg=f[j-1]
            slack=logfit[j-1]-logfit[j]
            curv=(knots[j]-knots[j-1])/(knots[j]-knots[1])
        }
        viol=max((viol,slack))
        if (coef[j]>0 | gradient[j]<=0) continue
        if (curv<=0 | missing(curv) | missing(slack)) return((.,.))
        lam=gradient[j]*f[j]/curv
        station[j]=station[j]-lam
        if (j==k) station[j-1]=station[j-1]+lam
        else {
            station[j-1]=station[j-1]+lam*ratio*f[j-1]/avg
            station[j+1]=station[j+1]+lam*(1-ratio)*f[j+1]/avg
        }
    }
    // Only zero ramp coefficients receive multipliers, so complementarity
    // contributes zero to the gap in this parameterization.
    gap=.5*quadcross(station,1:/weight,station)
    bound=sqrt(2*gap/min(weight))
    return((bound,viol))
}

// At knot j the normalized, capped ramp ramps[,j] stops rising. Nonnegative
// ramp coefficients give all monotone concave level vectors on these knots.
void _cnls_mult_fit(string scalar xv,string scalar yv,string scalar sample,string scalar out,
    real scalar tol,real scalar maxit,string scalar stats)
{
    real colvector x,y,rows_used,permutation,group,knots,weight,target,coef,f,err,gradient,active,active_cols,step,negative,trial
    real colvector slopes,levels,logfit,res,alpha,beta,dy
    real matrix ramps,jac,groups,obs
    real scalar n,k,i,j,iter,center,loss,a,limit,directional
    real scalar stepcap,block,choose,delta
    real rowvector certificate
    st_matrix(stats,J(1,5,.))
    rows_used=selectindex(st_data(.,sample))
    x=st_data(rows_used,xv)
    y=ln(st_data(rows_used,yv))
    permutation=order(x,1)
    rows_used=rows_used[permutation]
    x=x[permutation]
    y=y[permutation]
    groups=panelsetup(x,1)
    k=rows(groups)
    n=rows(x)
    knots=x[groups[,1]]
    if (missing(knots[k]-knots[1])) return
    group=J(n,1,.)
    target=weight=J(k,1,.)
    for (j=1;j<=k;j++) {
        group[|groups[j,1]\groups[j,2]|]=J(groups[j,2]-groups[j,1]+1,1,j)
        weight[j]=(groups[j,2]-groups[j,1]+1)/n
        target[j]=mean(y[|groups[j,1]\groups[j,2]|])
    }
    center=mean(y)
    target=target:-center
    ramps=J(k,k,1)
    for (j=2;j<=k;j++) ramps[|1,j\j,j|]=(knots[|1\j|]:-knots[1])/(knots[j]-knots[1])
    if (hasmissing(ramps)) return
    coef=active=J(k,1,0)
    coef[1]=active[1]=1
    for (iter=1;iter<=maxit;iter++) {
        f=ramps*coef
        if (min(f)<=0 | hasmissing(f)) return
        logfit=ln(f)
        err=logfit-target
        loss=.5*quadcross(err,weight,err)
        gradient=quadcross(ramps,(weight:*err):/f)
        certificate=_cnls_mult_certificate(knots,coef,f,weight,err,gradient)
        if (hasmissing(certificate)) return
        if (certificate[1]<=tol & certificate[2]<=1e-12) break
        active_cols=selectindex(active)
        jac=ramps[,active_cols]:/f
        step=J(k,1,0)
        step[active_cols]=qrsolve(jac:*sqrt(weight),-err:*sqrt(weight))
        if (hasmissing(step)) return
        // Add a violating inactive ramp when the restricted fit is stationary.
        if (max(abs(gradient[active_cols]))<=max((1e-12,min((tol*.01,1e-8)))) & sum(active)<k) {
            negative=selectindex(!active :& (gradient:<0))
            if (rows(negative)) {
                choose=negative[order(gradient[negative],1)[1]]
                active[choose]=1
                continue
            }
        }
        directional=quadcross(gradient,step)
        negative=selectindex(step:<0)
        stepcap=1
        block=0
        for (i=1;i<=rows(negative);i++) {
            j=negative[i]
            limit=-coef[j]/step[j]
            if (j==1) limit=limit*.99
            if (limit<=stepcap) {
                stepcap=limit
                block=j
            }
        }
        a=stepcap
        while (1) {
            trial=coef+a*step
            if (block>1 & a==stepcap) trial[block]=0
            dy=ramps*trial
            if (min(trial)>=0 & min(dy)>0 & !hasmissing(dy)) {
                dy=ln(dy)-target
                delta=.5*quadcross(dy,weight,dy)-loss
                if (delta<=1e-4*a*directional+1e-16*max((1,loss))) break
            }
            a=a/2
            if (a<1e-15) return
        }
        coef=trial
        if (block>1 & a==stepcap) active[block]=0
    }
    if (iter>maxit) return
    levels=exp(logfit:+center)
    if (min(levels)<=0 | hasmissing(levels)) return
    if (max(abs(ln(levels)-(logfit:+center)))>min((tol,1e-10))) return
    slopes=J(k,1,0)
    for (j=1;j<k;j++) slopes[j]=(levels[j+1]-levels[j])/(knots[j+1]-knots[j])
    if (k>1) slopes[k]=slopes[k-1]
    beta=slopes[group,1]
    alpha=levels[group,1]-beta:*x
    res=y-ln(levels[group,1])
    obs=(res,levels[group,1],alpha,beta)
    if (hasmissing(obs) | missing(quadcross(res,res))) return
    st_store(rows_used,tokens(out),obs)
    st_matrix(stats,(quadcross(res,res),iter,k,certificate))
}
end
