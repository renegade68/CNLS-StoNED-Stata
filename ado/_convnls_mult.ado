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
    char `generate'[cnls_version] "0.5.4-mult2"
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
    ereturn local version "0.5.4-mult2"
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
// Use fitted levels at positive-coefficient knots as free coordinates.
// Inserting a slope change between two such knots adds a nonnegative tent
// of unit height, zero at every free knot. Beyond the last free knot the
// tent rises to one and stays there. These directions span the tangent cone.
real rowvector _cnls_mult_certificate(real colvector x, real colvector coef,
    real colvector f, real colvector weight, real colvector err)
{
    real colvector anchors,v,correction,normal_error,tent,idx,left,right
    real scalar k,h,a,b,j,margin,violation,interp,bound,tail,choose
    k=rows(x)
    anchors=selectindex(coef:>0)
    v=weight:*err:/f
    choose=1
    correction=J(k,1,0)
    normal_error=J(k,1,0)
    for (h=1;h<=rows(anchors);h++) {
        a=anchors[h]
        tail=(h==rows(anchors))
        if (tail) b=k
        else b=anchors[h+1]
        idx=(a::b)
        for (j=a+1;j<=b;j++) {
            if (!tail & j==b) break
            tent=J(rows(idx),1,1)
            tent[|1\j-a+1|]=(x[|a\j|]:-x[a])/(x[j]-x[a])
            if (!tail) tent[|j-a+1\b-a+1|]=(x[b]:-x[|j\b|])/(x[b]-x[j])
            // A tent is nonnegative and equals one at j. Adding the deficit
            // there repairs this inequality without spoiling any other one.
            margin=quadcross(tent,v[idx])
            correction[j]=max((0,-margin))
            if (correction[j]>correction[choose]) choose=j
        }
        if (tail) {
            normal_error[a]=normal_error[a]+sum(v[idx]+correction[idx])
        }
        else {
            // Assign each shared endpoint to the next interval.
            idx=(a::(b-1))
            left=(x[b]:-x[idx])/(x[b]-x[a])
            right=(x[idx]:-x[a])/(x[b]-x[a])
            normal_error[a]=normal_error[a]+quadcross(left,v[idx]+correction[idx])
            normal_error[b]=normal_error[b]+quadcross(right,v[idx]+correction[idx])
        }
    }
    // Balancing the corrected derivative at the anchors makes it orthogonal
    // to free directions while preserving every tent inequality. In log
    // coordinates this normal is scaled by f. Strong convexity bounds the
    // maximum log-fit error by the weighted norm of the remaining gradient.
    normal_error=f:*(normal_error-correction)
    bound=sqrt(quadcross(normal_error,1:/weight,normal_error)/min(weight))
    violation=0
    for (j=2;j<k;j++) {
        interp=((x[j+1]-x[j])/(x[j+1]-x[j-1]))*f[j-1] +
               ((x[j]-x[j-1])/(x[j+1]-x[j-1]))*f[j+1]
        violation=max((violation,ln(interp)-ln(f[j])))
    }
    if (k>1) violation=max((violation,ln(f[k-1])-ln(f[k])))
    return((bound,violation,choose))
}

// At knot j the normalized, capped ramp ramps[,j] stops rising. Nonnegative
// ramp coefficients give all monotone concave level vectors on these knots.
void _cnls_mult_fit(string scalar xv,string scalar yv,string scalar sample,string scalar out,
    real scalar tol,real scalar maxit,string scalar stats)
{
    real colvector x,y,rows_used,permutation,group,knots,weight,target,coef,f,err,active,active_cols,step,negative,trial
    real colvector slopes,levels,logfit,res,alpha,beta,dy,node_step,idx
    real matrix ramps,jac,groups,obs
    real scalar n,k,i,j,iter,center,loss,a,limit,directional
    real scalar stepcap,block,choose,delta,h,first,last,previous_slope,next_slope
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
        certificate=_cnls_mult_certificate(knots,coef,f,weight,err)
        if (hasmissing(certificate)) return
        if (certificate[1]<=tol & certificate[2]<=1e-12) break
        active_cols=selectindex(active)
        // Fit the restricted linear spline in its nodal values. Nearly
        // coincident knots still have distinct identity rows in this basis.
        jac=J(k,rows(active_cols),0)
        for (h=1;h<rows(active_cols);h++) {
            first=active_cols[h]
            last=active_cols[h+1]
            idx=(first::last)
            jac[idx,h]=(knots[last]:-knots[idx])/(knots[last]-knots[first])
            jac[idx,h+1]=(knots[idx]:-knots[first])/(knots[last]-knots[first])
        }
        first=active_cols[rows(active_cols)]
        jac[(first::k),rows(active_cols)]=J(k-first+1,1,1)
        jac=jac:/f
        node_step=qrsolve(jac:*sqrt(weight),-err:*sqrt(weight))
        if (hasmissing(node_step)) return
        choose=certificate[3]
        if (!active[choose] & min(coef[active_cols])>0 &
            max(abs(node_step:/f[active_cols]))<=max((1e-12,min((tol*.01,1e-8))))) {
            active[choose]=1
            continue
        }
        step=J(k,1,0)
        step[1]=node_step[1]
        next_slope=0
        for (h=rows(active_cols);h>=2;h--) {
            first=active_cols[h-1]
            last=active_cols[h]
            previous_slope=(node_step[h]-node_step[h-1])/(knots[last]-knots[first])
            step[last]=(knots[last]-knots[1])*(previous_slope-next_slope)
            next_slope=previous_slope
        }
        directional=quadcross(weight:*err,jac*node_step)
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
    // Differentiate the ramps directly. Differencing rounded fitted levels
    // can lose the supporting slope at nearly coincident input values.
    for (j=k;j>=2;j--) slopes[j-1]=slopes[j]+exp(center)*coef[j]/(knots[j]-knots[1])
    if (k>1) slopes[k]=slopes[k-1]
    beta=slopes[group,1]
    alpha=levels[group,1]-beta:*x
    res=y-ln(levels[group,1])
    obs=(res,levels[group,1],alpha,beta)
    if (hasmissing(obs) | missing(quadcross(res,res))) return
    st_store(rows_used,tokens(out),obs)
    st_matrix(stats,(quadcross(res,res),iter,k,certificate[1],certificate[2]))
}
end
