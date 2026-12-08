*! Experimental scalar multiplicative CNLS, 08dec2026
program define _convnls_mult, eclass sortpreserve
    version 16
    syntax varname(numeric) [if] [in], INputs(varlist numeric min=1 max=2) CET(string) ///
        [FRONTier(string) RTS(string) GENerate(name) FITted(name) ///
         TOLerance(real 1e-7) MAXiter(integer 2000)]
    local m : word count `inputs'
    local rts=lower("`rts'")
    if "`rts'"=="" local rts vrs
    local frontier=lower("`frontier'")
    if "`frontier'"=="" local frontier production
    if !inlist("`frontier'", "production", "cost") | !inlist("`rts'", "vrs", "crs") error 198
    if "`frontier'"=="cost" & `m'!=1 {
        di as error "multiplicative cost CNLS requires one input"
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
    if "`rts'"=="crs" {
        foreach input of local inputs {
            quietly count if `touse' & `input'<=0
            if r(N) {
                di as error "cet(mult) with rts(crs) requires strictly positive inputs"
                exit 459
            }
        }
    }
    if "`generate'"=="" local generate _convnls_resid
    if "`fitted'"=="" local fitted _convnls_fitted
    local distinct : list uniq inputs
    if "`distinct'"!="`inputs'" error 198
    local outputs `generate' `fitted' _convnls_alpha _convnls_beta1
    if `m'==2 local outputs `outputs' _convnls_beta2
    local unique : list uniq outputs
    local protected `varlist' `inputs'
    local conflicts : list outputs & protected
    if "`unique'"!="`outputs'" | "`conflicts'"!="" error 198
    foreach name of local outputs {
        capture confirm variable `name', exact
        if _rc confirm new variable `name', exact
    }
    tempvar residual level intercept slope second_slope
    tempname stats
    local temporary `residual' `level' `intercept' `slope'
    local solver _cnls_mult_fit
    local version 0.5.4-mult2
    if "`frontier'"=="cost" & "`rts'"=="vrs" {
        local solver _cnls_mult_cost_vrs
        local version 0.5.4-mult1costvrs
    }
    if `m'==2 {
        local temporary `temporary' `second_slope'
        local solver _cnls_mult_fit2
        local version 0.5.4-mult2x
        if "`rts'"=="crs" {
            local solver _cnls_mult_crs2
            local version 0.5.4-mult2crs
        }
    }
    foreach tmp of local temporary {
        quietly gen double `tmp'=.
    }
    local stop_reason optimality_bound
    if "`rts'"=="crs" & `m'==1 {
        local version 0.5.4-mult1crs
        local stop_reason closed_form
        mata: _cnls_mult_crs("`inputs'", "`varlist'", "`touse'", "`temporary'", `tolerance', "`stats'")
    }
    else mata: `solver'("`inputs'", "`varlist'", "`touse'", "`temporary'", ///
        `tolerance', `maxiter', "`stats'")
    if missing(`stats'[1,1]) {
        if `m'==2 & `stats'[1,2]==`maxiter' {
            di as error "multiplicative fit reached maxiter() with log-fit error bound " %10.3g `stats'[1,4]
        }
        di as error "multiplicative fit failed its numerical checks; outputs were not saved"
        exit 430
    }
    quietly _datasignature `residual', nonames
    local signature "`r(datasignature)'"
    quietly _convnls_pairsig `residual' `level'
    local pair_signature "`r(signature)'"
    foreach name of local outputs {
        capture confirm variable `name', exact
        if !_rc drop `name'
    }
    rename (`temporary') (`outputs')
    label variable `generate' "CNLS log residual: log(y) - log(fitted)"
    label variable `fitted' "Multiplicative CNLS fitted level"
    label variable _convnls_alpha "Level-scale supporting line intercept"
    forvalues j=1/`m' {
        local input : word `j' of `inputs'
        label variable _convnls_beta`j' "Level-scale supporting slope for `input'"
    }
    char `generate'[cnls_schema] "1"
    char `generate'[cnls_version] "`version'"
    char `generate'[cnls_converged] "1"
    char `generate'[cnls_inner_status] "1"
    char `generate'[cnls_frontier] "`frontier'"
    char `generate'[cnls_rts] "`rts'"
    char `generate'[cnls_n] "`N'"
    char `generate'[cnls_stop_reason] "`stop_reason'"
    char `generate'[cnls_signature] "`signature'"
    char `generate'[cnls_pair_signature] "`pair_signature'"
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
    ereturn local version "`version'"
    ereturn local stop_reason "`stop_reason'"
    ereturn local frontier "`frontier'"
    ereturn local rts "`rts'"
    ereturn local cet mult
    ereturn local cmd convnls
    local scale=upper("`rts'")
    di as text "Multiplicative CNLS (`frontier' `scale'), N = " as result e(N) ///
        as text "   log-residual RSS = " as result %12.7g e(rss)
end

version 16
mata:
mata set matastrict on
// On the positive input ray, homogeneity gives f(x)=beta*x. Least
// squares in log levels fits one common intercept to log(y)-log(x).
void _cnls_mult_crs(string scalar xv,string scalar yv,string scalar sample,
    string scalar out,real scalar tol,string scalar stats)
{
    real colvector ix,x,logy,logx,level,res
    real scalar b,beta,bound,rss,n
    st_matrix(stats,J(1,5,.))
    ix=selectindex(st_data(.,sample))
    x=st_data(ix,xv)
    logx=ln(x)
    logy=ln(st_data(ix,yv))
    b=mean(logy-logx)
    beta=exp(b)
    if (missing(beta) | beta<=0) return
    level=beta*x
    if (hasmissing(level) | min(level)<=0) return
    bound=max(abs((ln(level)-logx):-b))
    if (missing(bound) | bound>tol) return
    res=logy-ln(level)
    rss=quadcross(res,res)
    if (missing(rss)) return
    n=rows(ix)
    st_store(ix,tokens(out),(res,level,J(n,1,0),J(n,1,beta)))
    st_matrix(stats,(rss,0,rows(uniqrows(sort(x,1))),bound,0))
}

// Weighted projection of the site log means onto nondecreasing sequences.
real colvector _cmcost_isotonic(real colvector target,real colvector w)
{
    real colvector value,mass,last
    real scalar i,b,first,total
    value=mass=last=J(rows(w),1,0)
    b=0
    for (i=1;i<=rows(w);i++) {
        b++
        value[b]=target[i]
        mass[b]=w[i]
        last[b]=i
        while (b>1) {
            if (value[b-1]<=value[b]) break
            total=mass[b-1]+mass[b]
            value[b-1]=value[b-1]+(value[b]-value[b-1])*mass[b]/total
            mass[b-1]=total
            last[b-1]=i
            b--
        }
    }
    first=1
    for (i=1;i<=b;i++) {
        mass[|first\last[i]|]=J(last[i]-first+1,1,value[i])
        first=last[i]+1
    }
    return(mass)
}

// Convex nondecreasing levels are an intercept and nonnegative rising hinges.
// Normalize at the largest input; repeated sites contribute their full weight.
void _cnls_mult_cost_vrs(string scalar xv,string scalar yv,string scalar sample,
    string scalar out,real scalar tol,real scalar maxit,string scalar stats)
{
    real colvector ix,x,y,knots,group,w,target,coef,f,err,grad,dual,free,step,trial
    real colvector hi,lo,radius,slopes,level,beta,alpha,res,active,projected
    real colvector iso,upper,lower
    real scalar iso_loss,excess,roundoff,multiplier,span,factor
    real colvector growth,curvature,logscale
    real matrix groups,H,Jw,obs
    real scalar k,j,iter,center,loss,bound,m,rate,block,limit,choose,slope,viol
    st_matrix(stats,J(1,5,.))
    ix=selectindex(st_data(.,sample))
    ix=ix[order(st_data(ix,xv),1)]
    x=st_data(ix,xv)
    y=ln(st_data(ix,yv))
    groups=panelsetup(x,1)
    knots=x[groups[,1]]
    k=rows(knots)
    group=J(rows(x),1,.)
    target=w=J(k,1,.)
    for (j=1;j<=k;j++) {
        w[j]=groups[j,2]-groups[j,1]+1
        group[|groups[j,1]\groups[j,2]|]=J(w[j],1,j)
        target[j]=mean(y[|groups[j,1]\groups[j,2]|])
    }
    center=mean(y)
    target=target:-center
    H=J(k,k,0)
    H[,1]=J(k,1,1)
    for (j=2;j<=k;j++) {
        H[|j,j\k,j|]=(knots[|j\k|]:-knots[j-1])/(knots[k]-knots[j-1])
    }
    if (hasmissing(H)) return
    iso=_cmcost_isotonic(target,w)
    iso_loss=.5*quadcross(iso-target,w,iso-target)
    roundoff=64*epsilon(1)*k*(1+quadcross(target,w,target))
    coef=active=J(k,1,0)
    coef[1]=active[1]=1
    for (iter=1;iter<=maxit;iter++) {
        f=H*coef
        err=ln(f)-target
        loss=.5*quadcross(err,w,err)
        if (missing(loss)) return
        // The unconstrained site means give a lower bound on attainable loss.
        radius=sqrt(2*loss:/w)
        bound=max(radius)+max(abs(err))
        grad=w:*err:/f
        dual=H'*grad
        // On the loss sublevel, every optimal level is in [lo,hi].
        // If the diagonal Hessian is positive there, its minimum m bounds
        // distance to any global optimum using a feasible cone normal.
        upper=target+radius
        lower=target-radius
        if (max(radius)>=1) {
            // Projection inequality: every feasible log vector in the
            // current sublevel is within squared weighted distance
            // 2*(loss-iso_loss) of the isotonic projection.
            excess=max((0,loss-iso_loss))+roundoff
            radius=sqrt(2*excess:/w)
            upper=rowmin((upper,iso+radius))
            lower=rowmax((lower,iso-radius))
            // A feasible log fit is ordered even inside a projection pool.
            for (j=k-1;j>=1;j--) upper[j]=min((upper[j],upper[j+1]))
            for (j=2;j<=k;j++) lower[j]=max((lower[j],lower[j-1]))
        }
        if (bound>tol) {
            lo=exp(lower)
            hi=exp(upper)
            m=min(w:*(1:-(upper-target)):/(hi:^2))
            factor=.
            if (m>0 & m<. & min(lo)>0 & !hasmissing(hi)) factor=2/m/min(lo)

            // For d=log(opt/f), the loss beyond its level tangent is
            // w*(d^2/2-err*(exp(d)-1-d)). Convexity of exp(t*d) in t
            // bounds its weighted integral remainder by d^2*(2+growth)/6.
            growth=exp(rowmax((upper-ln(f),J(k,1,0))))
            curvature=w:*(1:-rowmax((err,J(k,1,0))):*((2:+growth)/3))
            logscale=J(k,1,.)
            if (!hasmissing(curvature) & min(curvature)>0 & !hasmissing(growth)) {
                // |opt-f| <= |d|*f*(1+growth)/2. Apply Cauchy-Schwarz
                // in the diagonal log-curvature norm and convert to max |d|.
                logscale=f:*(1:+growth):/sqrt(curvature):/sqrt(min(curvature))
            }
            if (factor<. | !hasmissing(logscale)) {
                projected=dual:*(coef:==0):*(dual:>0)
                // Convert nonnegative hinge multipliers to a normal in level
                // coordinates using adjacent slope differences (H inverse).
                res=grad
                res[1]=res[1]-projected[1]
                for (j=2;j<=k;j++) {
                    if (projected[j]==0) continue
                    slope=projected[j]*(knots[k]-knots[j-1])
                    res[j]=res[j]-slope/(knots[j]-knots[j-1])
                    res[j-1]=res[j-1]+slope/(knots[j]-knots[j-1])
                    if (j>2) {
                        res[j-1]=res[j-1]+slope/(knots[j-1]-knots[j-2])
                        res[j-2]=res[j-2]-slope/(knots[j-1]-knots[j-2])
                    }
                }
                if (!hasmissing(res)) {
                    bound=min((bound,factor*sqrt(quadcross(res,res))))
                    if (!hasmissing(logscale)) bound=min((bound,norm(res:*logscale,2)))
                }
                if (bound>tol) {
                    // A straight segment gives a complementary normal with
                    // three entries: the two interpolation weights and -1.
                    // Construct it directly to avoid differencing nearly
                    // equal accumulated multipliers at clustered knots.
                    res=grad
                    for (j=2;j<k;j++) {
                        if (coef[j+1]!=0 | res[j]>=0) continue
                        multiplier=-res[j]
                        span=knots[j+1]-knots[j-1]
                        res[j-1]=res[j-1]-multiplier*((knots[j+1]-knots[j])/span)
                        res[j+1]=res[j+1]-multiplier*((knots[j]-knots[j-1])/span)
                        res[j]=0
                    }
                    if (!hasmissing(res)) {
                        bound=min((bound,factor*sqrt(quadcross(res,res))))
                        if (!hasmissing(logscale)) bound=min((bound,norm(res:*logscale,2)))
                    }
                }
            }
        }
        if (bound<=tol) break
        free=selectindex(active)
        Jw=H[,free]:/f:*sqrt(w)
        step=J(k,1,0)
        step[free]=qrsolve(Jw,-err:*sqrt(w))
        if (hasmissing(step)) return
        choose=0
        for (j=2;j<=k;j++) {
            if (!active[j] & dual[j]<0) {
                if (!choose) choose=j
                else if (dual[j]<dual[choose]) choose=j
            }
        }
        if (max(abs(H*step:/f))<max((1e-12,min((tol*.01,1e-8))))) {
            if (choose) {
                active[choose]=1
                continue
            }
            if (max(abs(H*step:/f))<1e-15) return
        }
        rate=1
        block=0
        for (j=1;j<=k;j++) {
            if (step[j]>=0) continue
            limit=-coef[j]/step[j]
            if (j==1) limit=limit*.99
            if (limit<=rate) {
                rate=limit
                block=j
            }
        }
        limit=rate
        slope=quadcross(dual,step)
        while (1) {
            trial=coef+rate*step
            if (block>1 & rate==limit) trial[block]=0
            if (min(trial)>=0 & trial[1]>0) {
                // Compare loss increments directly when fitted levels barely
                // move. Subtracting total losses can erase the whole decrease.
                res=(H*(trial-coef)):/f
                if (min(res)<-.5 | hasmissing(res)) res=ln(H*trial)-ln(f)
                else res=ln1p(res)
                if (quadcross(res,w,err+.5*res)<=1e-4*rate*slope) break
            }
            rate=rate/2
            if (rate<1e-15) return
        }
        coef=trial
        if (block>1 & rate==limit) active[block]=0
    }
    if (iter>maxit) return
    level=exp(ln(f):+center)
    if (hasmissing(level) | min(level)<=0) return
    slopes=J(k,1,0)
    slope=0
    for (j=2;j<=k;j++) {
        slope=slope+(coef[j]/(knots[k]-knots[j-1]))*exp(center)
        slopes[j-1]=slope
    }
    slopes[k]=slope
    alpha=level-slopes:*knots
    if (hasmissing(alpha) | hasmissing(slopes)) return
    // A cost support lies below all fitted levels, touching at its own site.
    viol=0
    for (j=1;j<=k;j++) {
        res=(alpha[j]:+slopes[j]*knots):/level
        if (hasmissing(res)) return
        viol=max((viol,max(res):-1,abs(res[j]-1)))
    }
    if (viol>1e-12 | hasmissing(ln(level))) return
    bound=bound+max(abs(ln(level)-(ln(f):+center)))
    if (bound>tol) return
    beta=slopes[group,1]
    res=y-ln(level[group,1])
    obs=(res,level[group,1],alpha[group,1],beta)
    if (hasmissing(obs) | missing(quadcross(res,res))) return
    st_store(ix,tokens(out),obs)
    st_matrix(stats,(quadcross(res,res),iter,k,bound,viol))
}

// The three columns hold coefficients at offsets -1, 0, +1 from idx.
// Expand only for the rank-handling fallback.
real colvector _cmcrs_dense_qr(real matrix band,real colvector idx,
    real colvector w,real colvector normal)
{
    real matrix design
    real scalar j,h,i
    design=J(rows(w),rows(idx),0)
    for (j=1;j<=rows(idx);j++) {
        for (h=-1;h<=1;h++) {
            i=idx[j]+h
            if (i>=1 & i<=rows(w)) design[i,j]=band[j,h+2]/sqrt(w[i])
        }
    }
    return(qrsolve(design,-normal:/sqrt(w)))
}

real colvector _cmcrs_residual(real matrix band,real colvector idx,
    real colvector lambda,real colvector normal)
{
    real scalar h,k
    real colvector r,sites
    k=rows(normal)
    r=0 \ normal \ 0
    for (h=1;h<=3;h++) {
        sites=idx:+(h-1)
        r[sites]=r[sites]+band[,h]:*lambda
    }
    return(r[|2\k+1|])
}

// Insert weighted observation rows into a QR factor with two
// superdiagonals. Column j is supported only at knot idx[j] and its
// neighbors. Earlier rows cannot introduce a column past the current row's
// rightmost knot, even after constraints have been dropped.
real colvector _cmcrs_qr(real matrix band,real colvector idx,real colvector w,
    real colvector normal)
{
    real scalar k,m,i,j,first,last,h,z,radius,cs,sn,rhs,tmp,offset
    real matrix R
    real rowvector work
    real colvector b,scale
    k=rows(w)
    m=rows(idx)
    if (m==k) return(_cmcrs_dense_qr(band,idx,w,normal))
    R=J(m,3,0)
    b=J(m,1,0)
    scale=1:/sqrt(w)
    first=1
    last=0
    for (i=1;i<=k;i++) {
        while (first<=m) {
            if (idx[first]>=i-1) break
            first++
        }
        while (last<m) {
            if (idx[last+1]>i+1) break
            last++
        }
        if (last<first) continue
        work=J(1,last-first+1,0)
        for (j=first;j<=last;j++) work[j-first+1]=band[j,i-idx[j]+2]*scale[i]
        rhs=-normal[i]*scale[i]
        for (j=first;j<=last;j++) {
            offset=j-first+1
            z=work[offset]
            if (z==0) continue
            radius=sqrt(R[j,1]^2+z^2)
            cs=R[j,1]/radius
            sn=z/radius
            R[j,1]=radius
            for (h=1;h<=last-j;h++) {
                tmp=work[offset+h]
                work[offset+h]=cs*tmp-sn*R[j,h+1]
                R[j,h+1]=cs*R[j,h+1]+sn*tmp
            }
            tmp=b[j]
            b[j]=cs*tmp+sn*rhs
            rhs=cs*rhs-sn*tmp
        }
    }
    // Nearly dependent constraints need the rank handling of dense QR.
    if (min(R[,1])<=sqrt(epsilon(1))*max(R[,1]) | hasmissing(R))
        return(_cmcrs_dense_qr(band,idx,w,normal))
    for (j=m;j>=1;j--) {
        for (h=1;h<=min((2,m-j));h++) b[j]=b[j]-R[j,h+1]*b[j+h]
        b[j]=b[j]/R[j,1]
    }
    return(b)
}

// The log-knot constraints are convex: first-segment intercept >= 0,
// concavity at interior knots, and final-segment slope >= 0. Any
// nonnegative multipliers give a strong-convexity error certificate.
real scalar _cmcrs_bound(real colvector t,real colvector f,real colvector c,
    real colvector err,real colvector w,real scalar refit,real scalar tol,
    real colvector base_lambda)
{
    real scalar k,i,j,left,right,v,comp
    real colvector normal,idx,lambda,slack,keep,residual
    real matrix band
    k=rows(t)
    normal=w:*err
    comp=0
    idx=selectindex(c:==0)
    // A fitted bend can move between nearly coincident sites. Interior
    // constraints with nonzero slack still certify the fit through comp.
    if (refit==2 & k>2) idx=(2::(k-1))
    if (k>1 & length(idx)) {
        band=J(rows(idx),3,0)
        slack=J(rows(idx),1,0)
        for (j=1;j<=rows(idx);j++) {
            i=idx[j]
            if (i==1) {
                band[j,2]=-1
                band[j,3]=1
            }
            else if (i==k) {
                band[j,1]=1
                band[j,2]=-1
            }
            else {
                left=(t[i+1]-t[i])/(t[i+1]-t[i-1])*f[i-1]
                right=(t[i]-t[i-1])/(t[i+1]-t[i-1])*f[i+1]
                v=left+right
                band[j,1]=left/v
                band[j,2]=-1
                band[j,3]=right/v
                // A zero ramp coefficient makes this constraint exactly
                // binding in the represented spline. Subtracting rounded
                // log levels invents slack that large multipliers amplify.
                if (c[i]>0) slack[j]=ln(v)-ln(f[i])
            }
        }
        // The first refit starts with exactly the base system for this
        // iterate. Save its unconstrained solution before any clipping.
        if (refit==1) {
            lambda=base_lambda
        }
        else {
            lambda=_cmcrs_qr(band,idx,w,normal)
            if (refit==0) base_lambda=lambda
        }
        // Nearly dependent constraint normals can give a large negative
        // multiplier. Refit the remaining columns before clipping.
        while (refit & !hasmissing(lambda) & min(lambda)<0 & rows(lambda)>1) {
            // Deleting columns cannot reduce the least-squares residual.
            // Allow rounding margin before skipping further subset solves.
            // The returned certificate still uses nonnegative multipliers.
            residual=_cmcrs_residual(band,idx,lambda,normal)
            if (quadcross(residual,1:/w,residual)>4*tol^2*min(w)) break
            keep=selectindex(lambda:==min(lambda))
            keep=selectindex((1::rows(lambda)):!=keep[1])
            idx=idx[keep]
            band=band[keep,.]
            slack=slack[keep]
            lambda=_cmcrs_qr(band,idx,w,normal)
        }
        if (hasmissing(lambda)) return(.)
        lambda=rowmax((lambda,J(rows(lambda),1,0)))
        normal=_cmcrs_residual(band,idx,lambda,normal)
        comp=quadcross(lambda,abs(slack))
    }
    return(sqrt((quadcross(normal,1:/w,normal)+2*comp)/min(w)))
}

// Compare feasible knot additions in level units. A unit-height tent is
// zero at the existing ramp knots, rises from the origin on the first
// interval, and stays flat after the last knot when there is no right knot.
real scalar _cmcrs_enter(real colvector t,real colvector active,real colvector v)
{
    real scalar k,j,h,left,right,lo,hi,start,last,rise,fall,best,enter,margin,guard
    real colvector knots,part,tent,score,contenders
    k=rows(t)
    knots=selectindex(active :& ((1::k):>1))
    // Sentinels identify the first interval and the flat tail.
    if (length(knots)) knots=0 \ knots \ (k+1)
    else knots=(0 \ (k+1))
    score=J(k,1,.)
    for (h=2;h<=rows(knots);h++) {
        left=knots[h-1]
        right=knots[h]
        start=left+1
        last=min((right-1,k))
        if (start>last) continue
        lo=0
        if (left) lo=t[left]
        rise=0
        for (j=start;j<=last;j++) {
            // Rescale the rising half of the preceding tent to the new peak.
            if (j>start) rise=rise*((t[j-1]-lo)/(t[j]-lo))
            rise=rise+v[j]
            score[j]=rise
        }
        fall=0
        if (right<=k) hi=t[right]
        for (j=last;j>=start;j--) {
            score[j]=score[j]+fall
            fall=fall+v[j]
            if (right<=k & j>start) fall=fall*((hi-t[j])/(hi-t[j-1]))
        }
        if (start==1) {
            // The intercept candidate has no rising half.
            if (active[1]) score[1]=.
            else if (right<=k) score[1]=quadcross(1:-t[|1\right|]/hi,v[|1\right|])
        }
    }
    // Re-evaluate plausible minima with the original inner product in knot
    // order. Include zero in the comparison to preserve the no-entry case.
    guard=8*k*epsilon(1)*sum(abs(v))
    contenders=selectindex((score:<.) :& (score:<=min((0,min(score)))+guard))
    enter=best=0
    h=2
    for (start=1;start<=length(contenders);start++) {
        j=contenders[start]
        while (knots[h]<j) h++
        left=knots[h-1]
        right=knots[h]
        lo=0
        if (left) lo=t[left]
        part=(max((1,left))::min((k,right)))
        if (j==1) tent=J(rows(part),1,1)
        else tent=rowmin(((t[part]:-lo)/(t[j]-lo),J(rows(part),1,1)))
        if (right<=k) {
            hi=t[right]
            if (j==1) tent=1:-t[part]/hi
            else tent=rowmin((tent,(hi:-t[part])/(hi-t[j])))
        }
        margin=quadcross(tent,v[part])
        if (margin<best) {
            best=margin
            enter=j
        }
    }
    return(enter)
}

// A capped ramp contributes its full coefficient after its knot and
// c[j]*t[i]/t[j] before it. Anchor the unsaturated tail at the next
// nonzero coefficient to avoid chaining ratios across empty knots.
real colvector _cmcrs_levels(real colvector t,real colvector c)
{
    real colvector f
    real scalar i,anchor,tail,scaled
    f=runningsum(c)
    anchor=rows(t)
    tail=0
    for (i=rows(t);i>=1;i--) {
        scaled=(t[i]/t[anchor])*tail
        f[i]=f[i]+scaled
        if (c[i]!=0) {
            tail=c[i]+scaled
            anchor=i
        }
    }
    return(f)
}

// F=x1*g(x2/x1). A constant and nonnegative capped ramps span the
// monotone concave ratio fits whose supporting intercepts are nonnegative.
void _cnls_mult_crs2(string scalar xv,string scalar yv,string scalar sample,
    string scalar out,real scalar tol,real scalar maxit,string scalar stats)
{
    real matrix x,groups,Jact,planes,obs
    real colvector ix,t,perm,ratio,logy,y,target,w,group,c,active,f,err
    real colvector idx,step,trial,delta,a1,b2,level,res,plane,node,part
    real colvector base_lambda
    real scalar h,last,lo,previous,next,checkbound,scale_limit
    real scalar k,n,i,j,center,iter,bound,loss,alpha,limit,block,dir,enter,viol,rss
    st_matrix(stats,J(1,5,.))
    ix=selectindex(st_data(.,sample))
    x=st_data(ix,tokens(xv))
    ratio=x[,2]:/x[,1]
    if (hasmissing(ratio) | min(ratio)<=0) return
    perm=order(ratio,1)
    ix=ix[perm]
    x=x[perm,.]
    ratio=ratio[perm]
    logy=ln(st_data(ix,yv))
    y=logy-ln(x[,1])
    groups=panelsetup(ratio,1)
    t=ratio[groups[,1],1]
    k=rows(t)
    n=rows(ix)
    center=mean(y)
    group=J(n,1,.)
    w=(groups[,2]-groups[,1]:+1)/n
    target=J(k,1,.)
    for (i=1;i<=k;i++) {
        group[|groups[i,1]\groups[i,2]|]=J(groups[i,2]-groups[i,1]+1,1,i)
        target[i]=mean(y[|groups[i,1]\groups[i,2]|])-center
    }
    // Every log-constraint normal sums to zero. Cauchy-Schwarz gives
    // |sum(w*err)| / sqrt(sum(w)*min(w)) as a certificate lower bound.
    scale_limit=2*tol*sqrt(sum(w)*min(w))
    c=active=J(k,1,0)
    c[1]=active[1]=1
    for (iter=1;iter<=maxit;iter++) {
        f=_cmcrs_levels(t,c)
        if (hasmissing(f) | min(f)<=0) return
        err=ln(f)-target
        checkbound=(iter==maxit | abs(quadcross(w,err))<=scale_limit)
        if (checkbound) {
            base_lambda=J(0,1,.)
            bound=_cmcrs_bound(t,f,c,err,w,0,tol,base_lambda)
            if (missing(bound)) return
            if (bound<=tol) break
        }
        idx=selectindex(active)
        // Parameterize the restricted spline by levels at active knots.
        // A free intercept is a node at the origin. With no intercept the
        // first segment passes through zero; after the last node it is flat.
        Jact=J(k,rows(idx),0)
        last=0
        lo=0
        for (h=1;h<=rows(idx);h++) {
            j=idx[h]
            if (j==1) continue
            part=(max((last,1))::j)
            Jact[part,h]=(t[part]:-lo)/(t[j]-lo)
            if (h>1) Jact[part,h-1]=(t[j]:-t[part])/(t[j]-lo)
            last=j
            lo=t[j]
        }
        part=(max((last,1))::k)
        Jact[part,rows(idx)]=J(rows(part),1,1)
        Jact=Jact:/f
        node=qrsolve(Jact:*sqrt(w),-err:*sqrt(w))
        if (hasmissing(node)) return
        step=J(k,1,0)
        next=0
        for (h=rows(idx);h>=1;h--) {
            j=idx[h]
            if (j==1) step[1]=node[h]
            else {
                previous=node[h]/t[j]
                if (h>1) {
                    lo=0
                    if (idx[h-1]>1) lo=t[idx[h-1]]
                    previous=(node[h]-node[h-1])/(t[j]-lo)
                }
                step[j]=t[j]*(previous-next)
                next=previous
            }
        }
        if (max(abs(Jact*node))<=min((1e-8,tol*.01))) {
            if (checkbound) {
                bound=_cmcrs_bound(t,f,c,err,w,1,tol,base_lambda)
                if (bound<=tol) break
                if (k>2) {
                    bound=_cmcrs_bound(t,f,c,err,w,2,tol,base_lambda)
                    if (bound<=tol) break
                }
            }
            enter=_cmcrs_enter(t,active,w:*err:/f)
            if (enter) {
                active[enter]=1
                continue
            }
        }
        alpha=1
        block=0
        for (j=1;j<=k;j++) {
            if (step[j]>=0) continue
            limit=-c[j]/step[j]
            if (limit<=alpha) {
                alpha=limit
                block=j
            }
        }
        loss=.5*quadcross(err,w,err)
        dir=quadcross(w:*err,Jact*node)
        while (1) {
            trial=c+alpha*step
            if (block) trial[block]=0
            delta=_cmcrs_levels(t,trial)
            if (min(trial)>=0 & min(delta)>0 & !hasmissing(delta)) {
                delta=ln(delta)-target
                if (.5*quadcross(delta,w,delta)<=loss+1e-4*alpha*dir+1e-16*max((1,loss))) break
            }
            block=0
            alpha=alpha/2
            if (alpha<1e-15) return
        }
        c=trial
        if (block) active[block]=0
    }
    if (iter>maxit) {
        st_matrix(stats,(.,maxit,k,bound,.))
        return
    }
    // At interior knots use the right segment; at the last use the left.
    a1=J(k,1,c[1])
    for (j=2;j<k;j++) a1[j]=a1[j-1]+c[j]
    b2=J(k,1,0)
    if (k>1) {
        a1[k]=a1[k-1]
        b2[k]=c[k]/t[k]
        b2[k-1]=b2[k]
        for (j=k-2;j>=1;j--) b2[j]=b2[j+1]+c[j+1]/t[j+1]
    }
    planes=(a1,b2)*exp(center)
    if (hasmissing(planes) | min(planes)<0) return
    level=rowsum(x:*planes[group,.])
    if (hasmissing(level) | min(level)<=0) return
    bound=bound+max(abs((ln(level)-ln(x[,1])):-(ln(f[group,1]):+center)))
    if (bound>tol | missing(bound)) return
    viol=0
    for (i=1;i<=k;i++) {
        // Consecutive knots on the same segment have identical supports.
        // Check each new slope pair against every observation.
        if (i>1) {
            if (planes[i,1]==planes[i-1,1] & planes[i,2]==planes[i-1,2]) continue
        }
        plane=x*planes[i,.]'
        if (hasmissing(plane) | min(plane)<=0) return
        viol=max((viol,max(ln(level)-ln(plane))))
    }
    res=logy-ln(level)
    rss=quadcross(res,res)
    if (viol>1e-12 | missing(rss)) return
    obs=(res,level,J(n,1,0),planes[group,.])
    st_store(ix,tokens(out),obs)
    st_matrix(stats,(rss,iter,k,bound,viol))
}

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

// Compute the upper envelope of levels subject to free disposal. Every
// extreme mixture uses at most three points (unit mass, two input budgets).
// Count feasible mixtures on the first sweep. When storage is supplied,
// record each in enumeration order to preserve the choice between tied planes.
void _cm2_hull(real matrix x, real colvector f, real colvector upper, real matrix mix,
    real matrix cache, real scalar count, | real colvector targets, real colvector keep,
    real colvector sizes, real scalar offset)
{
    real scalar k,i,j,l,m,d,other,t,val,det,pivot,store,h,start,written
    real colvector w
    real rowvector u,v,r
    k=rows(x)
    count=0
    written=0
    if (args()==10) written=offset
    if (args()==6) {
        targets=1::k
        keep=J(k,1,rows(cache)>0)
        sizes=J(k,1,0)
        upper=f
        mix=I(k)
    }
    for (h=1;h<=rows(targets);h++) {
        i=targets[h]
        start=count
        store=keep[i] & rows(cache)>0
        for (j=1;j<=k;j++) {
            if (j==i) continue
            if (all(x[j,.]:<=x[i,.])) {
                count++
                if (store & written<rows(cache)) cache[++written,.]=(i,j,0,0,1,0,0)
                if (f[j]>upper[i]) {
                    upper[i]=f[j]
                    mix[i,.]=J(1,k,0)
                    mix[i,j]=1
                }
            }
            r=x[i,.]-x[j,.]
            for (l=j+1;l<=k;l++) {
                if (l==i) continue
                u=x[l,.]-x[j,.]
                for (d=1;d<=2;d++) {
                    if (u[d]==0) continue
                    t=r[d]/u[d]
                    other=3-d
                    if (t<=0 | t>=1 | t*u[other]>r[other]) continue
                    count++
                    if (store & written<rows(cache)) cache[++written,.]=(i,j,l,0,1-t,t,0)
                    val=(1-t)*f[j]+t*f[l]
                    if (val>upper[i]) {
                        upper[i]=val
                        mix[i,.]=J(1,k,0)
                        mix[i,(j,l)]=(1-t,t)
                    }
                }
                for (m=l+1;m<=k;m++) {
                    if (m==i) continue
                    v=x[m,.]-x[j,.]
                    det=quadcross(u',(v[2]\-v[1]))
                    if (det==0) continue
                    w=(quadcross(r',(v[2]\-v[1])) \ quadcross(u',(r[2]\-r[1])))/det
                    // Back-substitute along the longest coordinate. Two
                    // separate determinant ratios can lose the input budget
                    // identity on nearly collinear triples.
                    if (max(abs(u))>=max(abs(v))) {
                        pivot=1+(abs(u[2])>abs(u[1]))
                        w[1]=(r[pivot]-v[pivot]*w[2])/u[pivot]
                    }
                    else {
                        pivot=1+(abs(v[2])>abs(v[1]))
                        w[2]=(r[pivot]-u[pivot]*w[1])/v[pivot]
                    }
                    w=(1-sum(w))\w
                    if (min(w)<=0 | hasmissing(w)) continue
                    count++
                    if (store & written<rows(cache)) cache[++written,.]=(i,j,l,m,w')
                    val=quadcross(w,f[(j\l\m)])
                    if (val>upper[i]) {
                        upper[i]=val
                        mix[i,.]=J(1,k,0)
                        mix[i,(j,l,m)]=w'
                    }
                }
            }
        }
        sizes[i]=count-start
    }
}

// Use the same arithmetic as enumeration, including quadcross for triples.
void _cm2_cached_hull(real matrix cache,real colvector f,real colvector upper,real matrix mix,
    | real scalar used)
{
    real scalar row,i,j,l,m,val
    real rowvector best
    upper=f
    best=J(1,rows(f),0)
    if (args()==4) used=rows(cache)
    for (row=1;row<=used;row++) {
        i=cache[row,1]
        j=cache[row,2]
        l=cache[row,3]
        m=cache[row,4]
        if (m) val=quadcross(cache[row,5..7]',f[(j\l\m)])
        else if (l) val=cache[row,5]*f[j]+cache[row,6]*f[l]
        else val=f[j]
        if (val>upper[i]) {
            upper[i]=val
            best[i]=row
        }
    }
    mix=I(rows(f))
    for (i=1;i<=rows(f);i++) {
        row=best[i]
        if (!row) continue
        mix[i,.]=J(1,rows(f),0)
        for (j=2;j<=4;j++) {
            if (!cache[row,j]) break
            mix[i,cache[row,j]]=cache[row,j+3]
        }
    }
}

// A dominance or hull gap above tolerance guarantees another sweep.
// Only then reserve space during the first scan. A partially written
// site is discarded; its slots can be reused by a later, smaller site.
void _cm2_first_hull(real matrix x,real colvector f,real scalar tol,real scalar limit,
    real colvector upper,real matrix mix,real matrix cache,real colvector sizes,
    real colvector starts)
{
    real scalar k,i,count,used,n,capacity
    real colvector keep,logf
    k=rows(x)
    keep=J(k,1,0)
    upper=f
    mix=I(k)
    starts=J(k,1,0)
    logf=ln(f)
    // Sites are sorted by the first coordinate.
    for (i=2;i<=k;i++) {
        if (any((x[|1,2\i,2|]:<=x[i,2]):&(logf[|1\i|]:-logf[i]:>tol))) break
    }
    // If dominance alone does not establish a violation, inspect the hull
    // already needed by the fit. Start storing at the next site; the
    // completed sites keep their envelope values and candidate counts.
    if (i>k) {
        for (i=1;i<=k;i++) {
            _cm2_hull(x,f,upper,mix,cache,count,i,keep,sizes)
            if (ln(upper[i])-logf[i]>tol) break
        }
        i++
        if (i>k) return
    }
    else i=1
    n=k-1
    capacity=min((limit,k*(n+n*(n-1)+n*(n-1)*(n-2)/6)))
    cache=J(capacity,7,.)
    keep=J(k,1,1)
    used=0
    for (;i<=k;i++) {
        _cm2_hull(x,f,upper,mix,cache,count,i,keep,sizes,used)
        if (used+count<=capacity) {
            starts[i]=used+1
            used=used+count
        }
    }
}

// Pack selected complete sites in place, preserving within-site tie order.
real scalar _cm2_pack(real matrix cache,real colvector sizes,real colvector starts,
    real colvector keep)
{
    real scalar i,j,used
    used=0
    for (i=1;i<=rows(keep);i++) {
        if (!keep[i] | !starts[i]) continue
        if (starts[i]!=used+1) {
            for (j=0;j<sizes[i];j++) cache[used+j+1,.]=cache[starts[i]+j,.]
        }
        used=used+sizes[i]
    }
    return(used)
}

// Recover one nonnegative supporting slope per distinct input pair. Slopes
// need not be unique. Verify the actual returned planes in input units.
real matrix _cm2_planes(real matrix x, real colvector f)
{
    real matrix planes,D
    real colvector h,lower,upper,flat,ax,rhs,pos,neg
    real scalar i,j,k,lo,hi,b1,b2
    k=rows(x)
    planes=J(k,2,.)
    for (i=1;i<=k;i++) {
        // D*b >= h, including b2 >= 0. Eliminate b2 by combining each
        // lower bound with each upper bound, leaving an interval for b1.
        D=(x:-x[i,.]) \ (0,1)
        h=((f:-f[i]):-1e-13*min(f)) \ 0
        lower=selectindex(D[,2]:>0)
        upper=selectindex(D[,2]:<0)
        flat=selectindex(D[,2]:==0)
        ax=D[flat,1]
        rhs=h[flat,1]
        for (j=1;j<=length(upper);j++) {
            ax=ax \ (D[lower,2]*D[upper[j],1]-D[lower,1]*D[upper[j],2])
            rhs=rhs \ (D[lower,2]*h[upper[j]]-h[lower,1]*D[upper[j],2])
        }
        if (any((ax:==0):&(rhs:>0))) return(J(0,2,.))
        pos=selectindex(ax:>0)
        neg=selectindex(ax:<0)
        lo=0
        if (length(pos)) lo=max(0 \ (rhs[pos,1]:/ax[pos,1]))
        b1=lo
        if (length(neg)) {
            hi=min(rhs[neg,1]:/ax[neg,1])
            if (hi<lo) return(J(0,2,.))
            b1=lo+(hi-lo)/2
        }
        b2=max((h[lower,1]-D[lower,1]*b1):/D[lower,2])
        planes[i,.]=(b1,b2)
    }
    return(planes)
}

// An affine level fit can provide a feasible point with less slack when
// the current frontier is nearly flat in curvature. Test it with the same
// strong-convexity bound, using only valid input mixtures.
real scalar _cm2_affine_bound(real matrix x,real colvector f,real colvector target,
    real colvector w,real matrix mixes,real colvector at,real scalar tol,
    real colvector accepted)
{
    real matrix design,grad
    real colvector coef,trial,val,slack,base,mass,res,weights,gain,allowed,active
    real scalar d,j,p,bound,iterations
    for (d=1;d<=3;d++) {
        if (d<=2) design=(J(rows(x),1,1),x[,d])
        else design=(J(rows(x),1,1),x)
        coef=qrsolve(design,f)
        if (hasmissing(coef) | min(coef[|2\rows(coef)|])<0) continue
        trial=design*coef
        if (min(trial)<=0 | hasmissing(trial)) continue
        val=mixes*trial
        slack=abs(ln(trial[at,1])-ln(val))
        grad=(mixes:*trial'):/val
        for (j=1;j<=rows(at);j++) grad[j,at[j]]=grad[j,at[j]]-1
        // Use tightly binding cuts to match the weighted stationarity vector.
        // Every trial multiplier is nonnegative; the full bound is recomputed.
        base=sqrt(w):*(ln(trial)-target)
        grad=grad:/sqrt(w)'
        allowed=(slack:<=16*epsilon(1))
        mass=J(rows(at),1,0)
        res=base
        for (iterations=1;iterations<=2*rows(x);iterations++) {
            gain=-(grad*res)
            gain=allowed:*gain
            p=(order(-gain,1))[1]
            if (gain[p]<=0) break
            allowed[p]=0
            active=selectindex(mass:>0)\p
            weights=qrsolve(grad[active,.]',-base)
            if (hasmissing(weights)) continue
            if (min(weights)<0) continue
            mass=J(rows(at),1,0)
            mass[active]=weights
            res=base+grad[active,.]'*weights
            bound=sqrt((quadcross(res,res)+2*quadcross(mass,slack))/min(w))
            if (bound<=tol) {
                accepted=trial
                return(bound)
            }
        }
    }
    return(.)
}

void _cnls_mult_fit2(string scalar xv,string scalar yv,string scalar sample,string scalar out,
    real scalar tol, real scalar maxit,string scalar stats)
{
    real colvector ix,perm,y,group,w,target,z,f,feasible,lambda,at,normal
    real colvector znext,rhs,returned,res,index,logfeas,candidate,trial,delta,step,priority,curvature,weight,subset
    real matrix x,raw,sites,planes,alllevels,mixes,A,values,hullmix,block,cache
    real colvector targets,uncached,keep,sizes,ranked,starts,missing_sites
    real rowvector shift,scale,mix,grad
    real scalar k,i,j,n,iter,center,bound,violation,comp,change,val,count,limit,used
    st_matrix(stats,J(1,5,.))
    ix=selectindex(st_data(.,sample))
    x=st_data(ix,tokens(xv))
    perm=order(x,(1,2))
    ix=ix[perm]
    raw=x[perm,.]
    y=ln(st_data(ix,yv))
    n=rows(raw)
    group=runningsum(1\(rowsum(raw[|2,1\n,2|]:!=raw[|1,1\n-1,2|]):>0))
    sites=panelsetup(group,1)
    k=rows(sites)
    x=raw[sites[,1],.]
    shift=colmin(x)
    scale=colmax(x)-shift
    if (hasmissing(scale)) return
    for (j=1;j<=2;j++) if (scale[j]==0) scale[j]=1
    x=(x:-shift):/scale
    w=(sites[,2]-sites[,1]:+1)/n
    center=mean(y)
    target=J(k,1,.)
    for (i=1;i<=k;i++) target[i]=mean(y[|sites[i,1]\sites[i,2]|])-center
    z=target
    lambda=at=J(0,1,0)
    mixes=J(0,k,0)
    cache=J(0,7,.)
    targets=1::k
    sizes=keep=J(k,1,0)
    uncached=targets
    limit=floor(8*1024^2/56)
    used=0
    count=0
    for (iter=1;iter<=maxit;iter++) {
        f=exp(z)
        if (min(f)<=0 | hasmissing(f)) return
        if (iter==1) {
            _cm2_first_hull(x,f,tol,limit,feasible,hullmix,cache,sizes,starts)
        }
        else if (iter==2) {
            ranked=order(sizes,1)
            keep[ranked]=runningsum(sizes[ranked,1]):<=limit
            uncached=selectindex(!keep)
            used=_cm2_pack(cache,sizes,starts,keep)
            if (!rows(cache)) cache=J(quadcross(keep,sizes),7,.)
            _cm2_cached_hull(cache,f,feasible,hullmix,used)
            missing_sites=selectindex(!keep :| (starts:==0))
            if (length(missing_sites)) {
                _cm2_hull(x,f,feasible,hullmix,cache,count,missing_sites,keep,sizes,used)
            }
            used=quadcross(keep,sizes)
        }
        else {
            _cm2_cached_hull(cache,f,feasible,hullmix,used)
            if (length(uncached)) {
                _cm2_hull(x,f,feasible,hullmix,cache,count,uncached,keep,sizes)
            }
        }
        if (max(hullmix*x-x)>1e-12 | max(abs(rowsum(hullmix):-1))>1e-12) return
        logfeas=ln(feasible)
        normal=w:*(logfeas-target)
        comp=0
        for (j=1;j<=rows(at);j++) {
            val=mixes[j,.]*feasible
            grad=mixes[j,.]:*feasible'/val
            grad[at[j]]=grad[at[j]]-1
            normal=normal+lambda[j]*grad'
            comp=comp+lambda[j]*abs(logfeas[at[j]]-ln(val))
        }
        bound=sqrt((quadcross(normal,1:/w,normal)+2*comp)/min(w))
        if (bound>tol & bound<=10*tol & mod(iter,32)==0 & rows(at)) {
            val=_cm2_affine_bound(x,feasible,target,w,mixes,at,tol,trial)
            if (val<=tol) {
                bound=val
                feasible=trial
                logfeas=ln(feasible)
            }
        }
        if (bound<=tol) break
        for (i=1;i<=k;i++) {
            if (logfeas[i]-z[i]<=1e-14) continue
            mix=hullmix[i,.]
            if (rows(at)) {
                index=selectindex(at:==i)
                if (rows(index)) {
                    if (min(rowmax(abs(mixes[index,.]:-mix)))<1e-13) continue
                }
            }
            mixes=mixes\mix
            at=at\i
            lambda=lambda\0
        }
        if (!rows(at)) return
        // Tangents to log(sum mix*exp(z)) - z[i] give outer halfspaces.
        // A nonnegative dual-coordinate sweep projects toward their intersection.
        A=mixes
        rhs=curvature=J(rows(at),1,.)
        for (j=1;j<=rows(at);j++) {
            val=mixes[j,.]*f
            A[j,.]=mixes[j,.]:*f'/val
            A[j,at[j]]=A[j,at[j]]-1
            rhs[j]=A[j,.]*z-(ln(val)-z[at[j]])
            curvature[j]=quadcross(A[j,.]',1:/w,A[j,.]')
            if (curvature[j]<=0 | missing(curvature[j])) return
        }
        znext=target-(A'*lambda):/w
        // Slack cuts can retain positive multipliers for many sweeps.
        // Try rebuilding the dual from its strongest cuts. Keep the trial
        // only if it improves the current tangent subproblem's dual value.
        if (iter>=8 & mod(iter,8)==0) {
            trial=target
            candidate=J(rows(at),1,0)
            priority=order(-lambda,1)
            for (i=1;i<=rows(priority);i++) {
                j=priority[i]
                candidate[j]=max((0,(A[j,.]*trial-rhs[j])/curvature[j]))
                trial=trial-candidate[j]*A[j,.]':/w
            }
            delta=candidate-lambda
            step=trial-znext
            if (quadcross(delta,A*znext-rhs)>quadcross(step,w,step)/2) {
                lambda=candidate
                znext=trial
            }
        }
        // Jointly refit the largest multipliers when several cuts bind.
        // A singular block or negative solution gives no admissible trial.
        if (mod(iter,32)==0) {
            for (i=2;i<=min((k-1,rows(priority)));i++) {
                subset=priority[|1\i|]
                block=A[subset,.]
                weight=cholsolve(quadcross(block',1:/w,block'),block*target-rhs[subset,1])
                if (hasmissing(weight)) break
                if (min(weight)<0) continue
                candidate=J(rows(at),1,0)
                candidate[subset]=weight
                trial=target-(block'*weight):/w
                delta=candidate-lambda
                step=trial-znext
                if (quadcross(delta,A*znext-rhs)>quadcross(step,w,step)/2) {
                    lambda=candidate
                    znext=trial
                }
            }
        }
        for (j=1;j<=rows(at);j++) {
            change=max((-lambda[j],(A[j,.]*znext-rhs[j])/curvature[j]))
            lambda[j]=lambda[j]+change
            znext=znext-change*A[j,.]':/w
        }
        z=znext
    }
    if (iter>maxit) {
        st_matrix(stats,(.,maxit,k,bound,.))
        return
    }
    returned=exp(logfeas:+center)
    if (min(returned)<=0 | hasmissing(returned)) return
    if (max(abs(ln(returned)-(logfeas:+center)))>min((tol,1e-10))) return
    planes=_cm2_planes(x,feasible)
    if (!rows(planes)) return
    planes=(planes:/scale)*exp(center)
    planes=(returned-rowsum(planes:*raw[sites[,1],.]),planes)
    alllevels=(J(k,1,1),raw[sites[,1],.])*planes'
    if (hasmissing(alllevels) | min(alllevels)<=0) return
    violation=max(abs(ln(diagonal(alllevels))-ln(returned))\
                  (ln(returned)-ln(rowmin(alllevels))))
    if (violation>1e-12) return
    res=y-ln(returned[group,1])
    values=(res,returned[group,1],planes[group,.])
    if (hasmissing(values) | missing(quadcross(res,res))) return
    st_store(ix,tokens(out),values)
    st_matrix(stats,(quadcross(res,res),iter,k,bound,violation))
}
end
