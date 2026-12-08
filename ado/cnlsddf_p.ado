*! Signed first-stage distance after cnlsddf or cnlsddf_sparse
program define cnlsddf_p
    version 16
    syntax newvarname [if] [in] [, DISTance SDMINNorm(string)]
    if "`e(cmd)'"!="cnlsddf" error 301
    if e(converged)!=1 error 498
    if `"`sdminnorm'"'!="" & "`e(rts)'"!="vrs" error 198
    marksample score, novarlist
    tempvar train outside result
    quietly gen byte `train'=e(sample)
    quietly count if `train'
    if r(N)!=e(N) | !r(N) error 459
    local vars `e(source_variables)'
    if "`vars'"=="" error 459
    foreach v of local vars {
        capture confirm numeric variable `v', exact
        if _rc error 459
    }
    tempname gx gy
    matrix `gx'=e(gx)
    matrix `gy'=e(gy)
    quietly _cnlsddf_signature `vars', sample(`train') gx(`gx') gy(`gy')
    if "`r(signature)'"!="`e(source_signature)'" {
        di as error "training data or fitted results changed; refit cnlsddf"
        exit 459
    }
    local quantities `e(inputs)' `e(outputs)'
    markout `score' `quantities'
    foreach v of local quantities {
        quietly count if `score' & `v'<0
        if r(N) {
            di as error "prediction requires nonnegative quantities"
            exit 459
        }
    }
    quietly gen byte `outside'=`score' & !`train'
    quietly count if `outside'
    local nout=r(N)
    local coef `e(coefficient_prefix)'
    if `nout' & "`coef'"=="" & `"`sdminnorm'"'=="" {
        di as error "refit with coefficients(prefix) to predict outside the estimation sample"
        exit 459
    }
    quietly gen double `result'=`e(distance_var)' if `score' & `train'
    if `nout' & `"`sdminnorm'"'!="" {
        tempfile tr te dir predictions log
        quietly findfile cnlsddf_sdplanes.py
        local script `"`r(fn)'"'
        confirm file `"`sdminnorm'"'
        foreach path in sdminnorm script tr te dir predictions log {
            mata: st_local("unsafe", strofreal(any(strpos(st_local("`path'"), (char(34),char(36),char(96),char(92),char(10),char(13))) :> 0)))
            if `unsafe' error 198
        }
        mata: _cnlsddf_sdexport("`train'", "`outside'", "`quantities'", "`e(distance_var)'", `e(m)')
        quietly shell "`sdminnorm'" "`script'" "`tr'" "`te'" "`dir'" "`predictions'" >"`log'" 2>&1
        capture confirm file "`predictions'"
        if _rc {
            type "`log'"
            exit 498
        }
        mata: _cnlsddf_sdimport(st_local("predictions"),"`outside'","`result'",`nout')
    }
    else if `nout' {
        local slopes
        foreach block in inputs outputs {
            local term=cond("`block'"=="inputs","beta","gamma")
            local j 0
            foreach v in `e(`block')' {
                local ++j
                local slopes `slopes' `coef'_`term'`j'
            }
        }
        local anchor
        if "`e(estimator)'"=="cnlsddf_sparse" & e(centerinactive)==1 local anchor `e(distance_var)'
        mata: _cnlsddf_score("`train'", "`outside'", "`quantities'", "`slopes'", ///
            "`coef'_alpha", "`result'", `e(m)', "`anchor'")
    }
    quietly gen `typlist' `varlist'=`result'
    label variable `varlist' "CNLS signed directional distance"
end

version 16
mata:
mata set matastrict on
void _cnlsddf_sdwrite(string scalar path, real matrix a)
{
    real scalar f,i
    f=fopen(path,"w")
    for (i=1;i<=rows(a);i++) fput(f,invtokens(strtrim(strofreal(a[i,.],"%24.17g"))))
    fclose(f)
}
void _cnlsddf_sdexport(string scalar train,string scalar outside,string scalar vars,string scalar d,real scalar m)
{
    real rowvector sign
    real matrix z, t
    z=st_data(.,tokens(vars),train)
    t=st_data(.,tokens(vars),outside)
    sign=(J(1,m,1),J(1,cols(z)-m,-1))
    _cnlsddf_sdwrite(st_local("tr"),((z:*sign),st_data(.,d,train)))
    _cnlsddf_sdwrite(st_local("te"),t:*sign)
    _cnlsddf_sdwrite(st_local("dir"),(st_matrix("e(gx)"),st_matrix("e(gy)")))
}
void _cnlsddf_sdimport(string scalar path,string scalar outside,string scalar result,real scalar n)
{
    real scalar f,i
    real colvector values
    f=fopen(path,"r")
    values=J(n,1,.)
    for (i=1;i<=n;i++) values[i]=strtoreal(fget(f))
    if (hasmissing(values) | rows(fget(f))) _error(498)
    fclose(f)
    st_store(.,result,outside,values)
}
void _cnlsddf_score(string scalar train, string scalar outside, string scalar quantities,
                    string scalar slopes, string scalar alpha, string scalar result, real scalar m,
                    string scalar anchor)
{
    real matrix b, z, training
    real colvector a, prediction, plane
    real scalar i, j
    b=st_data(.,tokens(slopes),train)
    a=st_data(.,alpha,train)
    z=st_data(.,tokens(quantities),outside)
    z[.,(m+1)..cols(z)]=-z[.,(m+1)..cols(z)]
    prediction=J(rows(z),1,.)
    if (anchor=="") {
        for (i=1;i<=rows(z);i++) prediction[i]=min(a+b*z[i,.]')
    }
    else {
        // Evaluate each centered plane from its fitted training distance.
        training=st_data(.,tokens(quantities),train)
        training[.,(m+1)..cols(z)]=-training[.,(m+1)..cols(z)]
        a=st_data(.,anchor,train)
        for (i=1;i<=rows(z);i++) {
            plane=a
            for (j=1;j<=cols(z);j++) plane=plane:+b[.,j]:*(z[i,j]:-training[.,j])
            prediction[i]=min(plane)
        }
    }
    st_store(.,result,outside,prediction)
}
end
