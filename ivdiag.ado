*! ivdiag 1.0.0  30dec2026
*! Chenzhao Li and Weihao Chi, Zhejiang University of Technology
/*
MIT License

Copyright (c) 2026 Chenzhao Li

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/
program define ivdiag, rclass sortpreserve
    version 16.0
    syntax [anything(name=model)] [if] [in] [aw pw], [ABsorb(varname) VCE(string) LEvel(cilevel) ZFS(string asis) GRaph]
    tempvar use wt fe cid sub
    tempname H S A M P V
    local post=("`model'"=="")
    local small=1
    if `post' {
        if "`e(cmd)'"!="ivregress" | "`e(estimator)'"!="2sls" error 301
        if "`if'`in'`weight'`absorb'`vce'"!="" error 198
        if e(k_endog)!=1 | !inlist("`e(vce)'","robust","cluster","unadjusted") error 198
        local y `e(depvar)'
        local d `e(endog)'
        local x `e(exogr)'
        local all `e(exog)'
        local z : list all - x
        local vce `e(vce)'
        if "`vce'"=="cluster" local vce cluster `e(clustvar)'
        local weight `e(wtype)'
        local exp "`e(wexp)'"
        if !inlist("`weight'","","aweight","pweight") error 198
        local small=(e(df_r)<.)
        local N=e(N)
        local bhat=_b[`d']
        if missing(colnumb(e(b),"_cons")) | "`e(absvars)'"!="" error 198
        quietly gen byte `use'=e(sample)
    }
    else {
        if !regexm("`model'","^([^()]+)\(([^=()]+)=([^=()]+)\) *$") {
            di as err "Specify y [controls] (endogenous = instruments)."
            exit 198
        }
        local left=regexs(1)
        local d=regexs(2)
        local z=regexs(3)
        unab left : `left'
        unab d : `d'
        unab z : `z'
        gettoken y x : left
        marksample use, novarlist
        if "`vce'"=="" local vce robust
    }
    local nd : word count `d'
    local L : word count `z'
    if `nd'!=1 | `L'<1 error 198
    if `L'>1 & `"`zfs'"'!="" {
        di as err "zfs() requires one excluded instrument."
        exit 198
    }
    foreach v in `y' `d' `x' `z' {
        confirm numeric variable `v', exact
    }
    local vce : subinstr local vce "(" " ", all
    local vce : subinstr local vce ")" " ", all
    gettoken mode cl : vce
    local mode=lower("`mode'")
    local cl=strtrim("`cl'")
    if !inlist("`mode'","cluster","robust","unadjusted") error 198
    if ("`mode'"=="cluster")!=("`cl'"!="") error 198
    if "`cl'"!="" {
        confirm variable `cl'
        local nc : word count `cl'
        if `nc'!=1 error 198
    }
    if "`weight'"=="pweight" & "`mode'"=="unadjusted" error 198
    if "`weight'"=="" quietly gen double `wt'=1 if `use'
    else quietly gen double `wt' `exp' if `use'
    markout `use' `y' `d' `x' `z' `wt' `cl' `absorb', strok
    quietly replace `use'=0 if `wt'==0
    quietly count if `use' & `wt'<0
    if r(N) error 402
    quietly count if `use'
    if !r(N) error 2000
    if `post' {
        if r(N)!=`N' error 459
    }
    if "`absorb'"!="" quietly egen long `fe'=group(`absorb') if `use'
    else quietly gen byte `fe'=1 if `use'
    if "`cl'"!="" quietly egen long `cid'=group(`cl') if `use'
    else quietly gen long `cid'=_n if `use'
    quietly gen byte `sub'=0
    if `"`zfs'"'!="" {
        quietly replace `sub'=((`zfs')!=0 & (`zfs')<.) if `use'
        quietly count if `use' & `sub'
        if !r(N) error 2000
    }
    _estimates hold `H', restore nullok
    mata: _ivdiag_fit("`y' `d' `z' `x'","`use'","`wt' `fe' `cid' `sub'", ///
        `L',"`mode'",`small',`level',"`S'","`A'","`P'","`V'")
    if `post' {
        if `S'[1,4]<. & abs(`S'[1,4]-`bhat')>1e-7*(1+abs(`bhat')) error 459
    }
    local names N b_ols se_ols b_iv se_iv F_eff tf_c se_tf ci_tf_lb ci_tf_ub ///
        ar_type ar_lb ar_ub ar_p0 pi gamma0 se_gamma0 p_gamma0 b_ltz se_ltz ///
        ci_ltz_lb ci_ltz_ub N_zfs pi_zfs se_pi_zfs N_indep df_first se_ltz_ind tf_unbounded ///
        ci_iv_lb ci_iv_ub
    matrix colnames `S'=`names'
    matrix colnames `A'=lower upper
    matrix rownames `P'=`z'
    matrix colnames `P'=first reduced
    matrix colnames `V'=`z'
    matrix rownames `V'=`z'
    local shapes bounded rays all empty left right union
    local code=`S'[1,11]
    local shape : word `code' of `shapes'
    di as txt "OLS and 2SLS    N = " as res `S'[1,1] as txt "    VCE = `mode'"
    di as txt "OLS  " as res %11.6g `S'[1,2] " (" %10.6g `S'[1,3] ")"
    if missing(`S'[1,4]) di as txt "2SLS unidentified: zero full-sample first-stage projection"
    else di as txt "2SLS " as res %11.6g `S'[1,4] " (" %10.6g `S'[1,5] ")"
    if missing(`S'[1,6]) di as txt "Effective F undefined: zero first-stage variance"
    else di as txt "Effective F = " as res %10.5g `S'[1,6]
    if `S'[1,29]==1 di as txt "tF set = entire real line"
    else if `S'[1,7]<. di as txt "tF critical value = " as res `S'[1,7] "    CI [" `S'[1,9] ", " `S'[1,10] "]"
    else di as txt "tF requires one instrument and level(95) or level(99)."
    if missing(`S'[1,14]) di as txt "AR inequality set = `shape'    p(beta=0) undefined: zero score variance"
    else di as txt "`level'% AR set = `shape'    p(beta=0) = " as res %9.5g `S'[1,14]
    if `code'!=4 matlist `A', format(%12.6g)
    if `S'[1,23]>0 {
        di as txt "ZFS first stage = " as res `S'[1,24] " (" `S'[1,25] ")"
        di as txt "Direct effect = " as res `S'[1,16] as txt "    p = " as res `S'[1,18]
        if missing(`S'[1,19]) di as txt "LTZ unidentified: zero full-sample first stage"
        else di as txt "LTZ = " as res `S'[1,19] "    CI [" `S'[1,21] ", " `S'[1,22] "]"
    }
    if "`graph'"!="" {
        preserve
        clear
        quietly set obs 4
        quietly generate byte row=_n
        quietly generate double b=.
        quietly generate double se=.
        local j=0
        foreach c in 2 4 4 19 {
            local ++j
            local s=cond(`j'==3,8,`c'+1)
            quietly replace b=`S'[1,`c'] in `j'
            quietly replace se=`S'[1,`s'] in `j'
        }
        quietly gen double lo=b-invnormal(.5+`level'/200)*se
        quietly gen double hi=2*b-lo
        twoway (rcap lo hi row, horizontal) (scatter row b if se<.), ///
            ylabel(1 "OLS" 2 "2SLS" 3 "tF" 4 "LTZ",angle(0)) legend(off) ///
            xline(0) xtitle("Coefficient and `level'% interval") ytitle("")
        restore
    }
    local j=0
    foreach name of local names {
        local ++j
        return scalar `name'=`S'[1,`j']
    }
    return scalar L=`L'
    return scalar level=`level'
    return local ar_shape "`shape'"
    return local vce "`mode'"
    return matrix ar_set=`A'
    return matrix stages=`P'
    return matrix V_first=`V'
    return matrix summary=`S'
end

mata:
real scalar _ivdiag_tf(real scalar f,real scalar level)
{
    real matrix T
    real scalar i,x
    if (f>=. | (level!=95 & level!=99)) return(.)
    // LMMP Table 3, panels A and B. Interpolate critical values in F.
    if (level==95) {
        T=(4.000,18.656 \ 4.008,18.236 \ 4.015,17.826 \ 4.023,17.425 \ 4.031,17.033 \
           4.040,16.649 \ 4.049,16.275 \ 4.059,15.909 \ 4.068,15.551 \ 4.079,15.201 \
           4.090,14.859 \ 4.101,14.524 \ 4.113,14.197 \ 4.125,13.878 \ 4.138,13.566 \
           4.151,13.260 \ 4.166,12.962 \ 4.180,12.670 \ 4.196,12.385 \ 4.212,12.107 \
           4.229,11.834 \ 4.247,11.568 \ 4.265,11.308 \ 4.285,11.053 \ 4.305,10.804 \
           4.326,10.561 \ 4.349,10.324 \ 4.372,10.091 \ 4.396,9.864 \ 4.422,9.642 \
           4.449,9.425 \ 4.477,9.213 \ 4.507,9.006 \ 4.538,8.803 \ 4.570,8.605 \
           4.604,8.412 \ 4.640,8.222 \ 4.678,8.037 \ 4.717,7.856 \ 4.759,7.680 \
           4.803,7.507 \ 4.849,7.338 \ 4.897,7.173 \ 4.948,7.011 \ 5.002,6.854 \
           5.059,6.699 \ 5.119,6.549 \ 5.182,6.401 \ 5.248,6.257 \ 5.319,6.117 \
           5.393,5.979 \ 5.472,5.844 \ 5.556,5.713 \ 5.644,5.584 \ 5.738,5.459 \
           5.838,5.336 \ 5.944,5.216 \ 6.056,5.098 \ 6.176,4.984 \ 6.304,4.872 \
           6.440,4.762 \ 6.585,4.655 \ 6.741,4.550 \ 6.907,4.448 \ 7.085,4.348 \
           7.276,4.250 \ 7.482,4.154 \ 7.702,4.061 \ 7.940,3.969 \ 8.196,3.880 \
           8.473,3.793 \ 8.773,3.707 \ 9.098,3.624 \ 9.451,3.542 \ 9.835,3.463 \
           10.253,3.385 \ 10.711,3.309 \ 11.214,3.234 \ 11.766,3.161 \ 12.374,3.090 \
           13.048,3.021 \ 13.796,2.953 \ 14.631,2.886 \ 15.566,2.821 \ 16.618,2.758 \
           17.810,2.696 \ 19.167,2.635 \ 20.721,2.576 \ 22.516,2.518 \ 24.605,2.461 \
           27.058,2.406 \ 29.967,2.352 \ 33.457,2.299 \ 37.699,2.247 \ 42.930,2.197 \
           49.495,2.147 \ 57.902,2.099 \ 68.930,2.052 \ 83.823,2.006 \ 104.67,1.96)
    }
    else {
        T=(6.670,91.097 \ 6.673,87.924 \ 6.676,84.862 \ 6.679,81.907 \ 6.682,79.054 \
           6.685,76.301 \ 6.689,73.644 \ 6.693,71.079 \ 6.697,68.604 \ 6.701,66.214 \
           6.706,63.908 \ 6.711,61.683 \ 6.717,59.535 \ 6.723,57.461 \ 6.729,55.460 \
           6.736,53.529 \ 6.743,51.664 \ 6.751,49.865 \ 6.759,48.129 \ 6.768,46.453 \
           6.778,44.835 \ 6.788,43.273 \ 6.799,41.766 \ 6.811,40.312 \ 6.824,38.908 \
           6.837,37.553 \ 6.852,36.245 \ 6.867,34.983 \ 6.884,33.765 \ 6.901,32.589 \
           6.920,31.454 \ 6.941,30.358 \ 6.963,29.301 \ 6.986,28.281 \ 7.011,27.296 \
           7.038,26.345 \ 7.066,25.428 \ 7.097,24.542 \ 7.129,23.687 \ 7.164,22.863 \
           7.202,22.066 \ 7.242,21.298 \ 7.285,20.556 \ 7.331,19.840 \ 7.380,19.149 \
           7.432,18.482 \ 7.489,17.839 \ 7.549,17.218 \ 7.614,16.618 \ 7.683,16.039 \
           7.757,15.481 \ 7.836,14.942 \ 7.922,14.421 \ 8.013,13.919 \ 8.111,13.434 \
           8.216,12.966 \ 8.329,12.515 \ 8.451,12.079 \ 8.581,11.658 \ 8.721,11.252 \
           8.872,10.860 \ 9.035,10.482 \ 9.210,10.117 \ 9.399,9.765 \ 9.603,9.425 \
           9.824,9.097 \ 10.062,8.780 \ 10.320,8.474 \ 10.600,8.179 \ 10.904,7.894 \
           11.235,7.619 \ 11.595,7.354 \ 11.988,7.098 \ 12.418,6.851 \ 12.889,6.612 \
           13.407,6.382 \ 13.979,6.160 \ 14.610,5.945 \ 15.312,5.738 \ 16.094,5.538 \
           16.969,5.345 \ 17.953,5.159 \ 19.067,4.980 \ 20.333,4.806 \ 21.783,4.639 \
           23.455,4.477 \ 25.399,4.321 \ 27.680,4.171 \ 30.383,4.026 \ 33.624,3.885 \
           37.560,3.750 \ 42.416,3.620 \ 48.511,3.494 \ 56.324,3.372 \ 66.592,3.254 \
           80.502,3.141 \ 100.069,3.032 \ 128.950,2.926 \ 174.370,2.824 \ 252.342,2.726)
    }
    x=(level==95 ? 3.8415 : invchi2(1,.99))
    if (f<=x) return(.)
    if (f<T[1,1]) return(T[1,2]*(T[1,1]-x)/(f-x))
    if (f>=T[100,1]) return(T[100,2])
    i=sum(T[,1]:<=f)
    return(T[i,2]+(f-T[i,1])*(T[i+1,2]-T[i,2])/(T[i+1,1]-T[i,1]))
}

real matrix _ivdiag_quad(real scalar a,real scalar b,real scalar c)
{
    real scalar s,d,q,l,u,t
    s=max(abs((a,b,c)))
    if (!s) return((3,.,.))
    a=a/s; b=b/s; c=c/s
    if (a==0) {
        if (b==0) return(((c<=0 ? 3 : 4),.,.))
        if (b>0) return((5,.,-c/b))
        return((6,-c/b,.))
    }
    d=b*b-4*a*c
    if (abs(d)<=1e-13*(b*b+abs(4*a*c))) d=0
    if (d<0) return(((a<0 ? 3 : 4),.,.))
    if (!d) {
        if (a<0) return((3,.,.))
        return((1,-b/(2*a),-b/(2*a)))
    }
    q=-.5*(b+(b>=0 ? 1 : -1)*sqrt(d))
    l=q/a; u=c/q
    if (l>u) {
        t=u; u=l; l=t
    }
    if (a>0) return((1,l,u))
    return((2,.,l \ 2,u,.))
}

real matrix _ivdiag_ar(real colvector p,real colvector r,real matrix V,real matrix W,
    real matrix H,real scalar q)
{
    real matrix A,B,C,M,E,O
    real scalar n,i,s,x,k,l,u,code,tol,evtol
    real colvector roots
    complex colvector ev
    n=rows(p)
    A=p*p'-q*V; B=q*H-p*r'-r*p'; C=r*r'-q*W
    tol=64*epsilon(1)
    if (n==1) {
        // Detect cancellation relative to the two terms of each coefficient.
        if (abs(A[1])<=tol*(p[1]^2+q*V[1])) A[1]=0
        if (abs(B[1])<=tol*(abs(q*H[1])+2*abs(p[1]*r[1]))) B[1]=0
        if (abs(C[1])<=tol*(r[1]^2+q*W[1])) C[1]=0
        return(_ivdiag_quad(A[1],B[1],C[1]))
    }
    // d'V(beta)^(-1)d <= q iff dd'-qV(beta) is negative semidefinite.
    // Linearize the reversed polynomial at a nonsingular shift.
    for (i=0;i<=2*n;i++) {
        s=(i==0 ? 0 : (-1)^i*ceil(i/2))
        M=C+s*B+s^2*A
        if (rank(M)==n) break
    }
    if (rank(M)!=n) _error(506)
    E=(-lusolve(M,(B+2*s*A,A)) \ I(n),J(n,n,0))
    ev=eigenvalues(E)'
    // Only a singular leading matrix permits infinite generalized roots.
    evtol=(rank(A)<n ? tol*max(abs(ev)) : 0)
    roots=J(0,1,.)
    for (i=1;i<=rows(ev);i++) {
        if (abs(Re(ev[i]))<=evtol | abs(Im(ev[i]))>sqrt(epsilon(1))*abs(ev[i])) continue
        x=s+1/Re(ev[i])
        M=W-x*H+x^2*V
        if (rank(M)<n) _error(506)
        if (abs((r-x*p)'*invsym(M)*(r-x*p)-q)<1e-6*(1+q)) roots=roots\x
    }
    roots=sort(roots,1); k=rows(roots)
    O=J(0,2,.)
    for (i=0;i<=k;i++) {
        l=(i==0 ? . : roots[i]); u=(i==k ? . : roots[i+1])
        if (!k) x=0
        else if (i==0) x=u-1-abs(u)
        else if (i==k) x=l+1+abs(l)
        else x=(u+l)/2
        M=W-x*H+x^2*V
        if (rank(M)<n) _error(506)
        if ((r-x*p)'*invsym(M)*(r-x*p)<=q) {
            if (rows(O) & i>0) {
                if (O[rows(O),2]==l) O[rows(O),2]=u
                else O=O\(l,u)
            }
            else O=O\(l,u)
        }
        if (i<k) {
            if (!rows(O)) O=O\(u,u)
            else if (O[rows(O),2]!=u) O=O\(u,u)
        }
    }
    if (!rows(O)) return((4,.,.))
    code=7
    if (rows(O)==1) code=(O[1,1]==. ? (O[1,2]==. ? 3 : 5) : (O[1,2]==. ? 6 : 1))
    if (rows(O)==2 & O[1,1]==. & O[rows(O),2]==.) code=2
    return((J(rows(O),1,code),O))
}

real matrix _ivdiag_within(real matrix Y,real colvector w,real colvector f,
    real scalar L,real scalar df,real scalar main)
{
    real matrix A,P,X
    real rowvector norms
    real colvector ix,j
    real scalar i,n
    n=rows(Y); ix=order(f,1); P=panelsetup(f[ix],1)
    A=Y
    for (i=1;i<=rows(P);i++) {
        j=panelsubmatrix(ix,i,P)
        A[j,.]=Y[j,.]:-Y[j[1],.]
        A[j,.]=A[j,.]:-mean(A[j,.],w[j])
    }
    df=n-rows(P)-(cols(A)-2-L)
    if (df<=L) _error(459)
    // Both subgroup equations regress on Z and controls. Only the main
    // structural equation uses the treatment as a regressor.
    X=A[,(main ? 2 : 3)..cols(A)]
    norms=colmax(abs(X))
    if (min(norms)==0) _error(459)
    if (rank(X:/norms)<cols(X)) _error(459)
    if (cols(A)>L+2) {
        X=A[,(L+3)..cols(A)]
        A=A[,1..(L+2)]
        A=A-X*qrsolve(sqrt(w):*X,sqrt(w):*A)
    }
    return(A)
}

real matrix _ivdiag_meat(real matrix S,real colvector g,real scalar df,real scalar small,
    string scalar mode)
{
    real colvector ix
    real matrix P,U
    real scalar n,G
    n=rows(S); ix=order(g,1); P=panelsetup(g[ix],1); G=rows(P)
    if (G<2) _error(459)
    U=panelsum(S[ix,.],P)
    if (small) U=U*sqrt(mode=="cluster" ? G/(G-1)*(n-1)/df : n/df)
    return(U)
}

void _ivdiag_fit(string scalar vars,string scalar use,string scalar extra,real scalar L,
    string scalar mode,real scalar small,real scalar level,string scalar out,string scalar aset,
    string scalar stages,string scalar vfirst)
{
    real matrix Y,D,A,Z,Q,B,M,V,W,H,R,P,U,S,Q0,E
    real scalar sy,sd,unit,identified
    real rowvector slopes
    real colvector w,f,g,sub,y,d,p,r,h,v,e,o,u,ix,w0,g0,z0,y0,d0,j0,a0,sa,sb
    real scalar n,df,df0,dd,hh,bo,bi,so,si,F,z,ct,st,ar0,G,ga,sg,bl,sl,slind,nt,p0,sp0,flag
    Y=st_data(.,tokens(vars),use); D=st_data(.,tokens(extra),use)
    w=D[,1]; f=D[,2]; g=D[,3]; sub=D[,4]; n=rows(Y); nt=sum(sub)
    df=df0=.
    // Work in dimensionless coordinates before any rank check, cross product,
    // or polynomial inversion. Positive divisors preserve the signs in Y.
    sy=max(abs(Y[,1])); sd=max(abs(Y[,2]))
    if (!sy | !sd) _error(459)
    Y[,1]=Y[,1]/sy; Y[,2]=Y[,2]/sd
    unit=sy/sd
    A=_ivdiag_within(Y,w,f,L,df,1)
    y=A[,1]; d=A[,2]; Z=A[,3..(2+L)]
    Q=quadcross(Z,w,Z); B=invsym(Q)
    if (rank(Q)<L) _error(506)
    p=B*quadcross(Z,w,d); r=B*quadcross(Z,w,y); h=Z*p
    v=d-h; e=y-Z*r
    dd=quadcross(d,w,d); hh=quadcross(h,w,h)
    bo=quadcross(d,w,y)/dd; o=y-d*bo
    // A zero projection identifies neither a slope nor a residual-based SE.
    bi=si=.
    if (hh>1e-26*dd & hh<.) bi=quadcross(h,w,y)/hh
    identified=(bi<.)
    G=rows(uniqrows(g))
    if (mode=="unadjusted") {
        V=B*quadcross(v,w,v)/(small ? df-L : n)
        W=B*quadcross(e,w,e)/(small ? df-L : n)
        H=B*2*quadcross(v,w,e)/(small ? df-L : n)
        so=sqrt(quadcross(o,w,o)/(small ? df-1 : n)/dd)
    }
    else {
        M=(w:*Z)*B
        P=_ivdiag_meat((v:*M,e:*M),g,df-L,small,mode)
        // Exactly balanced clusters can cancel every score. Compare the
        // aggregate to the absolute contributions before squaring roundoff.
        if (!identified & L==1 & mode=="cluster") {
            if (max(abs(P[,1]))<=64*epsilon(1)*quadsum(abs(v:*M))) P[,1]=J(G,1,0)
            if (max(abs(P[,2]))<=64*epsilon(1)*quadsum(abs(e:*M))) P[,2]=J(G,1,0)
        }
        V=quadcross(P[,1..L],P[,1..L])
        W=quadcross(P[,(L+1)..(2*L)],P[,(L+1)..(2*L)])
        H=quadcross(P[,1..L],P[,(L+1)..(2*L)]); H=H+H'
        so=sqrt(quadsum(_ivdiag_meat(w:*d:*o/dd,g,df-1,small,mode):^2))
    }
    if (identified) {
        u=y-d*bi
        if (mode=="unadjusted") si=sqrt(quadcross(u,w,u)/(small ? df-1 : n)/hh)
        else si=sqrt(quadsum(_ivdiag_meat(w:*h:*u/hh,g,df-1,small,mode):^2))
    }
    if (identified | L>1 | mode!="cluster") {
        if (rank(V)<L | rank(W)<L | trace(V*Q)<=0) _error(506)
    }
    F=(trace(V*Q)>0 ? hh/trace(V*Q) : .)
    z=invnormal(.5+level/200)
    ct=st=flag=.
    if (L==1 & (level==95 | level==99)) {
        if (identified) ct=_ivdiag_tf(F,level)
        flag=(ct==.)
        if (ct<.) st=si*ct/z
    }
    R=_ivdiag_ar(p,r,V,W,H,invchi2(L,level/100))
    R[,2..3]=R[,2..3]*unit
    ar0=(rank(W)==L ? chi2tail(L,r'*invsym(W)*r) : .)
    S=(n,bo,so,bi,si,F,ct,st,.,.,R[1,1],R[1,2],R[1,3],ar0,
        (L==1 ? p[1] : .),J(1,7,.),nt,.,.,G,df-L,.,flag,.,.)
    if (identified) S[30..31]=(bi-z*si,bi+z*si)
    if (st<.) S[9..10]=(bi-si*ct,bi+si*ct)
    if (R[1,1]==2) S[12..13]=(R[1,3],R[2,2])
    if (R[1,1]==7) S[12..13]=(.,.)
    if (nt) {
        ix=selectindex(sub); w0=w[ix]; g0=g[ix]
        E=_ivdiag_within(Y[ix,.],w0,f[ix],1,df0,0)
        z0=E[,3]; y0=E[,1]; d0=E[,2]
        Q0=quadcross(z0,w0,z0)
        ga=quadcross(z0,w0,y0)/Q0; p0=quadcross(z0,w0,d0)/Q0
        j0=w0:*z0/Q0
        sa=j0:*(y0-z0*ga); sb=j0:*(d0-z0*p0)
        if (mode=="unadjusted") {
            sg=sqrt(quadcross(y0-z0*ga,w0,y0-z0*ga)/Q0/(small ? df0-1 : nt))
            sp0=sqrt(quadcross(d0-z0*p0,w0,d0-z0*p0)/Q0/(small ? df0-1 : nt))
        }
        else {
            U=_ivdiag_meat((sa,sb),g0,df0-1,small,mode)
            sg=sqrt(quadsum(U[,1]:^2)); sp0=sqrt(quadsum(U[,2]:^2))
        }
        S[16..18]=(ga,sg,2*normal(-abs(ga/sg)))
        S[24..25]=(p0,sp0)
        if (identified) {
            bl=bi-ga/p[1]; slind=sqrt(si^2+(sg/p[1])^2)
            // Joint sandwich for overlapping estimation and ZFS samples.
            a0=w:*Z:*(y-d*bl-Z*ga)/Q[1,1]
            a0[ix]=a0[ix]-sa
            sl=sqrt(quadsum(_ivdiag_meat(a0/p[1],g,df-1,small,mode):^2))
            S[19..22]=(bl,sl,bl-z*sl,bl+z*sl)
            S[28]=slind
        }
    }
    // AR endpoints have already been restored, including all union components.
    slopes=(2..5,8..10,19..22,28,30,31)
    S[slopes]=S[slopes]*unit
    S[(15,24,25)]=S[(15,24,25)]*sd
    S[16..17]=S[16..17]*sy
    st_matrix(out,S); st_matrix(aset,R[,2..3])
    st_matrix(stages,(p*sd,r*sy)); st_matrix(vfirst,(V*sd)*sd)
}
end
