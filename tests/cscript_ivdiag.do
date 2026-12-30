clear all
capture confirm file "tests/cscript_ivdiag.do"
if !_rc cd tests
capture log close cert
log using certification.log, text replace name(cert)
cscript ivdiag 1.0.0
version 16.0
set more off
set graphics off
capture set processors 2
display c(stata_version) " MP=" c(MP)
local base "`c(pwd)'"
capture mkdir "plus"
capture mkdir "other"
sysdir set PLUS "`base'/plus/"
net set ado PLUS
net set other "`base'/other"
net install ivdiag, from("`base'/..") replace
which ivdiag
findfile ivdiag.sthlp
assert strpos(subinstr("`r(fn)'",char(92),"/",.),"/plus/")>0
translate "`r(fn)'" ivdiag_help.log, translator(smcl2log) replace
confirm file ivdiag_help.log
net get ivdiag, from("`base'/..") replace
confirm file "other/ivdiag_example.do"
foreach ab in off on {
    set varabbrev `ab'
    di "Testing varabbrev `ab'"
    clear
    set obs 600
    set seed 93282
    gen double z=rnormal()
    gen double z2=rnormal()
    gen double x=rnormal()
    gen double v=rnormal()
    gen g=mod(_n,30)
    gen double d=.3*z*(g>=8)+.2*z2+x+v
    gen double y=1.5*d+.2*z+x+v+rnormal()
    gen double yy=y-.2*z
    gen double wt=1+abs(x)
    gen int fe=mod(_n,7)
    quietly datasignature
    local sig `r(datasignature)'
    quietly regress y d x, vce(robust)
    matrix old=e(b)
    ivdiag y x (d=z), zfs(g<8) graph
    matrix S=r(summary)
    assert abs(r(b_ols)-_b[d])<1e-9
    assert abs(r(se_ols)-_se[d])<1e-9
    assert r(N)==600
    assert r(N_zfs)==160
    assert r(L)==1
    assert r(F_eff)>10 & r(F_eff)<13
    assert r(ar_type)==1
    assert r(ar_lb)<r(b_iv) & r(ar_ub)>r(b_iv)
    assert r(tf_c)>1.96 & r(tf_c)<.
    assert r(se_tf)>r(se_iv)
    assert abs(r(b_ltz)-(r(b_iv)-r(gamma0)/r(pi)))<1e-10
    assert r(se_ltz)>0 & r(se_ltz)<.
    assert r(ci_ltz_lb)<r(b_ltz) & r(b_ltz)<r(ci_ltz_ub)
    assert "`e(cmd)'"=="regress"
    assert mreldif(old,e(b))==0
    quietly datasignature
    assert "`sig'"=="`r(datasignature)'"
    quietly regress d x z, vce(robust)
    assert abs(S[1,6]-(_b[z]/_se[z])^2)<1e-8
    quietly regress y z x if g<8, vce(robust)
    assert abs(S[1,16]-_b[z])<1e-9
    assert abs(S[1,17]-_se[z])<1e-9
    quietly ivregress 2sls y x (d=z), vce(robust) small
    assert abs(S[1,4]-_b[d])<1e-9
    assert abs(S[1,5]-_se[d])<1e-9
    assert abs(S[1,30]-(_b[d]-invnormal(.975)*_se[d]))<1e-9
    assert abs(S[1,31]-(_b[d]+invnormal(.975)*_se[d]))<1e-9
    quietly ivdiag, le(99)
    assert r(tf_c)>S[1,7]
    assert r(level)==99
    quietly ivdiag yy x (d=z z2), vce(cluster g)
    matrix M=r(summary)
    assert r(L)==2 & r(N_indep)==30
    assert missing(r(tf_c))
    assert abs(r(b_iv)-1.5)<.25
    assert r(ar_type)==1
    assert r(ar_lb)<1.5 & r(ar_ub)>1.5
    quietly ivregress 2sls yy x (d=z z2), vce(cluster g)
    matrix old=e(b)
    matrix oldv=e(V)
    quietly ivdiag
    assert mreldif(old,e(b))==0
    assert mreldif(oldv,e(V))==0
    assert abs(r(b_iv)-_b[d])<1e-9
    assert abs(r(se_iv)-_se[d])<1e-9
    assert e(sample)==1
    // Preserve the full e(wexp), including its leading equals sign.
    generate double w=wt
    local nweighted=0
    scalar maxdb=0
    scalar maxds=0
    foreach weight in aw pw {
        foreach vc in "robust" "cluster g" {
            foreach instruments in "z" "z z2" {
                quietly ivregress 2sls y x (d=`instruments') [`weight'=w], vce(`vc') small
                matrix wb=e(b)
                matrix wv=e(V)
                local wexpr "`e(wexp)'"
                quietly ivdiag, le(99)
                scalar db=abs(r(b_iv)-_b[d])
                scalar ds=abs(r(se_iv)-_se[d])
                assert db<1e-12 & ds<1e-12
                assert r(level)==99 & r(N)==e(N)
                assert mreldif(wb,e(b))==0 & mreldif(wv,e(V))==0
                assert "`e(wexp)'"=="`wexpr'"
                assert e(sample)==1
                scalar maxdb=max(maxdb,db)
                scalar maxds=max(maxds,ds)
                local ++nweighted
                di "WEIGHT `ab' `weight' `vc' (`instruments') db=" %9.3e db " ds=" %9.3e ds
            }
        }
    }
    assert `nweighted'==8
    di "POSTEST `ab' n=`nweighted' max_db=" %12.6e maxdb " max_dse=" %12.6e maxds
    drop w
    quietly ivdiag yy x (d=z) if g>3 in 1/550 [aw=wt], absorb(fe) vce(cluster g)
    matrix W=r(summary)
    quietly regress yy d x i.fe if g>3 in 1/550 [aw=wt], vce(cluster g)
    assert W[1,1]==e(N)
    assert abs(W[1,2]-_b[d])<1e-9
    assert abs(W[1,3]-_se[d])<1e-9
    quietly ivdiag yy x (d=z) [pw=wt], vce(robust)
    assert r(N)==600
    quietly ivdiag y x (d=z z2), vce(cluster g)
    assert r(ar_type)==4
    capture ivdiag yy x (d=z z2), zfs(g<8)
    assert _rc==198
    capture ivdiag yy x (d=z), zfs(0)
    assert _rc==2000
    capture ivdiag yy x (d=z), vce(bogus)
    assert _rc==198
    // Check both signs and each side of the structural equation separately.
    capture matrix drop scales
    gen double ys=.
    gen double ds=.
    foreach L in 1 2 {
        local ref=cond(`L'==1,"S","M")
        local dep=cond(`L'==1,"y","yy")
        local inst=cond(`L'==1,"z","z z2")
        local mode=cond(`L'==1,"robust","cluster g")
        local inside=cond(`L'==1,2.5,1.5)
        foreach side in y d {
            foreach s in 1e-15 1e-8 1e8 1e9 1e12 1e14 1e15 {
                foreach sign in -1 1 {
                    scalar sy=cond("`side'"=="y",`sign'*`s',1)
                    scalar sd=cond("`side'"=="d",`sign'*`s',1)
                    scalar ratio=sy/sd
                    quietly replace ys=`dep'*sy
                    quietly replace ds=d*sd
                    quietly ivdiag ys x (ds=`inst'), vce(`mode')
                    matrix limits=r(ar_set)
                    assert r(ar_type)==`ref'[1,11] & r(ar_type)==1
                    assert rowsof(limits)==1
                    assert limits[1,1]==r(ar_lb) & limits[1,2]==r(ar_ub)
                    scalar lo=cond(ratio>0,r(ar_lb),r(ar_ub))/ratio
                    scalar hi=cond(ratio>0,r(ar_ub),r(ar_lb))/ratio
                    assert abs(lo-`ref'[1,12])<1e-10
                    assert abs(hi-`ref'[1,13])<1e-10
                    assert abs(r(ar_p0)-`ref'[1,14])<1e-10
                    assert inrange(4*ratio,r(ar_lb),r(ar_ub))==inrange(4,`ref'[1,12],`ref'[1,13])
                    assert !inrange(4*ratio,r(ar_lb),r(ar_ub))
                    assert inrange(`inside'*ratio,r(ar_lb),r(ar_ub))
                    assert abs(r(b_iv)/ratio-`ref'[1,4])<1e-10
                    assert abs(r(se_iv)/abs(ratio)-`ref'[1,5])<1e-10
                    matrix scales=nullmat(scales)\(`L',sy,sd,r(ar_type),r(ar_lb),r(ar_ub),r(ar_p0))
                }
            }
        }
        di "AR scale checks L=`L' | restored endpoints " %17.14f lo " " %17.14f hi " | beta=4 rejected"
    }
    assert rowsof(scales)==56
    matrix colnames scales=L sy sd ar_type ar_lb ar_ub ar_p0
    drop ys ds
    gen double dz=cond(g<8,0,d)
    gen double yz=y+1.5*(dz-d)
    quietly regress yz z x if g<8, vce(robust)
    ivdiag yz x (dz=z), zfs(g<8)
    matrix ZFS=r(summary)
    assert r(pi_zfs)==0 & r(se_pi_zfs)==0
    assert r(N_zfs)==160
    assert abs(r(gamma0)-_b[z])<1e-12
    assert abs(r(se_gamma0)-_se[z])<1e-12
    assert abs(r(b_ltz)-(r(b_iv)-_b[z]/r(pi)))<1e-12
    assert r(se_ltz)>0 & r(se_ltz)<.
    gen double dc=cond(g<8,7,d)
    quietly ivdiag yz x (dc=z), zfs(g<8)
    assert r(pi_zfs)==0 & r(se_pi_zfs)==0
    gen double zbad=cond(g<8,1,z)
    capture ivdiag yz x (dz=zbad), zfs(g<8)
    assert _rc==459
    capture ivdiag yz x (dz=z), zfs(_n<=3)
    assert _rc==459
    drop dc zbad
    if "`ab'"=="off" {
        preserve
        format _all %24.17g
        export delimited using iv_data.csv, replace datafmt
        clear
        matrix T=S\M\W\ZFS
        svmat double T, names(col)
        format _all %24.17g
        export delimited using iv_results.csv, replace datafmt
        clear
        svmat double scales, names(col)
        format _all %24.17g
        export delimited using iv_scales.csv, replace datafmt
        restore
    }
    // Load the installed source explicitly to test its Mata functions.
    if "`ab'"=="off" {
        findfile ivdiag.ado
        local src "`r(fn)'"
        program drop ivdiag
        quietly run "`src'"
    }
    mata: st_matrix("testtf",(_ivdiag_tf(3.84,95),_ivdiag_tf(4,95),_ivdiag_tf(104.67,95),_ivdiag_tf(500,95),_ivdiag_tf(6.670,99),_ivdiag_tf(10,95),_ivdiag_tf(252.342,99)))
    assert missing(testtf[1,1])
    assert testtf[1,2]==18.656
    assert testtf[1,3]==1.96
    assert testtf[1,4]==1.96
    assert testtf[1,5]==91.097
    assert abs(testtf[1,6]-(3.463-.078*(10-9.835)/.418))<1e-12
    assert testtf[1,7]==2.726
    mata: st_matrix("QR",(_ivdiag_quad(1,0,-1) \ _ivdiag_quad(-1,0,1) \ _ivdiag_quad(-1,0,-1) \ _ivdiag_quad(1,0,1) \ _ivdiag_quad(0,1,-2) \ _ivdiag_quad(0,-1,2) \ _ivdiag_quad(1,2,1) \ _ivdiag_quad(0,0,0)))
    assert QR[1,1]==1 & QR[1,2]==-1 & QR[1,3]==1
    assert QR[2,1]==2 & QR[2,3]==-1 & QR[3,2]==1
    assert QR[4,1]==3 & QR[5,1]==4
    assert QR[6,1]==5 & QR[6,3]==2
    assert QR[7,1]==6 & QR[7,2]==2
    assert QR[8,2]==-1 & QR[8,3]==-1
    assert QR[9,1]==3
    quietly regress d x z
    quietly predict double weak, residuals
    quietly ivdiag y x (weak=z)
    assert r(tf_unbounded)==1
    assert inlist(r(ar_type),2,3)
    // Full-sample zero projection. The 25 balanced clusters also have
    // identically zero score sums. Use 27 clusters for a regular AR check.
    clear
    set obs 800
    gen double z=2*mod(_n,2)-1
    gen double d=2*mod(floor((_n-1)/2),2)-1
    gen double noise=2*mod(floor((_n-1)/4),2)-1
    gen double y=z+noise
    gen g=mod(_n,25)
    gen g2=mod(_n,27)
    foreach spec in "robust" "unadjusted" "cluster g" "cluster g2" {
        ivdiag y (d=z), zfs(_n<=240) vce(`spec')
        matrix ar=r(ar_set)
        matrix stage=r(stages)
        matrix firstV=r(V_first)
        assert r(pi)==0 & stage[1,1]==0 & stage[1,2]==1
        assert missing(r(b_iv))
        assert missing(r(se_iv))
        assert missing(r(ci_iv_lb)) & missing(r(ci_iv_ub))
        assert missing(r(se_tf)) & missing(r(tf_c))
        assert missing(r(ci_tf_lb)) & missing(r(ci_tf_ub))
        assert r(tf_unbounded)==1
        assert missing(r(b_ltz))
        assert missing(r(se_ltz))
        assert missing(r(se_ltz_ind))
        assert missing(r(ci_ltz_lb)) & missing(r(ci_ltz_ub))
        assert r(N_zfs)==240 & r(pi_zfs)==0
        assert r(gamma0)==1 & r(se_gamma0)>0 & r(se_gamma0)<.
        assert r(se_pi_zfs)>0 & r(se_pi_zfs)<.
        assert inrange(r(p_gamma0),0,1)
        assert r(b_ols)==0 & !missing(r(se_ols))
        if "`spec'"=="cluster g" {
            assert firstV[1,1]==0 & missing(r(F_eff))
            assert r(ar_type)==4 & "`r(ar_shape)'"=="empty"
            assert missing(r(ar_p0))
            assert rowsof(ar)==1 & missing(ar[1,1]) & missing(ar[1,2])
        }
        else {
            assert r(F_eff)==0 & firstV[1,1]>0
            assert r(ar_type)==2 & "`r(ar_shape)'"=="rays"
            assert inrange(r(ar_p0),0,.05)
            assert r(ar_lb)<0 & r(ar_ub)>0 & r(ar_ub)<.
            assert rowsof(ar)==2 & ar[1,2]==r(ar_lb) & ar[2,1]==r(ar_ub)
        }
        di "ZERO `spec' pi=" r(pi) " b=" r(b_iv) " se=" r(se_iv) ///
            " ltz=" r(b_ltz) " se_ltz=" r(se_ltz) " AR=" r(ar_type)
    }
    display "ROUND `ab' OK"
}
quietly do "other/ivdiag_example.do"
ado uninstall ivdiag, from(PLUS)
capture confirm file "plus/i/ivdiag.ado"
assert _rc==601
display "PASS ivdiag 1.0.0 | cscript | varabbrev off/on | net install/get/uninstall"
log close cert
