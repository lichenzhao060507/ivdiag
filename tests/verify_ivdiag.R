# Read the exports beside this script, whether launched from tests/ or the root.
script <- grep("^--file=", commandArgs(FALSE), value=TRUE)
if (length(script)) setwd(dirname(sub("^--file=", "", script[1])))
options(digits=16)
cat(R.version.string,"\n")
data <- read.csv("iv_data.csv")
s <- read.csv("iv_results.csv")
sc <- read.csv("iv_scales.csv")
factors <- c(1e-15,1e-8,1e8,1e9,1e12,1e14,1e15)
stopifnot(nrow(sc)==56L, !anyDuplicated(sc[c("L","sy","sd")]))
E <- numeric()
check <- function(label,a,b){
 stopifnot(length(a)==length(b),all(is.finite(c(a,b))))
 err <- max(abs(a-b))
 cat(label,format(err,scientific=TRUE),"\n")
 E <<- c(E,err)
}
for (j in 1:3){
 a <- if(j==3) subset(data,g>3 & seq_len(nrow(data))<=550) else data
 n <- nrow(a); w <- if(j==3) a$wt else rep(1,n)
 X <- if(j==3) model.matrix(~x+factor(fe),a) else model.matrix(~x,a)
 fwl <- function(v) lm.wfit(X,v,w)$residuals
 y <- fwl(if(j==1) a$y else a$yy)
 d <- fwl(a$d)
 Z <- if(j==2) cbind(fwl(a$z),fwl(a$z2)) else matrix(fwl(a$z))
 L <- ncol(Z); Q <- crossprod(Z,w*Z)
 p <- solve(Q,crossprod(Z,w*d)); r <- solve(Q,crossprod(Z,w*y))
 h <- drop(Z%*%p)
 iv <- sum(w*h*y)/sum(w*h*d)
 groups <- if(j==1) seq_len(n) else a$g
 G <- length(unique(groups))
 adj <- function(df) if(j==1) n/df else G/(G-1)*(n-1)/df
 sandwich <- function(S,df) crossprod(rowsum(S,groups))*adj(df)
 stage <- function(v) sandwich((w*v*Z)%*%solve(Q),n-ncol(X)-L)
 V <- stage(d-h)
 F <- sum(w*h^2)/sum(diag(V%*%Q))
 se <- sqrt(sandwich(matrix(w*h*(y-iv*d)/sum(w*h*d)),n-ncol(X)-1))
 check(paste("2SLS, SE, effective F",j),c(iv,se,F),unlist(s[j,c("b_iv","se_iv","F_eff")]))
 AR <- function(b){
   e <- y-b*d
   m <- r-b*p
   drop(crossprod(m,solve(stage(e-drop(Z%*%m)),m)))
 }
 q <- qchisq(.95,L)
 check("AR p(0)",pchisq(AR(0),L,lower.tail=FALSE),s$ar_p0[j])
 if(L==1){
   # Direct expansion of the scalar score test using separate residual fits.
   u <- y-drop(Z%*%r); v <- d-h
   vv <- drop(stage(v)); uu <- drop(stage(u)); uv <- drop(stage(u+v)-vv-uu)/2
   roots <- sort(Re(polyroot(c(r^2-q*uu,-2*r*p+2*q*uv,p^2-q*vv))))
   # Local brackets from LMMP Table 3A for these two fixtures.
   knots <- c(10.253,10.711,11.214,11.766,12.374)
   tf <- approx(knots,c(3.385,3.309,3.234,3.161,3.090),xout=F)$y
   check("tF and adjusted SE",c(tf,se*tf/qnorm(.975)),c(s$tf_c[j],s$se_tf[j]))
 } else {
   roots <- sapply(c(-10,10),function(end) uniroot(function(x) AR(x)-q,sort(c(iv,end)),tol=1e-13)$root)
 }
 check(paste("AR boundaries",j),roots,c(s$ar_lb[j],s$ar_ub[j]))
 if(j<=2){
   # Refit the null regression in the rescaled data at each candidate.
   # The search coordinate is the original beta, so absolute tolerances
   # have the same meaning for both signs and all unit conversions.
   scj <- subset(sc,L==j)
   stopifnot(nrow(scj)==28L,all(scj$ar_type==1),
     setequal(scj$sy[scj$sd==1],c(factors,-factors)),
     setequal(scj$sd[scj$sy==1],c(factors,-factors)))
   gaps <- numeric(nrow(scj))
   for(i in seq_len(nrow(scj))){
     zc <- scj[i,]; ratio <- zc$sy/zc$sd
     ys <- (if(j==1) a$y else a$yy)*zc$sy
     ds <- a$d*zc$sd
     statistic <- function(null){
       t <- fwl(null)
       m <- solve(Q,crossprod(Z,t))
       drop(crossprod(m,solve(stage(t-drop(Z%*%m)),m)))
     }
     test <- function(beta) statistic(ys-(beta*ratio)*ds)-q
     middle <- if(j==1) 2.5 else 1.5
     stopifnot(statistic(ds)>q,test(middle)<0,test(4)>0,
               middle*ratio>=zc$ar_lb,middle*ratio<=zc$ar_ub,
               4*ratio<zc$ar_lb || 4*ratio>zc$ar_ub)
     actual <- sort(c(zc$ar_lb,zc$ar_ub)/ratio)
     refit <- c(uniroot(test,c(-10,middle),tol=1e-13)$root,
                uniroot(test,c(middle,10),tol=1e-13)$root)
     gaps[i] <- max(abs(c(actual-roots,actual-refit,
                   zc$ar_p0-pchisq(test(0)+q,L,lower.tail=FALSE))))
   }
   stopifnot(max(gaps)<1e-10)
   check(paste("scaled AR endpoints and p(0), 28 cases, L =",L),gaps,rep(0,28))
   cat("Scaled null decisions L =",L,": all 28 reject beta=4 and retain",middle,"\n")
 }
 if(j==1){
   keep <- a$g<8; dat0 <- a[keep,]
   rf <- lm(y~x+z,dat0); fs <- lm(d~x+z,dat0)
   gamma <- unname(coef(rf)["z"])
   z0 <- resid(lm(z~x,dat0)); influence <- z0*resid(rf)/sum(z0^2)
   sg <- sqrt(sum(influence^2)*nrow(dat0)/df.residual(rf))
   ltz <- (r-gamma)/p
   score <- drop(Z)*(y-drop(ltz)*d-drop(Z)*gamma)/sum(Z^2)
   score[keep] <- score[keep]-influence
   sl <- sqrt(sum(score^2)*n/(n-3))/abs(p)
   check("ZFS, LTZ and joint SE",c(gamma,sg,coef(fs)["z"],ltz,sl,sqrt(se^2+(sg/p)^2)),
         unlist(s[j,c("gamma0","se_gamma0","pi_zfs","b_ltz","se_ltz","se_ltz_ind")]))
 }
}
# Exact zero first stage. Stack the full and subset OLS normal equations
# and take the gradient of (reduced form - direct effect)/first stage.
stopifnot(all(data$dz[data$g<8]==0),s$pi_zfs[4]==0,s$se_pi_zfs[4]==0)
full <- lm(cbind(yz,dz)~x+z,data)
subfit <- lm(yz~x+z,data,subset=g<8)
influence <- function(model){
   x <- model.matrix(model)
   resid(model)*drop(x%*%solve(crossprod(x))[,"z"])
}
score <- cbind(influence(full),direct=0)
score[data$g<8,3] <- influence(subfit)
pi.full <- unname(coef(full)["z","dz"])
direct <- unname(coef(subfit)["z"])
beta <- unname((coef(full)["z","yz"]-direct)/pi.full)
grad <- c(1,-beta,-1)/pi.full
covariance <- crossprod(score)*nrow(data)/df.residual(full)
se.ltz <- sqrt(drop(crossprod(grad,covariance%*%grad)))
delta <- c(beta,se.ltz)-c(s$b_ltz[4],s$se_ltz[4])
cat("Constant-treatment ZFS: LTZ =",beta,"joint SE =",se.ltz,"\n")
check("Constant-treatment ZFS LTZ and SE",delta,c(0,0))
stopifnot(max(abs(delta))<1e-12)
cat("MAX_ABS_ERROR",format(max(E),scientific=TRUE),"\n")
stopifnot(max(E)<1e-12)
cat("PASS ivdiag independent R checks\n")
