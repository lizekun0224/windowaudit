library(windowaudit)
near=function(x,y,tol=1e-6)stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol)))
s=expected_share(1:4,.5)
near(s$EP[1:2],c(1,2/3));near(s$SP[1:2],c(0,1/3))
for(p in c(.1,.37,.85))for(n in 1:12){
 j=0:n;w=dbinom(j,n,p)
 z=expected_share(n,p)
 near(z$SP,weighted.mean(j[j<n]/n,w[j<n]));near(z$EP,weighted.mean(j[j>0]/n,w[j>0]))
}
set.seed(800)
x=rnorm(800);A=runif(800,1,4);B=runif(800,1,4)
N=rpois(800,exp(.4*x+.8));E=rbinom(800,N,plogis(.2*x+log(A/B)));S=N-E
r=audit_window(E,S,A,B,x);s=audit_window(S,E,B,A,x)
near(r$allocation_OR,1/s$allocation_OR[c(1,3,2)])
near(r$rho,-s$rho[c(1,3,2)]);near(r$total_RR,s$total_RR)
near(r$n,c(sum(N>0),sum(S>0),sum(E>0)))
stopifnot(all(is.na(audit_window(E*0,S*0,A,B,x)$rho)))
near(r$allocation_OR[1],conditional_allocation(E,S,A,B,x,standardize=TRUE)$OR)
for(g in c('A','SP','EP')){
 f=conditional_allocation(E,S,A,B,x,g)
 near(f$slope,-conditional_allocation(S,E,B,A,x,switch(g,A='A',SP='EP',EP='SP'))$slope)
 keep=switch(g,A=N>0,SP=S>0,EP=E>0)
 ll=function(par){
  p=plogis(par[1]+par[2]*x+log(A/B))
  norm=switch(g,A=rep(1,length(x)),SP=1-p^N,EP=1-(1-p)^N)
  -sum(dbinom(E[keep],N[keep],p[keep],log=TRUE)-log(norm[keep]))
 }
 q=optim(c(0,0),ll,method="BFGS",control=list(reltol=1e-13),hessian=TRUE)
 near(f$slope,q$par[2],1e-5);near(f$model_se,sqrt(solve(q$hessian)[2,2]),1e-5)
}
bad=try(audit_window(E,S,A,B,x*0),silent=TRUE);stopifnot(inherits(bad,"try-error"))
bad=try(audit_window(E,S,A*0,B,x),silent=TRUE);stopifnot(inherits(bad,"try-error"))
stopifnot(!conditional_allocation(E*0+1,S*0,A,B,x,'EP')$fitted)
t=audit_patients(c('a','a','b','c'),c(1,0,1,NA),c(1,1,0,0),c(0,0,1,1))
near(t$summary$n,2);near(t$summary$discarded_sections,1);near(t$summary$median_delta,0)
set.seed(120)
y=split_diagnostic(c(E,S),as.list(1:800),as.list(801:1600),A,B,x,reps=3,balance=TRUE)
stopifnot(nrow(y)==3,all(y$n_same_S==y$n_same_E & y$n_same_S==y$n_other_S &
                       y$n_same_E==y$n_other_E),all(is.finite(y$same+y$other)))
stopifnot(all(is.na(audit_window(E*0,S*0,A,B,x)$total_RR)))
# Positive scores appear only on double-zero windows: no finite Poisson MLE.
d=c(1,1,0,0,0,0,0,0)
e=c(0,0,1,1,1,0,1,2);s=c(0,0,1,0,1,1,0,1)
z=rep(1,length(d))
stopifnot(is.na(audit_window(e,s,z,z,d)$total_RR[1]))
# Test complete separation, quasi-separation with one mixed row, and overlap.
sp=windowaudit:::separated_fit
stopifnot(sp(cbind(1,-2:2),cbind(c(0,0,1,1,1),c(1,1,1,0,0)),"binomial"))
stopifnot(sp(cbind(1,-2:2),cbind(c(0,0,1,1,1),c(1,1,0,0,0)),"binomial"))
stopifnot(!sp(cbind(1,-2:2),cbind(c(0,1,0,1,1),c(1,0,1,0,0)),"binomial"))
stopifnot(!sp(cbind(1,-2:2),c(0,0,3,0,0),"poisson"))
stopifnot(sp(cbind(1,-2:2),c(1,0,0,0,0),"poisson"))
stopifnot(sp(diag(5),cbind(c(1,0,1,0,1),c(0,1,0,1,0)),"binomial"))
stopifnot(!sp(diag(5),cbind(1:5,5:1),"binomial"))
# Rotating the design or reversing class labels leaves separation unchanged.
ss=cbind(1,1:6,c(1,0,1,1,2,2))
yy=cbind(c(3,1,0,0,0,0),c(0,0,1,2,1,2))
stopifnot(sp(ss,yy,"binomial"),sp(ss%*%matrix(c(2,1,0,0,1,1,1,0,2),3),yy[,2:1],"binomial"))
