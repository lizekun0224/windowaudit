# Logit model for two columns (intercept + standardized score).
# If a side has to be detected, write that side as the successes.
# Pr(Y>0 | N)=1-(1-p)^N. Terms with N=1 carry no information after selection.
logit2=function(x,y,n,off,condition=FALSE){
  use=if(condition)y>0 & n>=2 else n>0
  y=y[use];n=n[use];off=off[use];x=x[use]
  if(length(x)<4||sd(x)<1e-10||!all(is.finite(x))||any(y>n|y<0))return(c(b=NA_real_,se=NA_real_))
  b=0;a=0
  for(iter in 1:45) {
    p=plogis(a+b*x+off)
    if(any(p<1e-13|p>1-1e-13))break
    mu=n*p;v=mu*(1-p)
    if(condition){
      logz=n*log1p(-p);mu=mu/(-expm1(logz))
      v=mu*(1-p-mu*exp(logz))
    }
    w=sum(v);xs=sum(v*x);xxs=sum(v*x*x);det=w*xxs-xs^2
    if(!is.finite(det)||det<=1e-11)break
    r=y-mu;u=sum(r);u1=sum(x*r)
    da=(u*xxs-u1*xs)/det;db=(u1*w-u*xs)/det
    step=max(1,abs(da),abs(db))
    a=a+da/step;b=b+db/step
    if(abs(da)+abs(db)<1e-8)return(c(b=b,se=sqrt(w/det)))
  }
  c(b=NA_real_,se=NA_real_)
}
paired_logit=function(x,E,S,off){
  n=E+S
  s=S>0;e=E>0
  r=rbind(All=logit2(x,E,n,off),
    Splus=logit2(x[s],E[s],n[s],off[s]),
    Eplus=logit2(x[e],E[e],n[e],off[e]),
    Sconditional=logit2(x,S,n,-off,TRUE)*c(-1,1),
    Econditional=logit2(x,E,n,off,TRUE))
  r
}
