suppressPackageStartupMessages(library(data.table));setDTthreads(1)
source('R/core.R');source('R/truncated.R')
# Synthetic experiments on independent windows. One fixed seed per scenario.
set.seed(456789)
p=0.5;n=1:16
fwrite(data.table(n=n,all=p,SP=(p-p^n)/(1-p^n),EP=p/(1-(1-p)^n)),'results/exact.csv')
scenarios=data.table(id=c('no_gradient','sparse','standard','dense','reverse_gradient','real_positive','real_negative','extra_binomial','extra_no_gradient','extra_real_positive','unbalanced'),
  mu=c(2,0.8,2,6,2,2,2,2,2,2,2),RR=c(1,1.5,1.5,1.5,1/1.5,1.5,1.5,1.5,1,1.5,1.5),OR=c(1,1,1,1,1,1.25,.8,1,1,1.25,1),ICC=c(0,0,0,0,0,0,0,.15,.15,.15,0))
# 1000 replicate sections of 400 windows per scenario. Do not use these SEs for spatial observations.
runscenario=function(j){
 t=scenarios[j];set.seed(44556+j)
 sim=function(iter){
  k=400L
  x=rnorm(k);w=if(t$id=='unbalanced')runif(k,.10,.35) else runif(k,.25,.75)
  off=qlogis(w)
  n=rpois(k,t$mu*exp(log(t$RR)*x-log(t$RR)^2/2))
  p=plogis(off+log(t$OR)*x)
  if(t$ICC>0){
    v=1/t$ICC-1;p=rbeta(k,p*v,(1-p)*v)
  }
  E=rbinom(k,n,p)
  a=paired_logit(x,E,n-E,off)
  r=rank_gate(x,E,n-E,w,1-w,cbind(w,1-w))
  cbind(rep=iter,a,partial_rank=c(r,NA_real_,NA_real_))
 }
 d=do.call(rbind,lapply(1:1000,sim))
 data.table(scenario=t$id,truth=log(t$OR),method=rownames(d),iter=d[,1],b=d[,2],se=d[,3],partial_rank=d[,4])
}
lk=if(.Platform$OS.type=='windows')lapply else function(X,FUN)parallel::mclapply(X,FUN,mc.cores=3,mc.set.seed=FALSE)
res=rbindlist(lk(seq_len(nrow(scenarios)),runscenario))
stopifnot(nrow(res)==55000)
z=res[,.(attempted=.N,valid=sum(is.finite(b)),median_OR=exp(median(b,na.rm=TRUE)),bias=mean(b-truth,na.rm=TRUE),rmse=sqrt(mean((b-truth)^2,na.rm=TRUE)),
  reject0=mean(abs(b/se)>qnorm(.975),na.rm=TRUE),coverage=mean(abs((b-truth)/se)<=qnorm(.975),na.rm=TRUE),mc_se=sd(b,na.rm=TRUE)/sqrt(sum(is.finite(b)))),by=.(scenario,method)]
z=merge(scenarios,z,by.x='id',by.y='scenario')
rk=res[is.finite(partial_rank),.(n=.N,median=median(partial_rank),q025=quantile(partial_rank,.025),q975=quantile(partial_rank,.975)),by=.(scenario,method)]
fwrite(rk,'results/synthetic_rank.csv')
fwrite(z,'results/synthetic.csv');fwrite(res,'results/synthetic_replicates.csv.gz')
print(z[id%in%c('standard','extra_binomial','no_gradient','real_positive'),.(id,method,valid,median_OR,bias,rmse,reject0,coverage)],digits=4)
if ('--synthetic-only' %in% commandArgs(TRUE)) quit(save='no', status=0L)
# Cell-resolved reference simulation: only the allocation is redrawn. Original counts, area and score fixed.
imgs=fread('data/imaging.csv');pri=fread('data/prior_imaging.csv')[model=='old'&is.finite(allocation)]
generator=function(j){
 set.seed(67885+j)
 t=imgs[patient==pri$patient[j]];ty=pri$type[j]
 n=t[[paste0(ty,'i')]]+t[[paste0(ty,'o')]]
 x=scale0(t$old);off=log(t$areai/t$areao);p=plogis(off)
 v=sapply(1:500,function(k){
  E=rbinom(length(n),n,p)
  paired_logit(x,E,n-E,off)[,1]
 })
 data.table(patient=t$patient[1],platform=t$platform[1],endpoint=ty,method=rep(rownames(v),ncol(v)),iteration=rep(seq_len(ncol(v)),each=nrow(v)),b=as.vector(v))
}
v=rbindlist(lk(1:nrow(pri),generator))
m=v[,.(n=sum(is.finite(b)),median_beta=median(b,na.rm=TRUE),low=quantile(b,.025,na.rm=TRUE),high=quantile(b,.975,na.rm=TRUE)),by=.(patient,platform,endpoint,method)]
u=m[,.(nfit=sum(n>=450),all=.N,OR=exp(median(median_beta[n>=450])),up=sum(median_beta[n>=450]>0)),by=.(method,endpoint)]
fwrite(v,'results/imaging_sim_replicates.csv.gz');fwrite(m,'results/imaging_sim_cases.csv');fwrite(u,'results/imaging_sim.csv')
print(u,digits=4)
