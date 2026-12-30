suppressPackageStartupMessages(library(data.table));setDTthreads(2);set.seed(37281)
source('R/core.R')
d=fread('data/mibi.csv.gz')
stopifnot(uniqueN(d$patient)==40, !anyDuplicated(d[,.(patient,setting,bin)]))
one=function(t){
 a=t[eligible==TRUE]
 A=a$A;B=a$B;E=a$E;S=a$S;h=a$helper
 sc=log1p(h/(A+B)*1e4)
 n=length(A)
 z=data.table(patient=t$patient[1],setting=t$setting[1],structural=n,informative=sum(E+S>0),SP=sum(S>0),EP=sum(E>0),hpos=sum(h>0),ones=sum(E+S==1),CD8=sum(E+S),CD4=sum(h),eligible=FALSE,rA=NA_real_,rS=NA_real_,rE=NA_real_,total=NA_real_,bA=NA_real_,bS=NA_real_,bE=NA_real_)
 if(sum(E+S>0)<12 || min(sum(E>0),sum(S>0),sum(h>0))<5 ||sd(sc)<1e-8)return(z)
 X=cbind(1,scale0(sc),scale0(A/(A+B)))
 r=rank_gate(sc,E,S,A,B,cbind(A,B));b=count_gate(X,E,S,A,B)
 z[,':='(eligible=TRUE,rA=r[1],rS=r[2],rE=r[3],total=b[1],bA=b[2],bS=b[3],bE=b[4])]
 z
}
z=rbindlist(lapply(split(d,by=c('patient','setting')),one))
fwrite(z,'results/mibi_patients.csv')
r=z[is.finite(rA+rS+rE),c(patient_stats(rA,rS,rE,9999L),list(win=sum(structural),info=sum(informative),SPsum=sum(SP),EPsum=sum(EP),one=sum(ones),abundance=exp(median(total,na.rm=TRUE)),corr=cor(total,rS-rE,method='spearman',use='complete.obs'))),by=setting]
b=z[is.finite(bA+bS+bE),c(patient_stats(bA,bS,bE,9999L),list(abundance=exp(median(total)),corr=cor(total,bS-bE,method='spearman'))),by=setting]
fwrite(r,'results/mibi_rank.csv');fwrite(b,'results/mibi_glm_log.csv')
print(z[,.(n=.N,eligible=sum(eligible),rank=sum(is.finite(rA+rS+rE)),glm=sum(is.finite(bA+bS+bE))),by=setting])
print(r[,.(setting,n,A,SP,EP,SP_EP,up,cross,low,high,p_sign,abundance,corr)],digits=4)
print(b[,.(setting,n,A=exp(A),SP=exp(SP),EP=exp(EP),SP_EP,up,cross,low,high,p_sign,abundance,corr)],digits=4)
