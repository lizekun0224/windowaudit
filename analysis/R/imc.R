suppressPackageStartupMessages(library(data.table));setDTthreads(2);set.seed(31964)
source('R/core.R')
d=fread('data/imc.csv.gz');m=fread('data/imc_images.csv')
stopifnot(!anyDuplicated(d[,.(patient,image,setting,bin)]))
one=function(t,what){
 a=t[eligible==TRUE]
 if(what=='cxcl12')a=a[fibro>0]
 A=a$A;B=a$B;E=a$E;S=a$S
 h=switch(what,CD4=a$helper,fibro=a$fibro,cxcl12=a$CX/a$fibro)
 sc=if(what=='cxcl12')asinh(h) else log1p(h/(A+B)*1e4)
 n=length(A)
 z=data.table(patient=t$patient[1],image=t$image[1],setting=t$setting[1],exposure=what,structural=n,informative=sum(E+S>0),SP=sum(S>0),EP=sum(E>0),hpos=sum(h>0),ones=sum(E+S==1),CD8=sum(E+S),eligible=FALSE,rA=NA_real_,rS=NA_real_,rE=NA_real_,total=NA_real_,bA=NA_real_,bS=NA_real_,bE=NA_real_)
 if(sum(E+S>0)<12 || min(sum(E>0),sum(S>0),sum(h>0))<5 ||sd(sc)<1e-8)return(z)
 X=cbind(1,scale0(sc),scale0(A/(A+B)));K=cbind(A,B)
 if(what=='cxcl12'){
  X=cbind(X,scale0(log1p(a$fibro/(A+B)*1e4)));K=cbind(K,a$fibro/(A+B))
 }
 r=rank_gate(sc,E,S,A,B,K);b=count_gate(X,E,S,A,B)
 z[,':='(eligible=TRUE,rA=r[1],rS=r[2],rE=r[3],total=b[1],bA=b[2],bS=b[3],bE=b[4])]
 z
}
z=rbindlist(lapply(split(d,by=c('image','setting')),function(t)rbindlist(lapply(if(t$setting[1]=='main')c('CD4','fibro','cxcl12') else 'CD4',function(what)one(t,what)))))
fwrite(z,'results/imc_sections.csv')
# Each estimator uses the same core set for all three gates, before patient averaging.
keys=c('setting','patient','exposure')
r=z[is.finite(rA+rS+rE),c(list(n_rank=.N,r_total=mean(total),win=sum(structural),info=sum(informative),SPn=sum(SP),EPn=sum(EP),ones=sum(ones),CD8=sum(CD8)),lapply(.SD,mean)),by=keys,.SDcols=c('rA','rS','rE')]
b=z[is.finite(bA+bS+bE),c(list(n_glm=.N),lapply(.SD,mean)),by=keys,.SDcols=c('total','bA','bS','bE')]
p=merge(r,b,by=keys,all=TRUE)
fwrite(p,'results/imc_patients.csv')
a=p[is.finite(rA+rS+rE),c(patient_stats(rA,rS,rE,9999L),list(images=sum(n_rank),win=sum(win),info=sum(info),SPn=sum(SPn),EPn=sum(EPn),ones=sum(ones),CD8=sum(CD8),abundance=exp(median(r_total,na.rm=TRUE)),corr=cor(r_total,rS-rE,method='spearman',use='complete.obs'))),by=.(setting,exposure)]
b=p[is.finite(bA+bS+bE),c(patient_stats(bA,bS,bE,9999L),list(images=sum(n_glm),abundance=exp(median(total)),corr=cor(total,bS-bE,method='spearman'))),by=.(setting,exposure)]
fwrite(a,'results/imc_rank.csv');fwrite(b,'results/imc_glm_log.csv')
print(m[,.(images=.N,ID=uniqueN(id),N=sum(cells))])
print(a[,.(setting,exposure,n,A,SP,EP,SP_EP,up,cross,low,high,p_sign,abundance,corr)],digits=4)
print(b[,.(setting,exposure,n,A=exp(A),SP=exp(SP),EP=exp(EP),SP_EP,up,cross,low,high,p_sign,abundance,corr)],digits=4)
