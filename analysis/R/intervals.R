suppressPackageStartupMessages(library(data.table));source('R/core.R')
setDTthreads(2)
# Two-sided central, distribution-free order-statistic intervals for a patient median.
# Exact under continuity, conservative with ties, unadjusted confidence level.
interval=function(v) {
  v=sort(v[is.finite(v)]);n=length(v)
  if(!n)return(NULL)
  k=max(c(0,which(pbinom(0:(n-1),n,.5)<=.025)))
  pos=sum(v>1e-10);neg=sum(v< -1e-10)
  list(n=n,pos=pos,neg=neg,med=median(v),low=if(k>0)v[k] else -Inf,high=if(k>0)v[n+1-k]else Inf,k=k,conf=1-2*pbinom(k-1,n,.5),sign_p=if(pos+neg)binom.test(pos,pos+neg,.5)$p.value else 1)
}
sets=list()
collect=function(t,ids,family){
 u=copy(t);u[,label:=do.call(paste,c(.SD,sep='_')),.SDcols=ids]
 r=u[is.finite(rA+rS+rE)]
 g=u[is.finite(bA+bS+bE)]
 out=list()
 metrics=function(z,A,S,E,kind){
   if(!nrow(z))return(NULL)
   v=z[[A]];a=z[[S]];b=z[[E]]
   variables=list(all=v,SP=a,EP=b,gap=a-b,SP_A=a-v,EP_A=b-v,abundance=z$total)
   rbindlist(lapply(names(variables),function(h){
    z[,value:=variables[[h]]]
    z[,interval(value),by=label][,':='(stat=h,analysis=kind,dataset=family)]
   }))
 }
 rbindlist(list(metrics(r,'rA','rS','rE','rank'),metrics(g,'bA','bS','bE','logit')))
}
protein_only='--protein-only' %in% commandArgs(TRUE)
if (!protein_only) {
v=fread('results/visium_patients.csv')
sets[['vis']]=collect(v[panel=='C10'],c('analysis','celltype'),'Visium')
}
m=fread('results/mibi_patients.csv')
sets[['mibi']]=collect(m,'setting','MIBI')
if (!protein_only) {
g=fread('results/imaging_patients.csv');g[,bA:=allocation]
sets[['img']]=collect(g[is.finite(allocation)],c('model','type'),'Xenium_CosMx')
}
if(file.exists('results/imc_patients.csv')){
 i=fread('results/imc_patients.csv')
 sets[['imc']]=collect(i,c('setting','exposure'),'IMC')
}
a=rbindlist(sets)
a[,holm:=NA_real_]
if (!protein_only) a[dataset=='Visium'&label%in%c('expanded_CD8','expanded_NK')&stat=='gap'&analysis=='rank',holm:=p.adjust(sign_p,'holm',n=2)]
fwrite(a,'results/median_intervals.csv')
print(a[label%in%c('expanded_CD8','expanded_NK','without_351843_CD8','without_351843_NK','initial_CD8','initial_NK','main','main_CD4','main_fibro','main_cxcl12')&stat=='gap',.(dataset,label,analysis,n,pos,neg,med,low,high,sign_p,holm)],digits=4)
