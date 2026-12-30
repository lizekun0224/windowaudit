# Cross-checks separate from the manuscript and plotting scripts.
suppressPackageStartupMessages(library(data.table));setDTthreads(1)
source('R/core.R')
getr=function(s)fread(paste0('results/',s,'.csv'))
geta=function(s)fread(paste0('data/archive/',s,'.csv'))
close_num=function(x,y,t=1e-7){
 if(!isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=t))){
  print(x);print(y);stop('Reconciliation failed')
 }
}
a=geta('GSE176078_subset_cohort');b=geta('cluster_summary')
stopifnot(sum(a$cells)==100064,sum(a$ccl19)==61630,sum(a$cxcl9)==74690)
close_num(b[state=='C10'&gene=='CCL19',rna],18664)
close_num(b[state=='C10'&gene=='CXCL9',rna],7232)
close_num(b[state=='C10'&gene=='CCL19',share],18664/sum(a[major=='CAFs',ccl19]))
close_num(sum(a[major=='PVL',share19]),31297/61630)
close_num(sum(a[major=='Myeloid',share9]),43412/74690)
v=geta('cluster_patient')[state=='C10'&gene=='CCL19'&is.finite(share)]
stopifnot(nrow(v)==20,sum(v$share>.5)==14)
z=geta('discovery_classification');close_num(z$precision,z$recovered/z$selected);close_num(z$recall,z$recovered/z$original_C10)
q=geta('BH_unique');stopifnot(nrow(q)==90);close_num(q$q_joint,p.adjust(q$p,'BH',n=90L))
cv=geta('cv_samples')[ok==5&buffer==0&type=='CD8']
u=dcast(cv,patient+platform~definition,value.var='additional_gain')[complete.cases(old,both)]
cvd=geta('cv_matched')[buffer==0&type=='CD8']
for(plat in c('pooled','Xenium','CosMx')){
 d=if(plat=='pooled')u else u[platform==plat]
 close_num(median(d$old),cvd[platform==plat,proxy_med]);close_num(median(d$both),cvd[platform==plat,dual_med])
}
cat('PASS   Archived RNA denominators, classification, spatial q and matched CV.\n')
w=fread('data/visium.csv.gz');p=getr('visium_patients')[analysis=='expanded'&panel=='C10']
g=getr('visium_rank')[analysis=='expanded'&panel=='C10'];old=geta('window_diagnostic')[scope=='expanded_four']
for(ty in c('CD8','NK')){
 close_num(g[celltype==ty,A],old[celltype==ty,rhoAll])
 close_num(g[celltype==ty,SP],old[celltype==ty,rhoPositive])
 x=p[celltype==ty];dif=x$rS-x$rE
 close_num(median(dif),g[celltype==ty,SP_EP])
 close_num(2*pbinom(min(sum(dif>0),sum(dif<0)),length(dif),.5),g[celltype==ty,p_sign])
}
stopifnot(all(g$n==c(43,44)),all(g$up==c(36,33)),all(g$cross==c(24,15)))
close_num(g$p_holm,p.adjust(g$p_sign,'holm'))
close_num(w[gsm=='GSM10144998',c(.N,sum(CD8i>0&CD8o==0),sum(CD8o>0&CD8i==0),sum(CD8o>0&CD8i>0),sum(CD8o+CD8i==0))],c(1807,303,443,559,502))
stopifnot(nrow(w)==65559,uniqueN(w$gsm)==120)
for(tag in c('split','balanced')){
 v=fread(paste0('results/',tag,'_sections.csv.gz'))
 stopifnot(uniqueN(v$replicate)==200,all(v[,.N,by=.(gsm,celltype)]$N==200))
 if(tag=='balanced')stopifnot(all(v$nSS==v$nSE&v$nSE==v$nOS&v$nOS==v$nOE))
 ua=getr(paste0(tag,'_patients'))[reps>=160]
 for(ty in c('CD8','NK')){
   d=ua[celltype==ty];row=getr(paste0(tag,'_summary'))[set=='all'&celltype==ty]
   close_num(c(median(d$same),median(d$opposite),median(d$atten),sum(d$atten>0)),unlist(row[,.(coupled,other,change,up)]))
 }
}
cat('PASS   Original and reciprocal filters, denominators and split counts.\n')
stopifnot(uniqueN(fread('data/mibi.csv.gz')$patient)==40,uniqueN(fread('data/imc_images.csv')$id)==693)
im=getr('imc_patients')[setting=='main'&exposure=='CD4'&is.finite(rA+rS+rE)]
stopifnot(nrow(im)==107,sum(im$n_rank)==111,sum(im$rS-im$rE>1e-10)==80,sum(im$rS-im$rE< -1e-10)==24)
# Separate implementation with conventional GLM and explicit dummy variables for every image.
for(plat in c('MIBI','IMC')){
 t=fread(paste0('data/',tolower(plat),'.csv.gz'))[eligible==TRUE&setting=='main']
 if(plat=='MIBI')t[,image:=patient]
 t[,':='(X=scale0(log1p(helper*1e4/(A+B))),area=scale0(A/(A+B)),off=log(A/B))]
 rules=list(A=t$E+t$S>0,SP=t$S>0,EP=t$E>0)
 keep=lapply(rules,function(k)t[which(k),.(ok=sum(E)>0&&sum(S)>0&&.N>1),by=image][ok==TRUE,image])
 common=Reduce(intersect,keep)
 y=getr('pooled_sensitivity')[platform==plat&scope=='shared']
 for(nm in names(rules)){
  tt=t[which(rules[[nm]])][image%in%common]
  # Cross-check against an ordinary GLM parameterization with image indicators.
  ref=glm(cbind(E,S)~0+factor(image)+X+area+offset(off),data=tt,family=binomial(),control=glm.control(maxit=60))
  stopifnot(ref$converged)
  close_num(coef(ref)['X'],y[gate==nm,log_OR],1e-6)
  close_num(c(nrow(tt),uniqueN(tt$patient),uniqueN(tt$image)),unlist(y[gate==nm,.(windows,patients,images)]))
 }
 bo=fread(paste0('results/pooled_boot_',plat,'_shared.csv.gz'))
 stopifnot(nrow(bo)==1999);close_num(bo$SP-bo$EP,bo$diff)
 close_num(quantile(bo$diff,c(.025,.975)),c(y$boot_low[1],y$boot_high[1]))
}
cat('PASS   Independent image-indicator GLMs and patient bootstrap contrasts (both platforms).\n')
tt=getr('source_patient')[set=='CAF' & eligible==TRUE]
stopifnot(nrow(tt)==48,all(tt$folds==5))
for(ty in c('CD8','NK'))for(ge in c('CXCL9','CCL19')){
 u=tt[type==ty&marker==ge]
 s=getr('source_summary')[set=='CAF'&platform=='all'&type==ty&marker==ge]
 close_num(c(exp(median(u$beta)),100*median(1-u$ext_dev/u$bg_dev),sum(u$ext_dev<u$bg_dev)),c(s$RR,s$cv_gain,s$cv_pos))
}
z=getr('synthetic');stopifnot(nrow(z)==55,all(z$valid==1000))
close_num(z[id=='standard'&method=='All',median_OR],.993,1e-3)
close_num(z[id=='standard'&method=='Splus',median_OR],1.242,1e-3)
close_num(z[id=='standard'&method=='Eplus',median_OR],.800,1e-3)
cat('PASS   Source analysis and synthetic reference results.\n')
capture.output(sessionInfo(),file='results/sessionInfo.txt')
