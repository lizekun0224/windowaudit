suppressPackageStartupMessages(library(data.table));setDTthreads(2)
source('R/core.R')
imgs=merge(fread('data/imaging.csv'),fread('data/sources.csv'),by=c('patient','bin'))
stopifnot(nrow(imgs)==9653,all(imgs$caf==imgs$af),all(imgs$uv==imgs$u))
# Predict counts within held-out spatial strips in the same specimen.
seqfit=function(x,y,area,tr,te){
 if(sum(te)==0||sum(tr)<max(20L,2*ncol(x))||sum(y[tr])==0)return(NA_real_)
 xt=x[tr,,drop=FALSE]
 cen=colMeans(xt);s=apply(xt,2,sd)
 # Only constant nuisance terms may be removed. Need the last tested covariate.
 take=is.finite(s)&s>1e-8
 if(!tail(take,1L))return(NA_real_)
 z=cbind(1,sweep(sweep(x[,take,drop=FALSE],2,cen[take],'-'),2,s[take],'/'))
 f=tryCatch(suppressWarnings(glm.fit(z[tr,,drop=FALSE],y[tr],family=poisson(),offset=log(area[tr]),control=glm.control(maxit=70))),error=function(e)NULL)
 if(is.null(f)||!f$converged||f$boundary||any(!is.finite(f$coefficients)))return(NA_real_)
 mu=exp(as.vector(z[te,,drop=FALSE]%*%f$coefficients)+log(area[te]))
 if(any(mu<=0|!is.finite(mu)))return(NA_real_)
 sum(poisson()$dev.resids(y[te],mu,rep(1,sum(te))))
}
analyse=function(t,type,set,marker) {
 gene=if(marker=='CCL19')'19' else '9'
 k=if(set=='CAF')'caf' else 'clean'
 y=t[[paste0(type,'i')]]+t[[paste0(type,'o')]]
 area=t$areai+t$areao;den=t[[paste0('total',gene)]];num=t[[paste0(k,gene)]]
 f=ifelse(den>0,num/den,0)
 # Sums exclude all annotated T, CD8, NK, NKT, and B cells in stromal tiles.
 base=cbind(frac=t$areai/area,ep=log1p(t$epi/area),af=log1p(t$af/t$areao),vas=log1p(t$vas/area),depth=log1p(t$u/t$af),
          my=log1p(t$myel/t$areao),cells=log1p(t$source_cells/t$areao),lib=log1p(t$source_umi/t$source_cells),IFN=t$IFN)
 if(set=='strict')base=cbind(base,clean=t$pure/t$af)
 bg=cbind(base,det9=as.numeric(t$total9>0),det19=as.numeric(t$total19>0),rna9=log1p(t$total9),rna19=log1p(t$total19))
 full=cbind(bg,f=f)
 X=cbind(1,scale0(f),apply(bg,2,scale0))
 enough=sum(num>0)>=10&&sum(den-num>0)>=10&&sum(y>0)>=20&&sd(f)>1e-9&&sd(qr.resid(qr(X[,-2]),X[,2]))>=.15
 a=data.table(patient=t$patient[1],platform=t$platform[1],type=type,set=set,marker=marker,n=nrow(t),n_caf=sum(num>0),n_other=sum(den-num>0),y=sum(y),eligible=enough,beta=NA_real_,sdf=sd(f),folds=0L,base_dev=NA_real_,bg_dev=NA_real_,ext_dev=NA_real_)
 if(!enough)return(a)
 slope=safe_glm(X,y,log(area),poisson())
 xy=cbind(t$bin%%1e5,t$bin%/%1e5);pos=xy[,which.max(apply(xy,2,function(v)diff(range(v))))]
 cuts=unique(quantile(pos,(1:4)/5,type=1));fold=1L+rowSums(outer(pos,cuts,'>'))
 out=t(sapply(1:5,function(j){
   te=fold==j
   if(!any(te))return(rep(NA_real_,3))
   tr=pos<min(pos[te])-1|pos>max(pos[te])+1
   vapply(list(base,bg,full),function(x)seqfit(x,y,area,tr,te),numeric(1))
 }))
 z=colSums(out)
 a[,':='(beta=slope,folds=sum(complete.cases(out)),base_dev=z[1],bg_dev=z[2],ext_dev=z[3])]
 a
}
all=list()
for(t in split(imgs,by='patient'))for(k in c('CD8','NK'))for(g in c('CCL19','CXCL9'))for(m in c('CAF','strict'))all[[length(all)+1]]=analyse(t,k,m,g)
r=rbindlist(all);r[,':='(bg_gain=100*(1-bg_dev/base_dev),source_gain=100*(1-ext_dev/bg_dev))]
fwrite(r,'results/source_patient.csv')
z=rbind(r,copy(r)[,platform:='all'])
s=z[is.finite(beta),.(n=.N,up=sum(beta>0),RR=exp(median(beta)),RR25=exp(quantile(beta,.25)),RR75=exp(quantile(beta,.75)),p_sign=binom.test(sum(beta>0),.N)$p.value,n_cv=sum(is.finite(source_gain)),bg_gain=median(bg_gain,na.rm=T),cv_gain=median(source_gain,na.rm=T),cv_pos=sum(source_gain>0,na.rm=T),cv_min=min(source_gain,na.rm=T),cv_max=max(source_gain,na.rm=T)),by=.(type,set,marker,platform)]
s[platform=='all'&set=='CAF',p_holm:=p.adjust(p_sign,'holm',n=4)]
fwrite(s,'results/source_summary.csv')
print(s[set=='CAF'|platform=='all',.(type,set,marker,platform,n,up,RR,p_holm,n_cv,cv_pos,bg_gain,cv_gain)],digits=4)
