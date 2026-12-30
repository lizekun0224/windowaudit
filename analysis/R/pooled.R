# Lower-threshold sensitivity to informative image selection.
# Common slope with separate unpenalized image intercepts; FWL profile score, working binomial.
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
source('R/core.R')
ratio_fit=function(d,field,mask){
 z=d[which(mask)]
 z=z[,if(sum(E)>0&&sum(S)>0&&.N>1) .SD,by=image]
 setorder(z,image,bin)
 g=match(z$image,unique(z$image));gid=unique(z$image)
 id=z$patient[!duplicated(g)]
 X=cbind(x=z$X,area=z$area);n=z$E+z$S
 off=log(z$A/z$B)
 bygroup=function(y)rowsum(y,g,reorder=FALSE)
 tot=bygroup(n)[,1];T=bygroup(z$E)[,1]
 a=qlogis(T/tot)-bygroup(off*n)[,1]/tot
 b=c(0,0)
 for(i in 1:100){
   p=plogis(as.numeric(a[g]+off+X%*%b))
   w=n*p*(1-p);s=bygroup(w)[,1]
   m=bygroup(w*X)/s;V=X-m[g,,drop=FALSE]
   r=z$E-n*p
   inv=solve(crossprod(V,w*V))
   db=as.numeric(inv%*%crossprod(V,r))
   da=bygroup(r)[,1]/s-as.numeric(m%*%db)
   fac=max(1,max(abs(c(db,da)))/2)
   a=a+da/fac;b=b+db/fac
   if(max(abs(c(da,db)))<1e-9)break
 }
 stopifnot(i<100,max(abs(bygroup(r)))<1e-6,max(abs(crossprod(V,r)))<1e-6)
 meat=bygroup(V*r)
 # Effect of reweighting an image. Sum by patient later.
 inf=meat%*%inv
 list(f=field,ids=gid,pt=id,t=z,v=data.table(patient=id,image=gid,inf=inf[,1],iw11=bygroup(w*V[,1]^2)[,1]),
      alli=g,xx=X,off=off,total=n,B=b,A=a,win=nrow(z),N=sum(n))
}
bootfit=function(f,mul) {
 plus=mul[match(f$pt,names(mul))]
 if(anyNA(plus))stop("Invalid bootstrap weights")
 g=f$alli;n=f$total;X=f$xx
 idx=which(plus[g]>0)
 y=f$t$E[idx];off=f$off[idx];n=n[idx];X=X[idx,,drop=FALSE]
 a=f$A[plus>0];wts=plus[g[idx]]
 g=match(g[idx],which(plus>0));b=f$B
 bygroup=function(y)rowsum(y,g,reorder=FALSE)
 for(i in 1:30){
   p=plogis(as.numeric(a[g]+off+X%*%b))
   w=n*p*(1-p);s=bygroup(w)[,1];m=bygroup(w*X)/s
   V=X-m[g,,drop=FALSE];r=y-n*p
   db=as.numeric(solve(crossprod(V,w*wts*V),crossprod(V,wts*r)))
   da=bygroup(r)[,1]/s-as.numeric(m%*%db)
   a=a+da;b=b+db
   if(max(abs(c(da,db)))<1e-7)return(b[1])
 }
 NA_real_
}
subsets=function(d,platform,scope,nrep){
 groups=gate_ids(d$E,d$S)
 o=lapply(names(groups),function(j)ratio_fit(d,j,groups[[j]]));names(o)=names(groups)
 if(scope%in%c('shared','varying')){
   common=Reduce(intersect,lapply(o,function(f) f$ids))
   if(scope=='varying'){
    vary=Reduce(intersect,lapply(o,function(f)f$t[,.(ok=diff(range(X))>1e-8),by=image][ok==TRUE,image]))
    common=intersect(common,vary)
   }
   o=lapply(names(groups),function(j)ratio_fit(d,j,groups[[j]]&d$image%in%common))
   names(o)=names(groups)
 }
 contrast=o$SP$B[1]-o$EP$B[1]
 sc=rbind(copy(o$SP$v),copy(o$EP$v)[,inf:= -inf])
 g=sc[,.(s=sum(inf)),by=patient]
 se=sqrt(sum(g$s^2)*nrow(g)/(nrow(g)-1))
 wt=sort(unique(unlist(lapply(o,function(z)z$pt))))
 B=function(k){
  set.seed(5403L+k)
  mult=tabulate(sample.int(length(wt),replace=TRUE),nbins=length(wt));names(mult)=wt
  h=vapply(o,function(f)bootfit(f,mult),numeric(1));c(h,diff=unname(h[2]-h[3]))
 }
 if(.Platform$OS.type=='windows')b=do.call(rbind,lapply(1:nrep,B))else b=do.call(rbind,parallel::mclapply(1:nrep,B,mc.cores=3,mc.set.seed=FALSE))
 stopifnot(all(is.finite(b)))
 q=apply(b,2,quantile,c(.025,.975),na.rm=TRUE)
 x=rbindlist(lapply(o,function(h)data.table(gate=h$f,windows=h$win,images=length(h$ids),patients=uniqueN(h$pt),target_count=h$N,log_OR=h$B[1],OR=exp(h$B[1]),OR_lower=exp(q[1,h$f]),OR_upper=exp(q[2,h$f]))))
 x[,':='(platform=platform,scope=scope,delta=contrast,se=se,lower=contrast-qnorm(.975)*se,upper=contrast+qnorm(.975)*se,boot_low=q[1,4],boot_high=q[2,4],nboot=nrep)]
 fwrite(as.data.table(b),paste0('results/pooled_boot_',platform,'_',scope,'.csv.gz'))
 x
}
out=list();flow=list()
for(platform0 in c('MIBI','IMC')){
 isM=platform0=='MIBI';f=if(isM)'mibi' else 'imc'
 d=fread(paste0('data/',f,'.csv.gz'))[setting=='main' & eligible==TRUE]
 if(isM)d[,image:=patient]
 d[,patient:=as.character(patient)]
 d[,':='(X=scale0(log1p(helper*1e4/(A+B))),area=scale0(A/(A+B)))]
 n=d[,.(n=.N,h=sum(helper>0),informative=sum(E+S>0),target=sum(E+S),near=sum(E>0),far=sum(S>0)),by=.(patient,image)]
 req=list(structural=n$n>=1,structural12=n$n>=12,informative12=n$informative>=12,CD4_5=n$informative>=12&n$h>=5,complete=n$informative>=12&n$h>=5&n$near>=5&n$far>=5)
 flow[[platform0]]=rbindlist(lapply(names(req),function(mask)n[req[[mask]],.(platform=platform0,stage=mask,nimage=.N,npatient=uniqueN(patient),nwindow=sum(n),target=sum(target),median_target=median(target))]))
 for(scope0 in c('available','shared','varying')){
  key=paste(platform0,scope0)
  out[[key]]=subsets(d,platform0,scope0,1999L)
  print(out[[key]][,.(platform,scope,gate,windows,images,patients,OR,delta,se,boot_low,boot_high)],digits=4)
 }
}
fwrite(rbindlist(out),'results/pooled_sensitivity.csv')
fwrite(rbindlist(flow),'results/eligibility.csv')
