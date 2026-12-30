# Technical sensitivity. Run after visium.R. Ranks and normalizers are computed exactly as in rank_gate.
suppressPackageStartupMessages({library(data.table);library(Matrix)})
source('R/core.R');setDTthreads(1)
equal_length='--balance'%in%commandArgs(trailingOnly=TRUE)
suffix=if(equal_length)'balanced' else 'split'
d=fread('data/visium.csv.gz')
m=fread('data/sections.csv',colClasses=c(cohort='character'))[stage=='Expanded']
prior=fread('data/prior_diagnostic.csv')[original_complete==TRUE&gsm%in%m$gsm]
cd8=c('CD8A','CD8B'); nk=c('KLRD1','KLRC1','KLRF1','NCR1','SH2D1B','GNLY')
ep=c('KRT8','KRT18','KRT19','KRT17','KRT5','KRT14','KRT7','KRT6A','EPCAM','MUC1','CDH1')
ca=c('COL1A1','DCN','LUM','COL1A2','COL3A1','COL6A1','COL6A2','PDGFRA')
adj=function(w,r){
 h=expand.grid(dr=(-r):r,dc=(-2*r):(2*r))
 h=h[(h$dr+h$dc)%%2==0&abs(h$dr)+abs(h$dc)<=2*r,]
 key=w$V3*500+w$V4
 j=match(as.vector(outer(key,h$dr*500+h$dc,'+')),key)
 i=rep(seq_len(nrow(w)),nrow(h));u=!is.na(j)
 sparseMatrix(i=i[u],j=j[u],x=1,dims=c(nrow(w),nrow(w)))
}
one=function(i){
 id=m$gsm[i];t=d[gsm==id];f=readRDS(paste0('data/expr/',id,'.rds'));x=f$x;w=f$w;lib=w$umi
 cnt=function(g)colSums(x[intersect(rownames(x),g),,drop=FALSE])
 a=adj(w,1);b=adj(w,2);h=log1p(cnt(ep)/lib*1e4)-log1p(cnt(ca)/lib*1e4)
 z=h+as.numeric(a%*%h)/rowSums(a);inn=z>median(z);ids=match(t$barcode,w$V1)
 I=b[ids,,drop=FALSE]%*%Diagonal(x=as.numeric(inn));O=b[ids,,drop=FALSE]%*%Diagonal(x=as.numeric(!inn))
 stopifnot(all(I%*%lib==t$li),all(O%*%lib==t$lo))
 K=with(t,cbind(li,lo,stroma,epi,epi2))
 y=t$C10;A=t$li;B=t$lo
 onetype=function(ty) {
  set.seed(63725+i*2+as.integer(ty=='NK'))
  v=cnt(if(ty=='CD8')cd8 else nk)
  E=t[[paste0(ty,'i')]];S=t[[paste0(ty,'o')]]
  stopifnot(all(I%*%v==E),all(O%*%v==S))
  nt=200L;non=which(v>0)
  H=matrix(rbinom(length(non)*nt,v[non],.5),ncol=nt)
  ei=as.matrix(I[,non,drop=FALSE]%*%H);si=as.matrix(O[,non,drop=FALSE]%*%H)
  rank1=function(k,Y){
   if(sum(k)<=ncol(K)+2)return(NA_real_)
   z=qr(cbind(1,apply(K[k,,drop=FALSE],2,rank)))
   v=qr.resid(z,apply(cbind(Y,y)[k,,drop=FALSE],2,rank))
   if(min(apply(v,2,sd))<1e-9)return(NA_real_)
   cor(v[,1],v[,2])
  }
  assess=function(e,s,f,g){
   pos=e+s>0;u=e/A*1e6;v=s/B*1e6;R=u/(u+v)
   sameS=pos&s>0;sameE=pos&e>0;otherS=pos&g>0;otherE=pos&f>0
   if(equal_length){
    small=min(sum(sameS),sum(sameE),sum(otherS),sum(otherE))
    u=runif(length(pos))
    thin=function(w){ii=which(w);take=rep(FALSE,length(w));take[ii[order(u[ii])[seq_len(small)]]]=TRUE;take}
    sameS=thin(sameS);sameE=thin(sameE);otherS=thin(otherS);otherE=thin(otherE)
   }
   c(A=rank1(pos,R),sameS=rank1(sameS,R),sameE=rank1(sameE,R),otherS=rank1(otherS,R),otherE=rank1(otherE,R),
     n=sum(pos),nSS=sum(sameS),nSE=sum(sameE),nOS=sum(otherS),nOE=sum(otherE))
  }
  v=as.data.table(t(sapply(seq_len(nt),function(j){
    e=ei[,j];s=si[,j];f=E-e;g=S-s
    (assess(e,s,f,g)+assess(f,g,e,s))/2
  })))
  v[,':='(cohort=m$cohort[i],patient=m$patient[i],gsm=id,celltype=ty,replicate=seq_len(.N))]
 }
 rbindlist(lapply(prior[gsm==id,celltype],onetype))
}
if(.Platform$OS.type=='windows')z=rbindlist(lapply(seq_len(nrow(m)),one)) else z=rbindlist(parallel::mclapply(seq_len(nrow(m)),one,mc.cores=3,mc.set.seed=FALSE))
stopifnot(nrow(z)==200*nrow(prior))
fwrite(z,paste0('results/',suffix,'_sections.csv.gz'))
# Require identical contributing sections and both directions in a retained replicate.
p=z[,lapply(.SD,mean),by=.(cohort,patient,celltype,replicate),.SDcols=c('A','sameS','sameE','otherS','otherE','n','nSS','nSE','nOS','nOE')]
p[,':='(same=sameS-sameE,opposite=otherS-otherE,atten=(sameS-sameE)-(otherS-otherE))]
p[,valid:=is.finite(A+same+opposite)]
u=p[,c(list(reps=sum(valid)),lapply(.SD,function(a)median(a[valid]))),by=.(cohort,patient,celltype),.SDcols=c('A','sameS','sameE','otherS','otherE','same','opposite','atten','n','nSS','nSE','nOS','nOE')]
fwrite(u,paste0('results/',suffix,'_patients.csv'))
combined=rbind(copy(u)[,set:='all'],copy(u[cohort!='351843'])[,set:='without_351843'],copy(u[cohort=='351843'])[,set:='only_351843'])
a=combined[reps>=160,.(n=.N,nSame=sum(same>0),nOpp=sum(opposite>0),coupled=median(same),other=median(opposite),change=median(atten),up=sum(atten>0),median_SS=median(nSS/n),median_SE=median(nSE/n),median_OS=median(nOS/n),median_OE=median(nOE/n)),by=.(set,celltype)]
fwrite(a,paste0('results/',suffix,'_summary.csv'))
if(equal_length)stopifnot(all(z$nSS==z$nSE & z$nOS==z$nOE & z$nSS==z$nOS))
print(a,digits=4)
