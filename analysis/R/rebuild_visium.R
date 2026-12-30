source("R/core.R");zn=scale0
suppressPackageStartupMessages({library(data.table);library(Matrix)})
setDTthreads(2);set.seed(9572)
p0=fread('data/panels.csv')
pan=split(p0$gene,p0$state)
pan$penCAF=c("PDPN","APOD","SLC38A5")
pan$NOX4set=c("NOX4","SFRP2","HTRA3","TWIST2")
pan$LOXL2="LOXL2"
g1=pan$C10;g0=pan$C01
genes=unique(c(unlist(pan),'CCL19','CXCL12','VCAM1','RBP5','CD74','ADAM12','FNDC1','MDK'))
std=function(a){y=scale(a);y[!is.finite(y)]=0;y}
vec=as.numeric
rankmat=function(z)apply(z,2,rank)
write0=function(x,t)fwrite(x,paste0("res/",t,".csv"))
ep=c('KRT8','KRT18','KRT19','KRT17','KRT5','KRT14','KRT7','KRT6A','EPCAM','MUC1','CDH1')
caf=c('COL1A1','DCN','LUM','COL1A2','COL3A1','COL6A1','COL6A2','PDGFRA')
nk=c('KLRD1','KLRC1','KLRF1','NCR1','SH2D1B','GNLY')
cd8=c('CD8A','CD8B')
epi=ep;nk2=setdiff(nk,'GNLY')
# radius 1/2 hex-lattice neighborhoods including self
adj=function(w,r,hd=FALSE){
 d=expand.grid(dr=(-r):r,dc=(-2*r):(2*r))
 d=d[(d$dr+d$dc)%%2==0 & abs(d$dr)+abs(d$dc)<=2*r,]
 if(hd){R=if(r==1)2 else 4;d=expand.grid(dr=(-R):R,dc=(-R):R);d=d[d$dr^2+d$dc^2<=(R-0.1)^2,]}
 key=w$V3*500+w$V4
 j=match(as.vector(outer(key,d$dr*500+d$dc,'+')),key)
 i=rep(seq_len(nrow(w)),nrow(d));u=!is.na(j)
 sparseMatrix(i=i[u],j=j[u],x=1,dims=c(nrow(w),nrow(w)))
}

m=fread("data/sections.csv",colClasses=c(cohort="character"))
pn=pan[grep("^C[0-9][0-9]$",names(pan))]

wlist=list()
for (j in seq_len(nrow(m))){
 id=m$gsm[j];d=readRDS(paste0('data/expr/',id,'.rds'));w=d$w;lib=w$umi;x=d$x
 cnt=function(g)colSums(x[intersect(rownames(x),g),,drop=F])
 a=adj(w,1);b=adj(w,2)
 spot=function(g)log1p(cnt(g)/lib*1e4)
 h=spot(epi)-spot(caf);z=h+vec(a%*%h)/rowSums(a);inn=z>median(z);out=!inn
 ni=vec(b%*%as.numeric(inn));no=vec(b%*%as.numeric(out)); ids=which(out & vec(a%*%as.numeric(inn))>=1&ni>=4&no>=4)
 if(length(ids)<2)next
 I=b[ids,,drop=F]%*%Diagonal(x=as.numeric(inn));O=b[ids,,drop=F]%*%Diagonal(x=as.numeric(out))
 li=vec(I%*%lib);lo=vec(O%*%lib)
 counts=function(g)cbind(vec(I%*%cnt(g)),vec(O%*%cnt(g)))
 rates=function(g)counts(g)/cbind(li,lo)*1e6
 ep1=rates(epi);ca=rates(caf)
 geometry=ep1[,1]>ep1[,2]&ca[,2]>ca[,1]
 markers=intersect(g1,rownames(x));Y=log1p(as.matrix(O%*%t(x[markers,,drop=F]))*1e5/lo)
 ix=which(geometry)
 if(length(ix)<25)next
 markers=intersect(unique(unlist(pn)),rownames(x))
 Y=log1p(as.matrix(O[ix,,drop=F]%*%t(x[markers,,drop=F]))*1e5/lo[ix])
 scores=lapply(pn,function(gs){
    v=Y[,intersect(colnames(Y),gs),drop=F]
    ok=colSums(v>0)>=max(4,.05*nrow(v))&apply(v,2,sd)>1e-8
    if(sum(ok)<3)return(rep(NA_real_,nrow(Y)))
    zn(rowMeans(std(v)))
 })
 c8=counts(cd8)[ix,]; nkm=counts(nk)[ix,]
 wlist[[id]]=cbind(data.table(gsm=id,barcode=w$V1[ids[ix]],row=w$V3[ids[ix]],col=w$V4[ids[ix]],li=li[ix],lo=lo[ix],epi=ep1[ix,1],epi2=ep1[ix,2],stroma=ca[ix,2],CD8i=c8[,1],CD8o=c8[,2],NKi=nkm[,1],NKo=nkm[,2]),as.data.table(scores))
}
w=rbindlist(wlist)
stopifnot(!anyDuplicated(w[,.(gsm,barcode)]),!any(w$li<=0|w$lo<=0))
print(w[,.(n=.N,sections=uniqueN(gsm),scored=sum(!is.na(C10)))])
print(colSums(!is.na(w)))
fwrite(w,'data/visium.csv.gz',compress='gzip')
