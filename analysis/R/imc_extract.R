# Optional rebuild. Rscript R/imc_extract.R /path/to/SingleCells.csv
# Table inside the Zenodo record 5850952 from Danenberg et al.
suppressPackageStartupMessages({library(data.table); library(RANN)});setDTthreads(2)
filename=commandArgs(trailingOnly=TRUE)[1]
z=fread(filename,select=c('ImageNumber','metabric_id','cellPhenotype','is_epithelial','is_tumour','is_normal','is_dcis','is_hotAggregate','Location_Center_X','Location_Center_Y','CXCL12'))
setnames(z,c('ImageNumber','metabric_id','cellPhenotype','Location_Center_X','Location_Center_Y','CXCL12'),c('image','id','label','x','y','prot'))
print(z[,.N,by=.(is_normal,is_tumour,is_dcis,is_hotAggregate)])
k=z[is_tumour==1 & is_normal==0 & is_dcis==0 & is_hotAggregate==0 & !is.na(id) & !id%in%c('','NA','None','Unknown') & is.finite(x+y)]
print(k[,.N,by=label])
print(k[,.(N=.N,n=uniqueN(id),images=uniqueN(image))])
observed=k[,.(id=id[1],ids=uniqueN(id),cells=.N,n_epi=sum(is_epithelial==1),x_max=max(x),y_max=max(y)),by=image]
stopifnot(all(observed$ids==1),all(k$is_epithelial%in%0:1),all(k$x>=0),all(k$y>=0))
fwrite(observed,'data/imc_images.csv')
one=function(t){
 tumor=t[is_epithelial==1,.(x,y)]
 if(!nrow(tumor))return(NULL)
 t[,target:=label=="CD8^{+} T cells"]
 t[,helper:=label=="CD4^{+} T cells"]
 t[,fibro:=grepl('^(Myofibroblasts|Fibroblasts)',label)]
 t[,nk:=grepl('NK cells',label,fixed=TRUE)]
 support=t[target==FALSE&helper==FALSE&nk==FALSE,.(x,y)]
 if(!nrow(support))return(NULL)
 nx=floor(max(t$x)/5);ny=floor(max(t$y)/5)
 if(nx<16L||ny<16L)return(NULL)
 pix=CJ(y=seq(2.5,5*ny-2.5,5),x=seq(2.5,5*nx-2.5,5))
 a=t[x<nx*5&y<ny*5]
 a[,cell:=floor(x/5)+nx*floor(y/5)+1L]
 q=as.matrix(pix[,.(x,y)])
 pix[,tum_dist:=as.numeric(nn2(as.matrix(tumor),q,k=1)$nn.dists)]
 pix[,tissue:=as.numeric(nn2(as.matrix(support),q,k=1)$nn.dists)<=25]
 pix[,CD4:=tabulate(a[helper==TRUE,cell],nbins=.N)]
 pix[,CD8:=tabulate(a[target==TRUE,cell],nbins=.N)]
 pix[,Fib:=tabulate(a[fibro==TRUE,cell],nbins=.N)]
 pix[,CX:=0.]
 m=a[fibro==TRUE,.(v=sum(prot)),by=cell]
 if(nrow(m))pix[m$cell,CX:=m$v]
 stopifnot(sum(pix$CD8)==sum(a$target),sum(pix$CD4)==sum(a$helper),sum(pix$Fib)==sum(a$fibro),abs(sum(pix$CX)-sum(a[fibro==TRUE,prot]))<1e-5)
 grid=function(size,shift,radius,key){
  xm=shift+size*floor((max(t$x)-shift)/size);ym=shift+size*floor((max(t$y)-shift)/size)
  v=pix[tissue==TRUE&x>=shift&x<xm&y>=shift&y<ym]
  if(!nrow(v))return(NULL)
  v[,':='(bin=floor((x-shift)/size)+1000*floor((y-shift)/size),near=tum_dist<=radius)]
  z=v[,.(A=25*sum(near),B=25*sum(!near),E=sum(CD8[near]),S=sum(CD8[!near]),helper=sum(CD4),fibro=sum(Fib),CX=sum(CX)),by=bin]
  z[,':='(patient=t$id[1],image=t$image[1],setting=key,eligible=A+B>=size*size/2 & A>=.1*(A+B) & B>=.1*(A+B))]
  z
 }
 rbindlist(list(grid(100,0,20,'main'),grid(100,0,15,'d15'),grid(100,0,25,'d25'),grid(80,0,20,'size80'),grid(100,50,20,'shift')))
}
sec=split(k,by='image')
if(.Platform$OS.type=='windows')d=rbindlist(lapply(sec,one)) else d=rbindlist(parallel::mclapply(sec,one,mc.cores=3))
setorder(d,patient,image,setting,bin)
fwrite(d,'data/imc.csv.gz')
print(d[setting=='main',.(N=uniqueN(patient),images=uniqueN(image),usable=sum(eligible),CD8=sum((E+S)[eligible]))])
