# Optional rebuild from Keren cell positions (NIPMAP revision e25345145dfb48c980bb295e7a5e65b3e04071a2).
# Rscript R/mibi_extract.R /path/to/NIPMAP/TMENS_analysis/data/cell_positions_data
suppressPackageStartupMessages({library(data.table);library(RANN)});setDTthreads(1)
src=commandArgs(trailingOnly=TRUE)[1];files=list.files(src,pattern='^patient[0-9]+_cell_positions.csv$',full.names=TRUE)
ids=as.integer(sub('^patient([0-9]+)_.*','\\1',basename(files)));stopifnot(setequal(ids,setdiff(1:41,30)),length(ids)==40)
one=function(f){
 t=fread(f);id=ids[match(f,files)];stopifnot(all(t$x>=0&t$x<800&t$y>=0&t$y<800))
 px=CJ(y=seq(2.5,797.5,5),x=seq(2.5,797.5,5))
 t[,cell:=floor(x/5)+160*floor(y/5)+1L]
 tumor=t[cell_type%chin%c("Keratin-positive tumor","Tumor"),.(x,y)]
 if(nrow(tumor)==0L)return(NULL)
 support=t[!cell_type%chin%c('CD4-T','CD8-T','NK'),.(x,y)]
 q=as.matrix(px[,.(x,y)])
 px[,tum_dist:=as.numeric(nn2(as.matrix(tumor),q,k=1)$nn.dists)]
 px[,tissue:=as.numeric(nn2(as.matrix(support),q,k=1)$nn.dists)<=25]
 px[,CD4:=tabulate(t[cell_type=='CD4-T',cell],nbins=.N)]
 px[,CD8:=tabulate(t[cell_type=='CD8-T',cell],nbins=.N)]
 stopifnot(sum(px$CD8)==sum(t$cell_type=='CD8-T'),sum(px$CD4)==sum(t$cell_type=='CD4-T'))
 grid=function(size,shift,radius,key){
  v=px[tissue==TRUE&x>=shift&x<800-shift&y>=shift&y<800-shift]
  v[,':='(bin=floor((x-shift)/size)+1000*floor((y-shift)/size),near=tum_dist<=radius)]
  z=v[,.(A=25*sum(near),B=25*sum(!near),E=sum(CD8[near]),S=sum(CD8[!near]),helper=sum(CD4)),by=bin]
  z[,':='(patient=id,setting=key,eligible=A+B>=size*size/2&A>=.1*(A+B)&B>=.1*(A+B),nSection=nrow(t))]
  z
 }
 rbind(grid(100,0,20,'main'),grid(100,0,15,'d15'),grid(100,0,25,'d25'),grid(80,0,20,'size80'),grid(100,50,20,'shift'))
}
d=rbindlist(lapply(files,one))
setorder(d,patient,setting,bin)
fwrite(d,'data/mibi.csv.gz')
print(d[setting=='main',.(N=uniqueN(patient),cells=sum(unique(d[,.(patient,nSection)])$nSection),usable=sum(eligible),CD8=sum((E+S)[eligible]))])
