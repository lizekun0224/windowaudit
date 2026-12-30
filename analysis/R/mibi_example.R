# Optional derivation of example coordinates used in Figure 3.
suppressPackageStartupMessages({library(data.table);library(RANN)});setDTthreads(1)
d=fread('results/mibi_patients.csv')[setting=='main' & is.finite(rA+rS+rE)]
id=d[order(abs(rS-rE-median(rS-rE))),patient][1]
f=file.path(commandArgs(trailingOnly=TRUE)[1],paste0('patient',id,'_cell_positions.csv'))
x=fread(f);tum=x[cell_type%in%c('Keratin-positive tumor','Tumor'),.(x,y)];s=x[!cell_type%in%c('CD4-T','CD8-T','NK'),.(x,y)]
p=CJ(y=seq(2.5,797.5,by=5),x=seq(2.5,797.5,by=5))
q=as.matrix(p[,.(x,y)])
p[,':='(near=as.numeric(nn2(as.matrix(tum),q,k=1)$nn.dists)<=20,keep=as.numeric(nn2(as.matrix(s),q,k=1)$nn.dists)<=25)]
p[,bin:=floor(x/100)+1000*floor(y/100)]
ref=fread('data/mibi.csv.gz')[patient==id&eligible==TRUE&setting=='main']
p[,eligible:=bin%in%ref$bin]
x[,pos:=floor(x/5)+160*floor(y/5)+1L]
x[,':='(near=p$near[pos],keep=p$keep[pos]&p$eligible[pos])]
x=x[keep==TRUE&cell_type%in%c('CD4-T','CD8-T')]
stopifnot(sum(x$cell_type=='CD4-T')==sum(ref$helper),sum(x$cell_type=='CD8-T')==sum(ref$E+ref$S))
fwrite(p,'data/keren_example_grid.csv.gz')
fwrite(x[,.(patient=id,x,y,cell_type,near)],'data/keren_example_cells.csv')
