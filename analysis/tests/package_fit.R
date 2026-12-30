# Cross-check package estimates against the independently scripted analysis data.
suppressPackageStartupMessages(library(data.table));setDTthreads(1)
args=commandArgs(trailingOnly=TRUE)
if(length(args)) .libPaths(c(args[1],.libPaths()))
library(windowaudit)
stopifnot(as.character(packageVersion("windowaudit"))=="0.1.1")
zn=function(x){x=as.numeric(scale(x));x[!is.finite(x)]=0;x}
eq=function(x,y,tol=1e-7) stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol)))
d=fread("data/visium.csv.gz")
m=fread("data/sections.csv",colClasses=c(cohort="character"))[stage=="Expanded"]
v=fread("results/visium_sections.csv")[panel=="C10" & stage=="Expanded" & original_complete==TRUE]
for(k in seq_len(nrow(v))) {
 t=d[gsm==v$gsm[k]]
 A=t$li;B=t$lo;E=t[[paste0(v$celltype[k],"i")]];S=t[[paste0(v$celltype[k],"o")]]
 rc=cbind(A,B,t$stroma,t$epi,t$epi2)
 gc=cbind(zn(A/(A+B)),zn(log(A+B)),zn(log1p(t$epi)),zn(log1p(t$epi2)),zn(log1p(t$stroma)))
 f=audit_window(E,S,A,B,t$C10,gc,rc)
 eq(f$rho,c(v$rA[k],v$rS[k],v$rE[k]))
 eq(f$allocation_OR,exp(c(v$bA[k],v$bS[k],v$bE[k])))
 eq(f$total_RR[1],exp(v$total[k]))
}
for(ty in c('CD8','NK')){
 h=v[celltype==ty]
 z=audit_patients(paste(h$cohort,h$patient),h$rA,h$rS,h$rE)$summary
 g=fread('results/median_intervals.csv')[dataset=='Visium' & analysis=='rank' & label==paste0('expanded_',ty) & stat=='gap']
 eq(c(z$n,z$median_delta,z$lower,z$upper,z$p_sign),c(g$n,g$med,g$low,g$high,g$sign_p))
}
cat('PASS   Package rank, total and allocation estimates on',nrow(v),'paired section-endpoint records.\n')
# Rebuild one overlap-aware thinning example and compare with the fast matrix implementation.
s=readLines('R/split.R')
eval(parse(text=paste(s[seq_len(grep('^one=function',s)-1)],collapse='\n')))
id='GSM10144998';i=match(id,m$gsm)
t=d[gsm==id];a=readRDS(paste0('data/expr/',id,'.rds'));x=a$x;w=a$w;lib=w$umi
cnt=function(g)colSums(x[intersect(rownames(x),g),,drop=FALSE])
q=adj(w,1);b=adj(w,2);h=log1p(cnt(ep)/lib*1e4)-log1p(cnt(ca)/lib*1e4)
z=h+as.numeric(q%*%h)/rowSums(q);inn=z>median(z);ids=match(t$barcode,w$V1)
tt=summary(b[ids,,drop=FALSE]);I=split(tt$j[inn[tt$j]],tt$i[inn[tt$j]]);O=split(tt$j[!inn[tt$j]],tt$i[!inn[tt$j]])
K=with(t,cbind(li,lo,stroma,epi,epi2))
for(bl in c(FALSE,TRUE)){
 set.seed(63725+i*2)
 r=split_diagnostic(as.numeric(cnt(cd8)),I,O,t$li,t$lo,t$C10,K,200L,bl)
 d0=fread(paste0('results/',if(bl)'balanced' else 'split','_sections.csv.gz'))[gsm==id&celltype=='CD8']
 eq(r$same,d0$sameS-d0$sameE);eq(r$other,d0$otherS-d0$otherE)
}
cat('PASS   Package replay of 200 ordinary and 200 size-matched P12 splits.\n')
