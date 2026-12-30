# A raw share identity, separated from exposure-normalized empirical estimates.
expected_share <- function(n, p = 0.5) {
  stopifnot(is.numeric(n), length(n) > 0, all(is.finite(n)), all(n >= 1 & n == round(n)),
            is.numeric(p), length(p) %in% c(1, length(n)), all(is.finite(p)), all(p > 0 & p < 1))
  prob = rep_len(p, length(n))
  SP = prob * (-expm1((n-1)*log(prob))) / (-expm1(n*log(prob)))
  EP = prob / (-expm1(n*log1p(-prob)))
  data.frame(n = n, A = prob, SP = SP, EP = EP)
}
conditional_allocation <- function(E, S, exposure_E, exposure_S, score,
                                   gate = c("A", "SP", "EP"), standardize = FALSE) {
  gate = match.arg(gate)
  stopifnot(all(vapply(list(E,S,exposure_E,exposure_S,score),length,integer(1)) == length(E)),
            all(is.finite(c(E,S,exposure_E,exposure_S,score))), length(E)>=5L,
            all(E>=0 & S>=0 & E==round(E) & S==round(S)), all(exposure_E>0 & exposure_S>0),
            sd(score)>0, is.logical(standardize),length(standardize)==1, !is.na(standardize))
  x=if(standardize)scale0(score) else score
  n=E+S
  off=log(exposure_E/exposure_S)
  if(gate=='SP'){
    r=logit2(x,S,n,-off,TRUE)*c(-1,1)
    kept=S>0 & n>=2
  }else{
    r=logit2(x,E,n,off,gate=='EP')
    kept=if(gate=='EP') E>0 & n>=2 else n>0
  }
  data.frame(gate=gate, informative=sum(kept), slope=unname(r[1]), OR=unname(exp(r[1])),
             model_se=unname(r[2]), fitted=unname(all(is.finite(r))))
}
audit_patients <- function(patient, A, SP, EP) {
  stopifnot(all(vapply(list(A,SP,EP),length,integer(1)) == length(patient)),length(A)>0L,
            !anyNA(patient),is.numeric(A),is.numeric(SP),is.numeric(EP))
  keep=is.finite(A+SP+EP)
  if(!any(keep))stop("No sections have three finite values.")
  ix=split(which(keep),as.character(patient[keep]))
  avg=function(y)vapply(ix,function(i)mean(y[i]),numeric(1))
  t=data.frame(patient=names(ix),sections=lengths(ix),A=avg(A),SP=avg(SP),EP=avg(EP),
               row.names=NULL)
  t$delta=t$SP-t$EP
  d=sort(t$delta);n=length(d)
  k=max(c(0,which(pbinom(0:(n-1),n,.5)<=.025)))
  up=sum(d>1e-10);down=sum(d< -1e-10)
  p=if(up+down>0)binom.test(up,up+down)$p.value else 1
  s=data.frame(n=n,A=median(t$A),SP=median(t$SP),EP=median(t$EP),median_delta=median(d),
    lower=if(k>0)d[k] else -Inf,upper=if(k>0)d[n+1-k]else Inf,
    above=up,below=down,tied=n-up-down,p_sign=p,discarded_sections=sum(!keep))
  list(patients=t,summary=s)
}
plot_audit <- function(result, ylab="Partial rank correlation", ...) {
  m=as.matrix(result$patients[,c("EP","A","SP")])
  stopifnot(is.numeric(m),nrow(m)>0,all(is.finite(m)))
  plot(1:3,rep(0,3),xlim=c(.8,3.2),ylim=range(c(0,m)),xaxt="n",xlab="",
       ylab=ylab,type="n",bty="n",...)
  axis(1,at=1:3,labels=c("E detected","Either","S detected"),tick=FALSE)
  abline(h=0,col="#B6C3CA",lty=2)
  for(i in seq_len(nrow(m)))lines(1:3,m[i,],col=adjustcolor("#446477",alpha.f=.3))
  med=apply(m,2,median)
  lines(1:3,med,lwd=2,col="#12384B")
  points(1:3,med,pch=21,bg=c("#B65320","#17374A","#087A76"),cex=1.3,col="white")
  invisible(result)
}
