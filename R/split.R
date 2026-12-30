split_diagnostic <- function(counts, index_E, index_S, exposure_E, exposure_S,
                             score, rank_controls = NULL, reps = 200L,
                             balance = FALSE) {
  # A molecule is drawn once per source spot even if many windows share that spot.
  stopifnot(is.numeric(counts),all(is.finite(counts)),all(counts>=0 & counts==round(counts)),
            length(reps)==1L, reps>=1, is.finite(reps), reps==round(reps),
            length(balance)==1,is.logical(balance),!is.na(balance),
            is.list(index_E),is.list(index_S),
            length(index_E)==length(score), length(index_S)==length(score),
            length(exposure_E)==length(score), length(exposure_S)==length(score),
            all(exposure_E>0 & exposure_S>0),all(is.finite(c(score,exposure_E,exposure_S))),
            length(score)>=5,sd(score)>0)
  check_idx=function(v) is.numeric(v) && length(v)>0 && !anyDuplicated(v) &&
          all(is.finite(v)) && all(v==round(v) & v>=1 & v<=length(counts))
  stopifnot(all(vapply(c(index_E,index_S),check_idx,logical(1))),
            !length(intersect(unlist(index_E),unlist(index_S))))
  k=length(score)
  K=if(is.null(rank_controls))matrix(nrow=k,ncol=0) else as.matrix(rank_controls)
  stopifnot(nrow(K)==k,all(is.finite(K)))
  tot=function(idx,y) vapply(idx,function(u)sum(y[u]),numeric(1))
  E=tot(index_E,counts);S=tot(index_S,counts)
  ind=which(counts>0)
  draws=matrix(0,nrow=length(counts),ncol=reps)
  if(length(ind))draws[ind,]=stats::rbinom(length(ind)*reps,counts[ind],.5)
  assess=function(e,s,f,g){
    keep=e+s>0
    gates=list(keep&s>0,keep&e>0,keep&g>0,keep&f>0)
    if(balance) {
      nw=min(vapply(gates,sum,numeric(1)))
      u=stats::runif(length(e))
      gates=lapply(gates,function(j){
        v=which(j);out=rep(FALSE,length(e))
        out[v[order(u[v])[seq_len(nw)]]]=TRUE
        out
      })
    }
    rho=vapply(gates,function(j){
      if(sum(j)<=ncol(K)+2L)return(NA_real_)
      a=e[j]/exposure_E[j]*1e6;b=s[j]/exposure_S[j]*1e6
      z=if(ncol(K))qr(cbind(1,apply(K[j,,drop=FALSE],2,rank))) else qr(matrix(1,sum(j),1))
      v=qr.resid(z,apply(cbind(a/(a+b),score[j]),2,rank))
      if(min(apply(v,2,sd))<1e-9)return(NA_real_)
      cor(v[,1],v[,2])
    },numeric(1))
    c(same=rho[1]-rho[2],other=rho[3]-rho[4],
      n_same_S=sum(gates[[1]]),n_same_E=sum(gates[[2]]),
      n_other_S=sum(gates[[3]]),n_other_E=sum(gates[[4]]))
  }
  res=t(vapply(seq_len(reps),function(j){
    e=tot(index_E,draws[,j]);s=tot(index_S,draws[,j])
    (assess(e,s,E-e,S-s)+assess(E-e,S-s,e,s))/2
  },numeric(6)))
  as.data.frame(res)
}
