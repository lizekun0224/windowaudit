# The diagnostics accept non-negative integer counts and positive measures of exposure.
# In a paired window, E is epithelial, S stromal. A denotes all informative pairs.
scale0 <- function(x) {x=as.numeric(scale(x));x[!is.finite(x)]=0;x}
safe_glm <- function(X,y,offset,family) {
  if(sum(y)==0||!nrow(X)||any(!is.finite(X)))return(NA_real_)
  if(qr(X)$rank<=qr(X[,-2,drop=FALSE])$rank)return(NA_real_)
  if(!identical(separated_fit(X,y,family$family),FALSE))return(NA_real_)
  g=tryCatch(suppressWarnings(glm.fit(x=X,y=y,family=family,offset=offset,control=glm.control(maxit=70))),error=function(e) NULL)
  if(is.null(g)||!isTRUE(g$converged)||isTRUE(g$boundary)||!is.finite(g$coefficients[2]))return(NA_real_)
  if(family$family=='binomial'&&any(g$fitted.values<1e-12|g$fitted.values>1-1e-12))return(NA_real_)
  unname(g$coefficients[2])
}
gate_ids <- function(E,S) list(A=E+S>0,SP=S>0,EP=E>0)
rank_gate <- function(score,E,S,A,B,controls) {
  # Match the legacy CPM transformation, including order of floating point arithmetic.
  I=E/A*1e6;O=S/B*1e6;R=I/(I+O)
  vapply(gate_ids(E,S),function(k) {
    if(sum(k)<=ncol(controls)+2L)return(NA_real_)
    z=if(ncol(controls))qr(cbind(1,apply(controls[k,,drop=FALSE],2,rank)))else qr(matrix(1,sum(k),1))
    y=qr.resid(z,apply(cbind(R,score)[k,,drop=FALSE],2,rank))
    if(min(apply(y,2,sd))<1e-9)return(NA_real_)
    cor(y[,1],y[,2])
  },numeric(1))
}
count_gate <- function(X,E,S,A,B) {
  al=vapply(gate_ids(E,S),function(k) safe_glm(X[k,,drop=FALSE],cbind(E,S)[k,,drop=FALSE],log(A[k]/B[k]),binomial()),numeric(1))
  c(total=safe_glm(X,E+S,log(A+B),poisson()),al)
}
# Public single-section entry point. Use only after structural window definition.
audit_window <- function(E,S,exposure_E,exposure_S,score,controls=NULL,rank_controls=controls) {
  stopifnot(all(vapply(list(E,S,exposure_E,exposure_S,score),length,integer(1))==length(E)),length(E)>=5L,
            all(is.finite(c(E,S,exposure_E,exposure_S,score))),all(E>=0&S>=0&E==round(E)&S==round(S)),
            all(exposure_E>0&exposure_S>0),sd(score)>0)
  if(!is.null(controls))controls=as.matrix(controls)
  if(!is.null(rank_controls))rank_controls=as.matrix(rank_controls)
  if(is.null(controls))controls=matrix(nrow=length(E),ncol=0)
  if(is.null(rank_controls))rank_controls=matrix(nrow=length(E),ncol=0)
  stopifnot(nrow(controls)==length(E),nrow(rank_controls)==length(E),all(is.finite(as.matrix(controls))),all(is.finite(as.matrix(rank_controls))))
  X=cbind(1,scale0(score),as.matrix(controls))
  k=gate_ids(E,S)
  rho=rank_gate(X[,2],E,S,exposure_E,exposure_S,as.matrix(rank_controls))
  effects=count_gate(X,E,S,exposure_E,exposure_S)
  data.frame(gate=names(k),n=sapply(k,sum),rho=rho,allocation_OR=exp(effects[-1]),total_RR=rep(exp(effects[1]),3),row.names=NULL)
}
