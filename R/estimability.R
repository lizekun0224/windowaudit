# For finite fixed offsets, a binomial log likelihood has a recession direction
# when a linear combination vanishes on mixed rows, is nonnegative on E-only
# rows and nonpositive on S-only rows, with at least one strict inequality.
# Poisson: vanish on positive-count rows and be nonpositive on zero-count rows.
# Work in the null space of the equality rows. Bound the L1 norm of the
# direction by 1; the sum of signed margins can then be maximized by an LP.
separated_fit <- function(X,y,fam){
  X=as.matrix(X);p=ncol(X)
  if(fam=='binomial'){
    y=as.matrix(y)
    if(ncol(y)!=2L)stop("Expected a success/failure matrix.")
    one=y[,1L]>0;two=y[,2L]>0
    mixed=one&two
    turns=as.numeric(one)-as.numeric(two)
  }else if(fam=='poisson'){
    mixed=as.numeric(y)>0
    turns=-as.numeric(!mixed)
  }else stop("Unsupported family.")
  if(!any(turns!=0))return(FALSE)
  B=X[mixed,,drop=FALSE]
  if(nrow(B)>=p && qr(B,tol=1e-9)$rank==p)return(FALSE)
  Z=X[turns!=0,,drop=FALSE]*turns[turns!=0]
  if(nrow(B)>0){
    sv=svd(B,nu=0,nv=p)
    k=sum(sv$d>max(sv$d)*1e-9)
    if(k==p)return(FALSE)
    Z=Z%*%sv$v[,seq.int(k+1L,p),drop=FALSE]
  }
  size=sqrt(rowSums(Z^2))
  ok=size>1e-9
  if(!any(ok))return(FALSE)
  Z=Z[ok,,drop=FALSE]/size[ok]
  if(ncol(Z)==1L)return(all(Z>0)||all(Z<0))
  M=cbind(Z,-Z)
  opt=lpSolve::lp('max',colSums(M),rbind(M,rep(1,ncol(M))),
                  c(rep('>=',nrow(M)),'<='),c(rep(0,nrow(M)),1),scale=0)
  if(opt$status!=0L)return(NA)
  if(opt$objval<=1e-7)return(FALSE)
  if(min(M%*%opt$solution)< -1e-6)return(NA)
  TRUE
}
