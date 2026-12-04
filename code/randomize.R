curveball <- function(x,trades=5*nrow(x)) {
  rows <- split(summary(x)$j,factor(summary(x)$i,levels=seq_len(nrow(x))))
  for(k in seq_len(trades)) {
    ij <- sample.int(length(rows),2); a<-rows[[ij[1]]]; b<-rows[[ij[2]]]; common<-intersect(a,b); aa<-setdiff(a,common); bb<-setdiff(b,common)
    if(length(aa)&&length(bb)) {pool<-c(aa,bb); sel<-sample.int(length(pool),length(aa)); rows[[ij[1]]]<-c(common,pool[sel]); rows[[ij[2]]]<-c(common,pool[-sel])}
  }
  y<-sparseMatrix(i=rep(seq_along(rows),lengths(rows)),j=unlist(rows,use.names=FALSE),x=1,dims=dim(x),dimnames=dimnames(x))
  stopifnot(all(rowSums(x)==rowSums(y)),all(colSums(x)==colSums(y))); y
}
