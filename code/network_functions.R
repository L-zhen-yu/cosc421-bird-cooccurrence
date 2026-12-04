# Core data loading and network estimation. Run from the repository root.
# Requires R packages Matrix and igraph.
# install.packages(c('Matrix','igraph'))
library(Matrix)
library(igraph)
set.seed(421)
B <- 100L
N_NULL <- 19L
OUT <- file.path('results','supplementary')
dir.create(OUT, showWarnings=FALSE)
read_data <- function(stem) {
  candidates <- file.path('data', paste0(stem,'.csv'))
  f <- candidates[file.exists(candidates)][1]
  if(is.na(f)) stop('Missing file: ',stem)
  read.csv(f, fileEncoding='UTF-8-BOM', stringsAsFactors=FALSE)
}
cl <- read_data('checklists_all'); pr <- read_data('species_presence_all')
stopifnot(!anyDuplicated(cl$event_id), !anyDuplicated(pr[c('event_id','scientific_name')]), all(pr$event_id %in% cl$event_id))
sp <- sort(unique(pr$scientific_name))
X <- sparseMatrix(i=match(pr$event_id,cl$event_id), j=match(pr$scientific_name,sp), x=1, dims=c(nrow(cl),length(sp)), dimnames=list(cl$event_id,sp))
S <- c('apr_may','jun_jul')
idx <- setNames(lapply(S,function(s) which(cl$season==s)),S)
fit <- function(x, alpha=.01, minfreq=5L, threshold=1L, kind='backbone', fixed=NULL, runs=5L, fdr_scope='observed') {
  f <- Matrix::colSums(x); keep <- if(is.null(fixed)) f>=minfreq else colnames(x) %in% fixed & f>=minfreq
  x <- x[,keep,drop=FALSE]; f <- f[keep]; n <- ncol(x)
  if(n<2) stop('Too few species')
  C <- as.matrix(crossprod(x)); ij <- which(upper.tri(C),arr.ind=TRUE)
  obs <- C[ij]; expected <- f[ij[,1]]*f[ij[,2]]/nrow(x)
  p <- phyper(obs-1,f[ij[,1]],nrow(x)-f[ij[,1]],f[ij[,2]],lower.tail=FALSE)
  adjusted <- rep(1,length(p))
  tested <- if(fdr_scope=='observed') obs>0 else rep(TRUE,length(p))
  adjusted[tested] <- p.adjust(p[tested],'BH')
  ok <- if(kind=='backbone') adjusted<=alpha & obs>=threshold & obs>expected else obs>=threshold
  w <- if(kind=='backbone') obs[ok]/expected[ok] else obs[ok]
  ed <- data.frame(from=colnames(x)[ij[ok,1]],to=colnames(x)[ij[ok,2]],weight=w)
  g <- graph_from_data_frame(ed,directed=FALSE,vertices=data.frame(name=colnames(x)))
  d <- degree(g); st <- strength(g); mem <- seq_len(n); Q <- NA_real_
  if(ecount(g)>0) {
    for(j in seq_len(runs)) {
      z <- cluster_leiden(g,objective_function='modularity',weights=E(g)$weight,n_iterations=4)
      q <- modularity(g,membership(z),weights=E(g)$weight)
      if(is.na(Q)||q>Q) {Q<-q;mem<-membership(z)}
    }
  }
  bt <- if(ecount(g)>0) betweenness(g,weights=1/E(g)$weight,normalized=TRUE) else rep(0,n)
  pc <- vapply(seq_len(n),function(i) {nb<-as.integer(neighbors(g,i)); if(!length(nb)) return(0); 1-sum((table(mem[nb])/length(nb))^2)},numeric(1))
  metrics <- data.frame(scientific_name=V(g)$name,freq=as.numeric(f)/nrow(x),degree=as.numeric(d),strength=as.numeric(st),betweenness=as.numeric(bt),participation=pc,community=as.integer(mem))
  summary <- data.frame(checklists=nrow(x),n=n,m=ecount(g),density=edge_density(g),mean_degree=mean(d),clustering=mean(transitivity(g,type='local',isolates='zero'),na.rm=TRUE),centralization=centr_degree(g,normalized=TRUE,loops=TRUE)$centralization,modularity=Q,spearman_deg_freq=suppressWarnings(cor(d,f,method='spearman')))
  list(summary=summary,metrics=metrics,graph=g,matrix=x)
}
write_out <- function(x,name) write.csv(x,file.path(OUT,paste0(name,'.csv')),row.names=FALSE)
