# Primary raw and observed-pair BH backbone models.
source('code/network_functions.R', encoding='UTF-8')
dir.create('results/main', recursive=TRUE, showWarnings=FALSE)
base <- lapply(idx,function(i) fit(X[i,,drop=FALSE],runs=20))
raw <- lapply(idx,function(i) fit(X[i,,drop=FALSE],kind='raw',runs=20))
names(base)<-names(raw)<-S
models<-list(raw=raw,backbone=base)
spnames<-unique(pr[c('scientific_name','common_name')])
summaries<-list(); associations<-list(); tops<-list()
for(kind in names(models)) for(s in S) {
 z<-models[[kind]][[s]];g<-z$graph;m<-z$metrics
 m$common_name<-spnames$common_name[match(m$scientific_name,spnames$scientific_name)]
 m$btw_unweighted<-betweenness(g,weights=NA,normalized=TRUE)
 m$observed_localities<-vapply(m$scientific_name,function(n) length(unique(cl$locality_id[match(pr$event_id[pr$scientific_name==n & pr$season==s],cl$event_id)])),integer(1))
 write.csv(m,file.path('results/main',paste0('species_metrics_',s,'_',kind,'.csv')),row.names=FALSE)
 e<-as_data_frame(g,what='edges');names(e)[3]<-'weight'
 f<-Matrix::colSums(z$matrix);C<-as.matrix(crossprod(z$matrix))
 e$shared_checklists<-C[cbind(match(e$from,colnames(C)),match(e$to,colnames(C)))]
 e$expected_overlap<-as.numeric(f[e$from]*f[e$to]/nrow(z$matrix))
 e$lift<-e$shared_checklists/e$expected_overlap
 allij<-which(upper.tri(C),arr.ind=TRUE);overlap<-C[allij]
 expected<-as.numeric(f[allij[,1]]*f[allij[,2]]/nrow(z$matrix))
 pval<-phyper(overlap-1,f[allij[,1]],nrow(z$matrix)-f[allij[,1]],f[allij[,2]],lower.tail=FALSE)
 qobserved<-rep(1,length(pval));qobserved[overlap>0]<-p.adjust(pval[overlap>0],'BH');qall<-p.adjust(pval,'BH')
 tests<-data.frame(from=colnames(C)[allij[,1]],to=colnames(C)[allij[,2]],shared_checklists=overlap,expected_overlap=expected,lift=overlap/expected,p_hypergeom=pval,p_bh_observed=qobserved,p_bh_all_pairs=qall)
 ei<-match(paste(e$from,e$to),paste(tests$from,tests$to));stopifnot(!anyNA(ei))
 e$p_hypergeom<-tests$p_hypergeom[ei];e$p_bh_observed<-tests$p_bh_observed[ei];e$p_bh_all_pairs<-tests$p_bh_all_pairs[ei]
 if(kind=='backbone')write.csv(tests,file.path('results/main',paste0('pair_tests_',s,'.csv')),row.names=FALSE)
 e$weight_definition<-if(kind=='raw')'shared_checklist_count' else 'lift'
 write.csv(e,file.path('results/main',paste0('edges_',s,'_',kind,'.csv')),row.names=FALSE)
 for(v in c('common_name','freq','degree','strength','betweenness','participation','community','observed_localities'))g<-set_vertex_attr(g,v,value=m[[v]])
 for(v in c('shared_checklists','expected_overlap','lift'))g<-set_edge_attr(g,v,value=e[[v]])
 # Preserve tiny probability values as text in GraphML; numeric CSV remains authoritative.
 for(v in c('p_hypergeom','p_bh_observed','p_bh_all_pairs'))g<-set_edge_attr(g,v,value=format(e[[v]],scientific=TRUE,digits=17,trim=TRUE))
 g<-set_graph_attr(g,'season',s);g<-set_graph_attr(g,'network_kind',kind)
 g<-set_graph_attr(g,'weight_definition',if(kind=='raw')'shared_checklist_count' else 'lift')
 write_graph(g,file.path('results/main',paste0('network_',s,'_',kind,'.graphml')),format='graphml')
 summaries[[length(summaries)+1]]<-cbind(season=s,kind=kind,z$summary,isolates=sum(degree(g)==0),communities=length(unique(m$community)),nonisolated_communities=length(unique(m$community[m$degree>0])))
 for(v in c('degree','strength','betweenness','participation')) {
  r<-suppressWarnings(cor(m[[v]],m$freq,method='spearman'))
  a<-head(order(-m[[v]],m$scientific_name),20);b<-head(order(-m$freq,m$scientific_name),20)
  associations[[length(associations)+1]]<-data.frame(season=s,kind=kind,metric=v,spearman_frequency=r,top20_intersection=length(intersect(a,b)),top20_jaccard=length(intersect(a,b))/length(union(a,b)))
  t<-m[head(order(-m[[v]],m$scientific_name),10),];t$ranking_metric<-v;t$rank<-seq_len(nrow(t))
  tops[[length(tops)+1]]<-cbind(season=s,kind=kind,t)
 }
}
write.csv(do.call(rbind,summaries),'results/main/network_summary.csv',row.names=FALSE)
write.csv(do.call(rbind,associations),'results/main/frequency_associations.csv',row.names=FALSE)
write.csv(do.call(rbind,tops),'results/main/top_species.csv',row.names=FALSE)
saveRDS(models,'results/main/models.rds')
stopifnot(nrow(cl)==14325,nrow(pr)==264744,ncol(X)==267)
stopifnot(base$apr_may$summary$m==7512,base$jun_jul$summary$m==5887)
