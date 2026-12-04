source('code/network_functions.R', encoding='UTF-8')
# 1. Baseline networks and fixed-input node/edge checks.
base <- lapply(idx,function(i) fit(X[i,,drop=FALSE],runs=20))
write_out(do.call(rbind,lapply(S,function(s) cbind(season=s,base[[s]]$summary))),'baseline_check')
for(s in S) write_out(base[[s]]$metrics,paste0('baseline_species_',s))
stopifnot(base[[S[1]]]$summary$n==236,base[[S[1]]]$summary$m==7512,base[[S[2]]]$summary$n==206,base[[S[2]]]$summary$m==5887)
message('Baseline node and edge counts verified.')
# 2. Effort filters and exact stratified matching on year, locality, protocol.
keep <- with(cl,!is.na(duration_minutes)&duration_minutes>0&duration_minutes<=300& (protocol=='Stationary' | (protocol=='Traveling' & !is.na(effort_distance_km)&effort_distance_km>=0&effort_distance_km<=5)) & !is.na(locality_id)&nzchar(locality_id))
keep[is.na(keep)] <- FALSE
strata <- interaction(cl$year,cl$locality_id,cl$protocol,drop=TRUE)
A <- split(which(keep & cl$season==S[1]),strata[keep & cl$season==S[1]],drop=TRUE)
J <- split(which(keep & cl$season==S[2]),strata[keep & cl$season==S[2]],drop=TRUE)
keys <- intersect(names(A),names(J)); size <- pmin(lengths(A[keys]),lengths(J[keys]))
write_out(data.frame(stratum=keys,per_season=size),'matching_counts')
draw <- function(groups) unlist(Map(function(v,k) v[sample.int(length(v),k)],groups[keys],size),use.names=FALSE)
shared <- intersect(base[[S[1]]]$metrics$scientific_name,base[[S[2]]]$metrics$scientific_name)
matched <- vector('list',2*B); stability <- vector('list',2*B); sampled_events <- vector('list',2*B); effort_balance <- vector('list',2*B)
for(b in seq_len(B)) {
  ii <- list(draw(A),draw(J)); common <- sp[Matrix::colSums(X[ii[[1]],,drop=FALSE])>=5 & Matrix::colSums(X[ii[[2]],,drop=FALSE])>=5]
  for(j in 1:2) {
    z <- fit(X[ii[[j]],,drop=FALSE],fixed=common,runs=3)
    k <- 2*(b-1)+j; selected<-cl[ii[[j]],]; sampled_events[[k]]<-data.frame(draw=b,season=S[j],event_id=selected$event_id); effort_balance[[k]]<-data.frame(draw=b,season=S[j],mean_duration=mean(selected$duration_minutes),median_duration=median(selected$duration_minutes),mean_travel_distance=mean(selected$effort_distance_km[selected$protocol=='Traveling'],na.rm=TRUE),mean_observers=mean(selected$number_observers,na.rm=TRUE),mean_start_minutes=mean(as.numeric(substr(selected$start_time,1,2))*60+as.numeric(substr(selected$start_time,4,5)),na.rm=TRUE)); matched[[k]] <- cbind(draw=b,season=S[j],z$summary)
    # Track top-20 participation; ties broken by species name; eligibility retained explicitly.
    m <- z$metrics; m$top20 <- seq_len(nrow(m)) %in% head(order(-m$participation,m$scientific_name),20)
    stability[[k]] <- cbind(draw=b,season=S[j],m[c('scientific_name','freq','participation','top20')])
  }
}
event_connection<-gzfile(file.path(OUT,'matched_event_ids.csv.gz'),'wt'); write.csv(do.call(rbind,sampled_events),event_connection,row.names=FALSE);close(event_connection);write_out(do.call(rbind,effort_balance),'effort_balance_draws'); mt <- do.call(rbind,matched); write_out(mt,'matched_shared_species_draws')
vars <- c('n','m','density','mean_degree','clustering','centralization','modularity','spearman_deg_freq')
ss <- do.call(rbind,lapply(S,function(s) do.call(rbind,lapply(vars,function(v) {a<-mt[mt$season==s,v]; data.frame(season=s,metric=v,mean=mean(a,na.rm=TRUE),sd=sd(a,na.rm=TRUE),q025=quantile(a,.025,na.rm=TRUE),q975=quantile(a,.975,na.rm=TRUE))}))))
write_out(ss,'matched_summary')
# Paired seasonal contrasts, summer minus spring (empirical draw ranges, not formal CIs).
write_out(do.call(rbind,lapply(vars,function(v) {a<-mt[mt$season==S[2],v]-mt[mt$season==S[1],v];data.frame(metric=v,mean_difference=mean(a,na.rm=TRUE),q025=quantile(a,.025,na.rm=TRUE),q975=quantile(a,.975,na.rm=TRUE))})),'matched_differences')
st <- do.call(rbind,stability); write_out(st,'bridge_draws')
bs <- aggregate(cbind(eligible=rep(1,nrow(st)),top20=as.integer(st$top20),participation=st$participation),st[c('season','scientific_name')],sum)
bs$top20_rate_all_draws <- bs$top20/B; bs$top20_rate_when_eligible <- bs$top20/bs$eligible; bs$mean_participation <- bs$participation/bs$eligible; bs$participation <- NULL
write_out(bs[order(bs$season,-bs$top20_rate_all_draws),],'bridge_stability')
# 3. Sensitivity checks (vary one setting at a time) and shared-species comparison.
settings <- data.frame(alpha=c(.01,.001,.05,.01,.01,.01,.01),minfreq=c(5,5,5,3,10,5,5),threshold=c(1,1,1,1,1,3,5))
se <- list(); for(s in S) for(k in seq_len(nrow(settings))) {a<-settings[k,]; z<-fit(X[idx[[s]],,drop=FALSE],alpha=a$alpha,minfreq=a$minfreq,threshold=a$threshold); se[[length(se)+1]]<-cbind(season=s,a,z$summary)}
write_out(do.call(rbind,se),'sensitivity_backbone')
write_out(do.call(rbind,lapply(S,function(s) cbind(season=s,fdr_scope='all_pairs',fit(X[idx[[s]],,drop=FALSE],fdr_scope='all')$summary))),'sensitivity_fdr_scope')
write_out(do.call(rbind,lapply(S,function(s) cbind(season=s,fit(X[idx[[s]],,drop=FALSE],fixed=shared)$summary))),'shared_species_summary')
# 4. Exploratory fixed-margin Curveball null. Preserves checklist richness and species frequencies.
# Only uses species eligible in each season; independently randomizes from observed matrix each draw.
curveball <- function(x,trades=5*nrow(x)) {
  rows <- split(summary(x)$j,factor(summary(x)$i,levels=seq_len(nrow(x))))
  for(k in seq_len(trades)) {
    ij <- sample.int(length(rows),2); a<-rows[[ij[1]]]; b<-rows[[ij[2]]]; common<-intersect(a,b); aa<-setdiff(a,common); bb<-setdiff(b,common)
    if(length(aa)&&length(bb)) {pool<-c(aa,bb); sel<-sample.int(length(pool),length(aa)); rows[[ij[1]]]<-c(common,pool[sel]); rows[[ij[2]]]<-c(common,pool[-sel])}
  }
  y<-sparseMatrix(i=rep(seq_along(rows),lengths(rows)),j=unlist(rows,use.names=FALSE),x=1,dims=dim(x),dimnames=dimnames(x))
  stopifnot(all(rowSums(x)==rowSums(y)),all(colSums(x)==colSums(y))); y
}
if(N_NULL>0) {
  nu<-list(); for(s in S) {x<-X[idx[[s]],,drop=FALSE]; x<-x[,colSums(x)>=5,drop=FALSE]; for(k in seq_len(N_NULL)) {z<-fit(curveball(x),runs=20); nu[[length(nu)+1]]<-cbind(season=s,draw=k,z$summary)}}
  write_out(do.call(rbind,nu),'null_backbone_draws')
  # If null graphs are empty, modularity is undefined; report this rather than replacing with zero.
}
message('Done. Check baseline edges and inspect outputs in ',OUT)
