# Additional checks of bridges, pooled-year conclusions and exploratory randomization.
# All outputs remain descriptive or conditional on the specified null/design.
source('code/network_functions.R',encoding='UTF-8')
source('code/randomize.R',encoding='UTF-8')
EXT<-'results/extended';dir.create(EXT,recursive=TRUE,showWarnings=FALSE)
source('code/effort_summary.R',encoding='UTF-8')
set.seed(6421)

# Rank associations distinguish checklist frequency from sampled locality coverage.
# Locality counts are observation coverage, not an estimate of geographic range.
bridge_checks<-list()
for(s in S){
 m<-read.csv(paste0('results/main/species_metrics_',s,'_backbone.csv'))
 for(v in c('degree','strength','betweenness','participation')) {
  for(predictor in c('freq','observed_localities')) bridge_checks[[length(bridge_checks)+1]]<-data.frame(season=s,metric=v,predictor=predictor,spearman=cor(m[[v]],m[[predictor]],method='spearman'),n=nrow(m))
 }
 # A descriptive linear rank adjustment; no causal or population p-value is assigned.
 m$rank_adjusted_participation<-resid(lm(rank(participation,ties.method='average')~rank(freq,ties.method='average')+rank(observed_localities,ties.method='average'),data=m))
 write.csv(m,paste0(EXT,'/bridge_coverage_check_',s,'.csv'),row.names=FALSE)
}
write.csv(do.call(rbind,bridge_checks),file.path(EXT,'bridge_correlations.csv'),row.names=FALSE)

# Repeat the matched comparison within each year using the same effort filters.
eligible<-with(cl,!is.na(duration_minutes)&duration_minutes>0&duration_minutes<=300 &
 (protocol=='Stationary' | (protocol=='Traveling' & !is.na(effort_distance_km)&effort_distance_km>=0&effort_distance_km<=5)) & !is.na(locality_id)&nzchar(locality_id))
eligible[is.na(eligible)]<-FALSE
stratum<-interaction(cl$year,cl$locality_id,cl$protocol,drop=TRUE)
GA<-split(which(eligible&cl$season==S[1]),stratum[eligible&cl$season==S[1]],drop=TRUE)
GJ<-split(which(eligible&cl$season==S[2]),stratum[eligible&cl$season==S[2]],drop=TRUE)
allkeys<-intersect(names(GA),names(GJ));year_draws<-list();year_design<-list()
for(yy in 2021:2025){
 kk<-allkeys[startsWith(allkeys,paste0(yy,'.'))];nn<-pmin(lengths(GA[kk]),lengths(GJ[kk]))
 year_design[[length(year_design)+1]]<-data.frame(year=yy,strata=length(kk),checklists_per_season=sum(nn))
 for(b in 1:30){
  da<-unlist(Map(function(v,k)v[sample.int(length(v),k)],GA[kk],nn),use.names=FALSE)
  dj<-unlist(Map(function(v,k)v[sample.int(length(v),k)],GJ[kk],nn),use.names=FALSE)
  common<-sp[colSums(X[da,,drop=FALSE])>=5 & colSums(X[dj,,drop=FALSE])>=5]
  for(j in 1:2){z<-fit(X[if(j==1)da else dj,,drop=FALSE],fixed=common,runs=3);year_draws[[length(year_draws)+1]]<-cbind(year=yy,draw=b,season=S[j],z$summary)}
 }
 message('Year check completed: ',yy)
}
yd<-do.call(rbind,year_draws)
write.csv(do.call(rbind,year_design),file.path(EXT,'year_matching_design.csv'),row.names=FALSE)
write.csv(yd,file.path(EXT,'year_matched_draws.csv'),row.names=FALSE)
ydiff<-list()
for(yy in 2021:2025)for(v in c('mean_degree','density','modularity','clustering')){
 a<-yd[yd$year==yy&yd$season==S[1],v];b<-yd[yd$year==yy&yd$season==S[2],v];delta<-b-a
 ydiff[[length(ydiff)+1]]<-data.frame(year=yy,metric=v,spring_mean=mean(a),summer_mean=mean(b),summer_minus_spring=mean(delta),q025=unname(quantile(delta,.025)),q975=unname(quantile(delta,.975)),draws_summer_greater=sum(delta>0),draws=length(delta))
}
write.csv(do.call(rbind,ydiff),file.path(EXT,'year_matched_differences.csv'),row.names=FALSE)

# Combine fixed-margin batches of 19 and 80 draws for 99 draws per season.
set.seed(8421)
null_old<-read.csv('results/supplementary/null_backbone_draws.csv');null_extra<-list()
for(s in S){
 x<-X[idx[[s]],,drop=FALSE];x<-x[,colSums(x)>=5,drop=FALSE]
 for(k in 20:99){z<-fit(curveball(x),runs=20);null_extra[[length(null_extra)+1]]<-cbind(season=s,draw=k,z$summary);if(k%%20==0)message('Null extension ',s,': ',k,'/99')}
}
nu<-rbind(null_old,do.call(rbind,null_extra));nu<-nu[order(nu$season,nu$draw),]
write.csv(nu,file.path(EXT,'null_99_draws.csv'),row.names=FALSE)
null_summary<-do.call(rbind,lapply(S,function(s){observed<-read.csv('results/supplementary/baseline_check.csv');q<-observed$modularity[observed$season==s];a<-nu$modularity[nu$season==s];data.frame(season=s,observed_Q=q,null_draws=length(a),null_mean=mean(a),null_min=min(a),null_max=max(a),exceedances=sum(a>=q),p_plus_one=(1+sum(a>=q))/(1+length(a)))}))
null_summary$p_holm<-p.adjust(null_summary$p_plus_one,'holm')
write.csv(null_summary,file.path(EXT,'null_99_summary.csv'),row.names=FALSE)

# Trading-length sensitivity is a diagnostic, not proof of MCMC convergence.
set.seed(9421);mix<-list()
for(s in S){
 x<-X[idx[[s]],,drop=FALSE];x<-x[,colSums(x)>=5,drop=FALSE]
 for(mult in c(1,5,20))for(b in 1:5){
  y<-curveball(x,trades=mult*nrow(x));z<-fit(y,runs=20)
  mix[[length(mix)+1]]<-cbind(season=s,trades_per_row=mult,draw=b,retained_original_presence=sum(x*y)/sum(x),z$summary)
 }
 message('Trading-length diagnostic completed: ',s)
}
write.csv(do.call(rbind,mix),file.path(EXT,'null_trading_length_diagnostic.csv'),row.names=FALSE)
writeLines(c('99 null draws per season combine reproducible batches of 19 and 80 draws.',
 'Extended null seed: 8421. Trading-length diagnostic seed: 9421. Year checks seed: 6421.',
 'Each null matrix is independently started from the observed matrix; row/column totals are asserted.',
 'Trading-length sensitivity does not establish stationary sampling or remove environmental/observer dependence.',
 'Year comparisons contain 30 matched draws per year; ranges describe repeated subsamples, not population confidence intervals.',
 'observed_localities is sampled locality coverage, not true range or habitat breadth.',
 'Rank-adjusted participation is descriptive and does not establish an ecological mechanism.'),file.path(EXT,'interpretation_limits.txt'))
