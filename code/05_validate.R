# Structural and numerical checks for the saved deliverables.
check<-function(condition,description){if(!isTRUE(condition))stop(description);cat('PASS:',description,'\n')}
sink('results/validation.txt',split=TRUE)
check(!anyDuplicated(cl$event_id),'Event identifiers unique')
check(!anyDuplicated(pr[c('event_id','species_id')]),'Event-species pairs unique')
check(all(pr$event_id %in% cl$event_id),'Presence rows have checklist metadata')
check(all(cl$year %in% 2021:2025),'Target years')
check(all(substr(cl$observation_date,6,7) %in% c('04','05','06','07')),'Target months')
check(all(cl$county_code=='CA-BC-CO' & cl$all_species_reported==1),'Target region and complete checklists')
check(all(cl$protocol %in% c('Stationary','Traveling')),'Supported checklist protocols')
n<-read.csv('results/main/network_summary.csv')
check(all(abs(n$mean_degree-2*n$m/n$n)<1e-10),'Degree sum equals twice edge count')
check(all(abs(n$density-2*n$m/(n$n*(n$n-1)))<1e-10),'Undirected density formula')
for(s in S)for(kind in c('raw','backbone')){
 e<-read.csv(paste0('results/main/edges_',s,'_',kind,'.csv'))
 g<-read_graph(paste0('results/main/network_',s,'_',kind,'.graphml'),format='graphml')
 row<-n[n$season==s & n$kind==kind,,drop=FALSE]
 check(vcount(g)==row$n && ecount(g)==row$m,paste(s,kind,'GraphML node/edge counts reconcile'))
 check(is_simple(g),paste(s,kind,'graph has no loops or duplicate edges'))
 if(kind=='backbone')check(all(e$p_bh_observed<=.01 & e$shared_checklists>e$expected_overlap) && max(abs(e$weight-e$lift))<1e-8,paste(s,'backbone edges satisfy the stated rule'))
 else check(all(e$shared_checklists>=1 & e$weight==e$shared_checklists),paste(s,'raw weights are shared checklist counts'))
}
z<-read.csv('results/supplementary/matched_shared_species_draws.csv')
check(nrow(z)==200 && all(table(z$draw)==2),'100 paired seasonal draws')
check(all(z$checklists==3063),'3063 matched checklists per season and draw')
check(all(z$n[z$season=='apr_may']==z$n[z$season=='jun_jul']),'Species sets have equal size within each paired draw')
for(s in S){
 main<-read.csv(paste0('results/main/species_metrics_',s,'_backbone.csv'))
 base<-read.csv(paste0('results/supplementary/baseline_species_',s,'.csv'))
 j<-match(main$scientific_name,base$scientific_name)
 check(all(main$degree==base$degree[j]),paste(s,'main and supplementary degree agree'))
 check(max(abs(main$strength-base$strength[j]))<1e-8,paste(s,'main and supplementary strength agree'))
}
nu<-read.csv('results/supplementary/null_backbone_draws.csv')
check(all(table(nu$season)==19),'19 null draws per season')
h<-read.csv('results/habitat/habitat_test_summary.csv')
check(identical(as.integer(h$matched),c(231L,201L)),'Habitat matching coverage reconciles')
cat('Main graph clustering uses local coefficients with degree 0/1 assigned zero.\n')
cat('Degree centralization uses the explicit igraph reference normalizer, loops=TRUE.\n')
cat('Null comparison remains exploratory and conditional on the fixed-margin model.\n')
if(file.exists('results/extended/null_99_draws.csv')){
 en<-read.csv('results/extended/null_99_draws.csv');check(all(table(en$season)==99),'99 extended null draws per season')
 check(!anyDuplicated(en[c('season','draw')]),'Extended null identifiers unique')
 yy<-read.csv('results/extended/year_matched_draws.csv');check(nrow(yy)==300,'30 paired draws for each of five years')
 cat('Trading-length sensitivity was measured; convergence is not established by this diagnostic.\n')
}
if(file.exists('results/supplementary/matched_event_ids.csv.gz')){
 selected<-read.csv(gzfile('results/supplementary/matched_event_ids.csv.gz'))
 check(nrow(selected)==612600,'Saved event IDs cover all 100 paired matched draws')
 check(!anyDuplicated(selected[c('draw','season','event_id')]),'No duplicate selected event within a draw and season')
 check(all(selected$event_id %in% cl$event_id),'Selected event IDs exist in checklist data')
 selected<-merge(selected,cl[c('event_id','year','locality_id','protocol')],by='event_id',all.x=TRUE)
 for(b in 1:100){a<-subset(selected,draw==b);ta<-with(subset(a,season==S[1]),table(paste(year,locality_id,protocol)));tj<-with(subset(a,season==S[2]),table(paste(year,locality_id,protocol)));stopifnot(identical(ta,tj))}
 check(TRUE,'Every pooled draw matches year, locality and protocol counts exactly')
}
sink()
