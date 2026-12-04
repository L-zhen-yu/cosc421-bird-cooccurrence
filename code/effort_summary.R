# Descriptive differences remaining after year/locality/protocol matching.
ef<-read.csv('results/supplementary/effort_balance_draws.csv')
efout<-lapply(c('mean_duration','median_duration','mean_travel_distance','mean_observers','mean_start_minutes'),function(v){
 a<-ef[ef$season=='apr_may',v];b<-ef[ef$season=='jun_jul',v];delta<-b-a
 data.frame(metric=v,spring_mean=mean(a),summer_mean=mean(b),summer_minus_spring=mean(delta),q025=unname(quantile(delta,.025)),q975=unname(quantile(delta,.975)))
})
write.csv(do.call(rbind,efout),'results/extended/effort_balance_summary.csv',row.names=FALSE)
