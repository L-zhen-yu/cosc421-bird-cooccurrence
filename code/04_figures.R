# Regenerate scientific figures from the input data and model outputs.
dir.create('figures',showWarnings=FALSE)
models<-readRDS('results/main/models.rds')
cols<-c(apr_may='#317D9E',jun_jul='#32876A');labels<-c(apr_may='April-May',jun_jul='June-July')
draw_file<-function(name,fun,width=9,height=5.4) {
 png(file.path('figures',paste0(name,'.png')),width=width,height=height,units='in',res=240,type='cairo',pointsize=18)
 par(family='sans',las=1,cex=.9);fun();dev.off()
 svg(file.path('figures',paste0(name,'.svg')),width=width,height=height,family='sans',pointsize=18)
 par(las=1,cex=.9);fun();dev.off()
}
draw_file('network_backbones',function(){
 par(mfrow=c(1,2),mar=c(1,1,3,1))
 for(s in S) {
  g<-models$backbone[[s]]$graph;m<-models$backbone[[s]]$metrics
  keep<-which(degree(g)>0);g<-induced_subgraph(g,keep);membership<-m$community[match(V(g)$name,m$scientific_name)]
  set.seed(421);lay<-layout_with_fr(g,weights=NA,niter=1500)
  pal<-hcl.colors(max(membership),'Dark 3')
  plot(g,layout=lay,vertex.label=NA,vertex.size=2.5+5*degree(g)/max(degree(g)),vertex.frame.color=NA,
   vertex.color=pal[membership],edge.color=adjustcolor('#57636B',alpha.f=.06),edge.width=.3,
   main=paste(labels[s],'backbone'))
  legend('bottomleft',legend=paste('Community',sort(unique(membership))),pch=19,col=pal[sort(unique(membership))],cex=.65,bty='n')
 }
},width=9,height=4.5)
draw_file('frequency_and_strength',function(){
 par(mfrow=c(2,2),mar=c(4,4,2.5,1))
 for(v in c('degree','strength'))for(s in S){
  m<-models$backbone[[s]]$metrics
  plot(m$freq,m[[v]],log='x',pch=16,cex=.65,col=adjustcolor(cols[s],.75),
   xlab='Reporting frequency (log scale)',ylab=if(v=='degree')'Degree' else 'Strength (sum of lift)',main=labels[s])
  legend('topleft',legend=sprintf('Spearman rho = %.3f',cor(m$freq,m[[v]],method='spearman')),bty='n',cex=.8)
 }
},width=9,height=7)
draw_file('degree_distribution',function(){
 par(mfrow=c(1,2),mar=c(4,4,3,1))
 for(s in S)hist(models$backbone[[s]]$metrics$degree,breaks=15,col=cols[s],border='white',main=labels[s],xlab='Backbone degree',ylab='Number of species')
})
draw_file('bridge_stability',function(){
 d<-read.csv('results/supplementary/bridge_stability.csv');nm<-unique(pr[c('scientific_name','common_name')])
 par(mfrow=c(1,2),mar=c(4,11,3,1),xpd=FALSE)
 for(s in S){a<-subset(d,season==s);a<-head(a[order(-a$top20_rate_all_draws,a$scientific_name),],5);a<-a[5:1,]
  n<-nm$common_name[match(a$scientific_name,nm$scientific_name)]
  bp<-barplot(100*a$top20_rate_all_draws,horiz=TRUE,names.arg=n,col=cols[s],border=NA,xlim=c(0,105),xlab='Top-20 inclusion (%)',main=labels[s],cex.names=.8)
  text(100*a$top20_rate_all_draws-2,bp,sprintf('%g%%',100*a$top20_rate_all_draws),pos=2,cex=.8,col='white')
 }
},width=11,height=4.5)
draw_file('matched_seasons',function(){
 d<-read.csv('results/supplementary/matched_shared_species_draws.csv')
 par(mfrow=c(1,3),mar=c(4,4,3,1))
 for(v in c('mean_degree','modularity','clustering')){
  a<-list(d[d$season=='apr_may',v],d[d$season=='jun_jul',v]);names(a)<-unname(labels)
  bounds<-range(unlist(a));span<-diff(bounds)
  boxplot(a,col=unname(cols),ylim=bounds+c(-.03,.22)*span,main=switch(v,mean_degree='Mean degree',modularity='Weighted modularity',clustering='Mean local clustering'),ylab='Value over matched draws')
  text(1:2,sapply(a,max)+.06*span,sprintf('mean %.3f',sapply(a,mean)),pos=3,cex=.65)
 }
},width=10,height=4.2)
draw_file('null_modularity',function(){
 f<-if(file.exists('results/extended/null_99_draws.csv'))'results/extended/null_99_draws.csv' else 'results/supplementary/null_backbone_draws.csv'
 d<-read.csv(f);ndraws<-sum(d$season==S[1])
 plot(NA,xlim=c(.5,2.5),ylim=c(0,.6),xaxt='n',xlab='',ylab='Weighted modularity',main='Fixed-margin randomized networks and observed backbones')
 axis(1,1:2,unname(labels))
 set.seed(421)
 for(i in 1:2){s<-S[i];a<-d$modularity[d$season==s];points(jitter(rep(i,length(a)),amount=.09),a,pch=16,col=adjustcolor(cols[s],.8));q<-models$backbone[[s]]$summary$modularity;points(i,q,pch=23,bg='#D79C41',cex=1.5);text(i+.1,q,sprintf('Observed %.3f',q),pos=4,cex=.8)}
 legend('topleft',c(paste(ndraws,'randomized draws per season'),'Observed'),pch=c(16,23),col=c('#57636B','black'),pt.bg=c(NA,'#D79C41'),bty='n',cex=.8)
})
draw_file('habitat_communities',function(){
 tabs<-lapply(S,function(s)as.matrix(read.csv(file.path('results/habitat',paste0('contingency_',s,'.csv')),row.names=1)))
 cats<-colnames(tabs[[1]]);pal<-hcl.colors(length(cats),'Dark 3')
 layout(matrix(c(1,2,3,3),nrow=2,byrow=TRUE),heights=c(4,1.2))
 for(i in 1:2){tab<-tabs[[i]];par(mar=c(4,4,3,1));barplot(t(prop.table(tab,1)),col=pal,border=NA,main=labels[S[i]],names.arg=paste('C',rownames(tab),sep=''),ylim=c(0,1),yaxt='n',ylab='Share of matched species',xlab='Community within each season');axis(2,at=c(0,.25,.5,.75,1),labels=c('0%','25%','50%','75%','100%'))}
 par(mar=c(0,0,0,0));plot.new();legend('center',legend=cats,fill=pal,ncol=4,bty='n',cex=.95)
},width=9,height=6.3)
draw_file('parameter_sensitivity',function(){
 d<-read.csv('results/supplementary/sensitivity_backbone.csv');nameset<-c('Baseline','BH .001','BH .05','Freq 3','Freq 10','Shared 3','Shared 5')
 par(mar=c(5,4,3,1))
 plot(NA,xlim=c(1,7),ylim=range(d$modularity)+c(-.015,.015),xaxt='n',xlab='',ylab='Weighted modularity',main='One parameter changed at a time')
 for(s in S)lines(1:7,d$modularity[d$season==s],type='b',pch=16,col=cols[s],lwd=2)
 axis(1,1:7,nameset,cex.axis=.8);legend('topright',legend=unname(labels),col=unname(cols),pch=16,lty=1,bty='n')
})
if(file.exists('results/extended/year_matched_draws.csv'))draw_file('year_matched_contrasts',function(){
 d<-read.csv('results/extended/year_matched_draws.csv');par(mfrow=c(1,3),mar=c(4,4,3,1))
 for(v in c('mean_degree','modularity','clustering')){
  a<-lapply(2021:2025,function(yy)d[d$year==yy&d$season==S[2],v]-d[d$year==yy&d$season==S[1],v]);names(a)<-2021:2025
  boxplot(a,col='#83B5A6',ylim=range(c(0,unlist(a))),main=switch(v,mean_degree='Mean degree',modularity='Modularity',clustering='Clustering'),ylab='June-July minus April-May',xlab='Year',cex.axis=.8)
  abline(h=0,lty=2,col='#9A3C3C')
 }
},width=10,height=4.5)
