# BIRDBASE v2025.1 exact species-name join. Traits are a cited two-column extract.
set.seed(421)
OUT<-'results/habitat';dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
key<-function(x) tolower(trimws(gsub('[[:space:]]+',' ',as.character(x))))
d<-read.csv('data/habitat_traits.csv',stringsAsFactors=FALSE)
traits<-unique(data.frame(key=key(d$scientific_name),habitat=trimws(d$primary_habitat)))
conflicts<-unique(traits$key[duplicated(traits$key)]);traits<-traits[!traits$key %in% conflicts,,drop=FALSE]
write.csv(data.frame(key=conflicts),file.path(OUT,'conflicting_trait_names.csv'),row.names=FALSE)
find_input<-function(season)file.path('results/supplementary',paste0('baseline_species_',season,'.csv'))
nmi <- function(tab) {
 p <- tab/sum(tab); r <- rowSums(p); c <- colSums(p); q <- outer(r,c); i <- p>0
 mi <- sum(p[i]*log(p[i]/q[i])); H <- function(x) -sum(x[x>0]*log(x[x>0])); den <- H(r)+H(c)
 if(den==0) return(NA_real_); 2*mi/den
}
results <- lapply(c('apr_may','jun_jul'),function(season) {
 z <- read.csv(find_input(season),stringsAsFactors=FALSE)
 stopifnot(all(c('scientific_name','community','degree') %in% names(z)),!anyDuplicated(z$scientific_name))
 z$habitat <- traits$habitat[match(key(z$scientific_name),traits$key)]
 write.csv(z,file.path(OUT,paste0('species_habitat_',season,'.csv')),row.names=FALSE)
 write.csv(z[is.na(z$habitat),],file.path(OUT,paste0('unmatched_',season,'.csv')),row.names=FALSE)
 # Exclude isolated nodes; they do not have a meaningful co-occurrence community.
 eligible <- subset(z,degree>0 & !is.na(community))
 v <- subset(eligible,!is.na(habitat))
 tab <- table(v$community,v$habitat)
 write.csv(as.data.frame.matrix(tab),file.path(OUT,paste0('contingency_',season,'.csv')))
 if(nrow(tab)<2 || ncol(tab)<2) stop('Insufficient matched categories for ',season)
 test <- suppressWarnings(chisq.test(tab,simulate.p.value=TRUE,B=9999))
 V <- sqrt(unname(test$statistic)/(sum(tab)*min(nrow(tab)-1,ncol(tab)-1)))
 png(file.path(OUT,paste0('habitat_community_',season,'.png')),width=1800,height=1000,res=150)
 par(mar=c(5,4,3,2),xpd=FALSE)
 barplot(t(prop.table(tab,1)),col=hcl.colors(ncol(tab),'Dark 3'),legend.text=colnames(tab),args.legend=list(x='topright',cex=.7,bty='n'),xlab='Leiden community',ylab='Proportion of matched species',main=paste('Primary habitat by community:',season),ylim=c(0,1.25))
 dev.off()
 data.frame(season=season,total_species=nrow(z),nonisolated=nrow(eligible),matched=nrow(v),coverage=nrow(v)/nrow(eligible),habitat_categories=ncol(tab),communities=nrow(tab),chi_square=unname(test$statistic),p_monte_carlo=test$p.value,cramers_v=V,NMI=nmi(tab))
})
summary <- do.call(rbind,results); summary$p_holm <- p.adjust(summary$p_monte_carlo,method='holm')
write.csv(summary,file.path(OUT,'habitat_test_summary.csv'),row.names=FALSE)
print(summary); cat('\nDone. Inspect unmatched names and habitat categories before interpretation. Exploratory species-label test does not account for phylogenetic or network dependence.\n')
