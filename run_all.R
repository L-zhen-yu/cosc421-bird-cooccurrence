# Run from this repository's root: Rscript run_all.R
# Windows sessions with a C-only locale may need an explicit UTF-8 locale.
if(.Platform$OS.type=='windows' && Sys.getlocale('LC_CTYPE')=='C')
 try(Sys.setlocale('LC_CTYPE','English_United States.utf8'),silent=TRUE)
needed<-c('Matrix','igraph')
missing<-needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))stop('Install required packages first: ',paste(missing,collapse=', '))
stopifnot(file.exists('data/checklists_all.csv'),file.exists('data/species_presence_all.csv'))
dir.create('results',showWarnings=FALSE);dir.create('figures',showWarnings=FALSE)
for(s in c('01_main.R','02_supplementary.R','03_habitat.R','06_extended_validation.R','04_figures.R','05_validate.R')) {
 message('Running ',s);source(file.path('code',s),encoding='UTF-8')
}
capture.output(sessionInfo(),file='results/sessionInfo.txt')
message('Complete. Inspect results/validation.txt, figures/ and DATA_DICTIONARY.md.')
