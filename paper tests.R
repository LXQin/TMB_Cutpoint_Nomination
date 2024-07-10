source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/generate-results-dfs.R')
source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/rep-analysis-stats.R')
source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/os-figures_2024-01-19.R')
source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/rr-figures_2024-01-25.R')
source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/pfs-figures_2024-01-25.R')
source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/all-cancers-figures_2024-01-25.R')
source('/Users/jaljuli/Documents/GitHub/TMB_Cutpoint_Nomination/scripts/m-stat_2024-01-19.R')


CHRs.os %>% filter(cutpoint==10,  !is.na(pv)) %>% group_by(Tumor) %>% summarise(n(), sum((pv<0.05)), mean(pv<0.05), sum(TE>1, na.rm=T))

CHRs.pfs %>% filter(cutpoint==10,  !is.na(pv)) %>% group_by(Tumor) %>% summarise(n(), sum((pv<0.05)), mean(pv<0.05),sum(TE>1, na.rm=T))

CHRs.rr %>% filter(cutpoint==10,  !is.na(pv)) %>% group_by(Tumor) %>% summarise(n(), sum((pv<0.05)), mean(pv<0.05))



study.dat.all %>%
  filter(Tumor != 'All cancer types', (!is.na(os))&(!is.na(time.os))) %>%
  group_by(study, Tumor) %>%
  summarise(n=n()) %>%
  # filter(n>19) %>%
  # group_by(study) %>%
  # summarise(n=max(n)) %>%
  arrange(n) %>% nrow()


uni_hrs_pfs %>%
  filter(!is.na(pv)) %>%
  group_by(studlab, Tumor) %>%
  summarise(n=n()) %>%
  arrange(Tumor) %>%
  View()


study.dat.all.samplesize <- study.dat.all %>%
  # mutate(avail.data = ((!is.na(os))&(!is.na(time.os)))|((!is.na(pfs))&(!is.na(time.pfs)))|((!is.na(rr))) ) %>%
  filter(Tumor != 'All cancer types') %>%
  group_by(study, Tumor) %>%
  summarise(n=n()) # %>% filter(n>19)
nrow(study.dat.all.samplesize)
sum(study.dat.all.samplesize$n)
unique(study.dat.all.samplesize$Tumor)

CHRs.os %>% filter(cutpoint==10  ) %>% View()



CHRs.all <- CHRs.rr %>% mutate(outcome = 'RR') %>%
  rbind( CHRs.pfs %>% mutate(outcome = 'PFS')) %>%
  rbind(CHRs.os %>% mutate(outcome = 'OS'))

CHRs.all %>% filter(Tumor != 'All cancer types') %>%
  group_by(studlab,Tumor) %>% summarise(n()) %>%
  View()
