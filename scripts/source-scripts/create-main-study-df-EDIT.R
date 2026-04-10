library(ggpubr)
library(tidyverse)
library(gtsummary)
library(metarep)
library(Biobase)

load(here::here("raw-data", "ICB_snv_filtered.RData"))

# source(file = here::here('scripts', 'source-scripts', 
# 'interaction_estimation_simulations_functions_Karissa.R'))

# this chunk arranges the data in a long-form data frame
study <- names(snv)
tumors <- tab_TMB10 <- tab_TMB10_event <- data.summary <- NULL
time_censor_os <- 36
time_censor_pfs <- 24
study.dat.all <- NULL
sample.size.lim <- 20

selected.tumors <- c('Melanoma', 'Lung', 'Kidney', 'Ureteral', 'Bladder')#,  'Other'

#pdf( here::here("outputs",'forestplots_at_10.pdf'), width = 9, height = 3.5)

# Arranging the data of the selected tumors in a data frame
for (j in seq_along(selected.tumors)){
  tum <- selected.tumors[j]
  study.dat <- NULL

  for (i in seq_along(study)){
    # Use unclass(phenoData(snv[[i]])) to explore the data object phenoData(snv[[i]])
    # extracting outcomes:
    OS_study <- phenoData(snv[[i]])$os[ phenoData(snv[[i]])$primary ==tum ]
    PFS_study <- phenoData(snv[[i]])$pfs[ phenoData(snv[[i]])$primary ==tum ]

    # This was formerly rr
    CBR_study <- phenoData(snv[[i]])$response[ phenoData(snv[[i]])$primary ==tum ] %>%
      recode(., 'NR'='0', 'R'='1') %>% as.numeric(.)
    
    # This is now defined by RECIST
    RR_study <- phenoData(snv[[i]])$recist[ phenoData(snv[[i]])$primary ==tum ] %>%
      as.character()

    if(length(RR_study) > 0) {
      RR_study <- RR_study %>%
        recode(., 'NR'='0','SD'= '0', 'PD' = '0', 'CR'='1', 'PR'='1') %>% as.numeric(.)
    }

    # extracting time of event:
    if(length(PFS_study)!=0){
      time.pfs <- phenoData(snv[[i]])$t.pfs[ phenoData(snv[[i]])$primary == tum ]
      tmb <- phenoData(snv[[i]])$nsTMB_perMb[ phenoData(snv[[i]])$primary == tum]
      tmb_log10 = log10( tmb + .5 )
      pfs_id = phenoData(snv[[i]])$patient[ phenoData(snv[[i]])$primary == tum]
    }else{
      time.pfs <- NA
    }

    if(length(OS_study) != 0){
      time.os <- phenoData(snv[[i]])$t.os[ phenoData(snv[[i]])$primary == tum ]
      tmb <- phenoData(snv[[i]])$nsTMB_perMb[ phenoData(snv[[i]])$primary == tum]
      tmb_log10 = log10( tmb + .5 )
      os_id = phenoData(snv[[i]])$patient[ phenoData(snv[[i]])$primary == tum]
    }else{
      time.os <- NA
    }

    if(length(RR_study)!=0){
      tmb <- phenoData(snv[[i]])$nsTMB_perMb[ phenoData(snv[[i]])$primary == tum]
      tmb_log10 = log10( tmb + .5 )
      rr_id = phenoData(snv[[i]])$patient[phenoData(snv[[i]])$primary == tum]
    }

    if( (length(OS_study)==0) & (length(PFS_study)==0)  & (length(RR_study)==0) ) next
    # outcomes, tmb, eventimes in one data frame:
    study.dat <- rbind(data.frame(study = rep(study[i], length(tmb)), Tumor = tum,
                                  tmb = (tmb>=10), tmb_log10= tmb_log10,
                                  tmb_cont = tmb,
                                  os_id = os_id,
                                  os = OS_study, time.os = time.os,
                                  pfs_id = pfs_id,
                                  pfs = PFS_study,
                                  time.pfs = time.pfs,
                                  rr_id = rr_id,
                                  rr = RR_study, 
                                  cbr = CBR_study
                             #     recist_full = RECIST_study_full
                                ),
                       study.dat)
  }

  # eventtime censoring:
  study.dat <- study.dat %>%
    mutate( os = replace(os, time.os > time_censor_os, 0),
            pfs = replace(pfs, time.pfs > time_censor_pfs, 0)) %>%
    mutate(time.os = replace(time.os, time.os > time_censor_os, time_censor_os),
           time.pfs = replace(time.pfs, time.pfs > time_censor_pfs, time_censor_pfs))

  study.dat.all <- rbind(study.dat, study.dat.all)

  # get prevalence of TMB > 10 per study, per tumor type
  tab <- study.dat %>%
    filter(!is.na(time.os)) %>%
    group_by(Tumor, study) %>%
    summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n())

  # get prevalence of TMB > 10 per tumor type
  tab0 <- study.dat %>%
    filter(!is.na(time.os)) %>%
    group_by(Tumor) %>%
    summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n()) %>%
    mutate(study = 'All studies')

  # bind together
  tab <- rbind(tab, tab0[colnames(tab)]) %>%
    mutate(os=NA)

  tab_TMB10 <- rbind(tab, tab_TMB10)

  # get high TMB prev per censored vs not (per study, per cancer)
  tab_event <- study.dat %>%
    mutate(os = recode(os, '0'='Censored', '1' = 'Event')) %>%
    filter(!is.na(time.os)) %>%
    group_by(Tumor,study,os) %>%
    summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n())

  tab0_event <- study.dat %>% mutate(os = recode(os, '0'='Censored', '1' = 'Event')) %>%
    filter(!is.na(time.os)) %>%
    group_by(Tumor,os) %>%
    summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n()) %>%
    mutate(study = 'All studies')

  tab_event <- rbind(tab_event, tab0_event[colnames(tab_event)])
  tab_TMB10_event <- rbind(tab_event, tab_TMB10_event)
}



# Prepare for Pipeline ---------------------------------------------------
# study.dat.all <- study.dat.all %>%
#   dplyr::select(-contains("_id"), -recist_full) %>%
#   rename("rr_old" = rr) %>%
#   rename("rr" = "recist")

study.dat.all <- study.dat.all %>%
  dplyr::select(-contains("_id"))

save(here::here("data", "study.dat.all"))

# Explore ----------------------------------------------------------------



study.dat.all %>%
  select(study, Tumor, tmb) %>%
  tbl_summary(by = Tumor) %>%
  add_overall()

study.dat.all %>%
  select(study, Tumor, tmb_cont) %>%
  tbl_continuous(variable = tmb_cont, by = Tumor) %>%
  add_overall() |>
  modify_missing_symbol(
    symbol = "--",
    columns = all_stat_cols(),
    rows = variable == "Tumor")

check <- study.dat.all %>%
  group_by(study, Tumor) %>%
  count()

x <- study.dat.all %>%
  filter(study == "Braun")
# Check CBR Numbers match old RR numbers

cbr_data <- study.dat.all %>% 
  group_by(study, Tumor) %>% 
  nest() %>%
  mutate(data = map(data, ~filter(.x, !is.na(cbr)))) %>%
  unnest(cols = c(data))

cbr_data %>%
  group_by(study, Tumor) %>%
  dplyr::count() %>% flyCSV::flyCSV()
  
# Check new RR numbers

rr_data <- study.dat.all %>% 
  group_by(study, Tumor) %>% 
  nest() %>%
  mutate(data = map(data, ~filter(.x, !is.na(rr)))) %>%
  unnest(cols = c(data))

rr_data %>%
  group_by(study, Tumor) %>%
  dplyr::count() %>% flyCSV::flyCSV()

# Check Tumors per study ------------------------------------------------------------------

study.dat.all %>% dplyr::select(study, Tumor) %>%
  distinct() %>%
  group_by(Tumor) %>% dplyr::count()

study.dat.all %>% 
  dplyr::select(study, Tumor) %>%
  distinct() %>%
  group_by(Tumor) %>% dplyr::count()

# study.dat.all %>%

#   group_by(study, Tumor) %>% count() %>% View()

x <- study.dat.all %>% filter(study == "Samstein") %>%
  filter(Tumor == "Melanoma") %>%
  filter(!is.na(pfs))

x <- study.dat.all %>% filter(study == "Samstein") %>%
  filter(Tumor == "Melanoma") %>%
  filter(!is.na(pfs))


x <- study.dat.all %>% 
  filter(study == "Rizvi.15") 


# Check raw data ---------------------------------------------------------


snv_extract <- map(snv, function(x) {
  res <- phenoData(x)@data
  n <- names(res)
})

x <- phenoData(snv$Samstein)@data 

#x <- snv$Samstein@experimentData 
y <- x %>% filter(primary == "Melanoma") 
table(y$recist)

x <- phenoData(snv$Jung)@data 

#x <- snv$Samstein@experimentData 
y <- x %>% filter(primary == "Lung") 
table(y$recist)
