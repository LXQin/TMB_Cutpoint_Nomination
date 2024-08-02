library(ggpubr)
library(scales)

# load(here::here("raw-data", "ICB_snv_filtered.RData"))
# source(file =
#          here::here('scripts',
#                     'interaction_estimation_simulations_functions_Karissa.R'))

source(here::here("scripts", "generate-results-dfs.R"))

# Prep Data ---------------------------------------------------------------

# this chunk arranges the data in a long-form data frame

# study <- names(snv)
# tumors <- tab_TMB10 <- tab_TMB10_event <- data.summary <- NULL
# time_censor <- 36
# study.dat.all <- NULL
#
# selected.tumors <- c('Melanoma', 'Lung', 'Kidney', 'Ureteral', 'Bladder')#,  'Other'
#
# # Arranging the data of the selected tumors in a data frame
# for (j in seq_along(selected.tumors)){
#   tum <- selected.tumors[j]
#   study.dat <- NULL
#   for (i in seq_along(study)){
#     # Use unclass(phenoData(snv[[i]])) to explore the data object phenoData(snv[[i]])
#     # extracting outcomes:
#     OS_study <- phenoData(snv[[i]])$os[ phenoData(snv[[i]])$primary ==tum ]
#     PFS_study <- phenoData(snv[[i]])$pfs[ phenoData(snv[[i]])$primary ==tum ]
#     RR_study <- phenoData(snv[[i]])$response[ phenoData(snv[[i]])$primary ==tum ] %>%
#       recode(., 'NR'='0', 'R'='1') %>% as.numeric(.)
#
#     # extracting time of event:
#     if(length(PFS_study)!=0){
#       time.pfs <- phenoData(snv[[i]])$t.pfs[ phenoData(snv[[i]])$primary == tum ]
#       tmb <- phenoData(snv[[i]])$nsTMB_perMb[ phenoData(snv[[i]])$primary == tum]
#       tmb_log10 = log10( tmb + .5 )
#     }else{
#       time.pfs <- NA
#     }
#
#     if(length(OS_study) != 0){
#       time.os <- phenoData(snv[[i]])$t.os[ phenoData(snv[[i]])$primary == tum ]
#       tmb <- phenoData(snv[[i]])$nsTMB_perMb[ phenoData(snv[[i]])$primary == tum]
#       tmb_log10 = log10( tmb + .5 )
#     }else{
#       time.os <- NA
#     }
#     if(length(RR_study)!=0){
#       tmb <- phenoData(snv[[i]])$nsTMB_perMb[ phenoData(snv[[i]])$primary == tum]
#       tmb_log10 = log10( tmb + .5 )
#     }
#     if( (length(OS_study)==0) & (length(PFS_study)==0)  & (length(RR_study)==0) ) next
#     # outcomes, tmb, eventimes in one data frame:
#     study.dat <- rbind(data.frame(study = rep(study[i], length(tmb)), Tumor = tum,
#                                   tmb = (tmb>=10), tmb_log10= tmb_log10,
#                                   tmb_cont = tmb,
#                                   os = OS_study, time.os = time.os,
#                                   pfs = PFS_study, time.pfs = time.pfs,
#                                   rr = RR_study),
#                        study.dat)
#   }
#   # eventtime censoring at 36 months :
#   study.dat <- study.dat %>%
#     mutate( os = replace(os, time.os > time_censor, 0), pfs = replace(pfs, time.pfs > time_censor, 0)) %>%
#     mutate(time.os = replace(time.os, time.os > time_censor, time_censor),
#            time.pfs = replace(time.pfs, time.pfs > time_censor, time_censor))
#
#   study.dat.all <- rbind(study.dat, study.dat.all)
#
#   # Summary tables for the paper
#   tab <- study.dat %>%
#     filter(!is.na(time.os)) %>%
#     group_by(Tumor,study) %>%
#     summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n())
#   tab0 <- study.dat %>%
#     filter(!is.na(time.os)) %>%
#     group_by(Tumor) %>%
#     summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n()) %>% mutate(study = 'All studies')
#   tab <- rbind(tab, tab0[colnames(tab)]) %>% mutate(os=NA)
#   tab_TMB10 <- rbind(tab, tab_TMB10)
#
#   tab_event <- study.dat %>% mutate(os = recode(os, '0'='Censored', '1' = 'Event')) %>%
#     filter(!is.na(time.os)) %>%
#     group_by(Tumor,study,os) %>%
#     summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n())
#   tab0_event <- study.dat %>% mutate(os = recode(os, '0'='Censored', '1' = 'Event')) %>%
#     filter(!is.na(time.os)) %>%
#     group_by(Tumor,os) %>%
#     summarise(`% TMB>10` = round(mean(tmb)*100, digits = 1) , `Sample size` = n()) %>% mutate(study = 'All studies')
#   tab_event <- rbind(tab_event, tab0_event[colnames(tab_event)])
#   tab_TMB10_event <- rbind(tab_event, tab_TMB10_event)
# }

# Add Goodman ---------------------------------------------------

#source(here::here("scripts", "add-goodman-to-data.R"))


# -------------------------------------------------------------------------




# TMB ranges per tumor/study:
study.dat.all %>% mutate(tmb_cont = as.numeric(tmb_cont)) %>%
  filter(!is.na(time.os)) %>%
  group_by(Tumor, study) %>%
  summarize( Min = min(tmb_cont) , Max = max(tmb_cont) ) %>%
  knitr::kable(.)
# TMB ranges per tumor:

study.dat.all %>% mutate(tmb_cont = as.numeric(tmb_cont)) %>%
  filter(!is.na(time.os)) %>%
  filter(tmb_cont>0) %>%
  group_by(Tumor) %>%
  summarize( Min = min(tmb_cont) , Max = max(tmb_cont)) %>% knitr::kable(.)

# Sample sizes per tumor/study
study.dat.all.samplesize <- study.dat.all %>%
  group_by(study, Tumor) %>%
  summarise(n=n()) # %>% mutate(n=n/355)



pl_data <- study.dat.all %>% left_join(study.dat.all.samplesize) %>%
  filter(Tumor != 'All cancer types')




# Relevel  ---------------------------------------------------------

pl_data$study %>% table()

pl_data_2 <- pl_data %>%
  mutate(study = fct_recode(
    study,
    `Miao, D #1` = "Miao.1",
    `Miao, D #2` = "Miao.2",
    `Rizvi, NA` = "Rizvi.15",
    `Rizvi, H` = "Rizvi.18",
    `Van Allen` = "Van_Allen"
  ))

# relevel tumor type
pl_data_2$Tumor <- fct_relevel(pl_data_2$Tumor, "Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney")

c <- pl_data_2 %>%
  dplyr::select(study, n) %>%
  distinct() %>%
  group_by(study) %>%
  summarise(n_total = sum(n))%>%
  arrange(desc(n_total))

levels(pl_data_2$study) <-  c$study


# Plot --------------------------------------------------------------------



# Boxplot Version --------------------------

# Custom function for y-axis labels
log_labels <- function(x) {
  sapply(x, function(y) {
    log_value <- round(log10(y), 1)  # log value
    real_value <- round(y, 1)  # real value rounded to 2 decimal places
    paste(real_value, " [", log_value,  "]", sep = "")
  })
}

log_labels(pl_data_2$tmb_cont)

pl_data_2 %>%
  rename("Study" = study) %>%
  ggplot() +
  # geom_hline(yintercept = log10(10), color = 'black', alpha=0.5)+
  geom_boxplot(aes(x=n, y = tmb_cont + 1, fill=Study), width=16, alpha = .6) +
  #ylim(c(0, 10^3)) +

  # scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x),
  #               labels = trans_format("log10", function(x) round(x, 2))
  #               #,
  #               # labels = trans_format("log10", math_format(10^.x)
  #
  # ) +
# ylim(c(0,200)) +


  scale_y_log10(
    breaks = trans_breaks("log10", n = 8, function(x) 10^x),
    labels = log_labels,
  #  limits = c(0, 100)
  ) +
  scale_x_continuous(expand = c(.01, .01),
                     breaks =  seq(from = 0, to = 401, by = 50)) +
  facet_grid(Tumor~.) +
  # scale_y_log10() +
  # scale_x_log10() +
  ylab(bquote("Tumor Mutational Burden [" ~  Log[10] ~ "(TMB)]")) +

  xlab('Sample Size')+

  theme_bw(base_size = 16) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 90))



ggsave(here::here("outputs", "outputs_2024-07-10",  "fig-1-tmb-boxplot-log.png"),
       height = 7, width = 9)



# Boxplot Version 2 -------------------------------------------------------

p <- pl_data_2 %>%
  rename("Study" = study) %>%
  ggplot() +
  # geom_hline(yintercept = log10(10), color = 'black', alpha=0.5)+
  geom_boxplot(aes(x=n, y = tmb_cont, fill=Study), width=16, alpha = .6) +

  scale_x_continuous(expand = c(.01, .01),
                     breaks =  seq(from = 0, to = 401, by = 50)) +
  facet_grid(Tumor~.) +
  # scale_y_log10() +
  # scale_x_log10() +
  ylab(bquote("Tumor Mutational Burden")) +

  xlab('Sample Size')+

  theme_bw(base_size = 20) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 90))


ggsave(plot = p,
       filename = here::here("outputs", "outputs_2024-07-10", "fig-1-tmb-boxplot.png"),
       height = 10, width = 9)

p2 <- p +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90))

ggsave(plot = p2,
       filename = here::here("outputs", "outputs_2024-07-10", "fig-1-tmb-boxplot_no-grid.png"),
       height = 10, width = 9)


