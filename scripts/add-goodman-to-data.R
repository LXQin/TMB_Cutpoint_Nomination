library(tidyverse)
library(patchwork)
library(ggsurvfit)

time_censor_os <- 36
time_censor_pfs <- 24


gm <- read_csv(here::here("raw-data", "Goodmans.csv"))

gm <- gm %>%
  mutate(Tumor = case_when(
    str_detect(Histology, "Melanoma") ~ "Melanoma",
    str_detect(Histology, "Bladder", ) ~ "Bladder",
    str_detect(Histology, "RCC") ~ "Kidney",
    str_detect(Histology, "NSCLC") ~ "Lung",
    str_detect(Histology, "Urethral") ~ "Ureteral",
    TRUE ~ NA_character_

  )) %>%
  mutate(time.pfs = PFS,
         time.os = NA,
         os = NA) %>%
  rename(tmb_cont = `Mutations per megabase`) %>%
  mutate(
    # CHECK ENDPOINT DEFINITION
    pfs = `PFS IND`,
    tmb_log10 = log10( tmb_cont + .5 ))%>%
  mutate(study = "Goodman") %>%
  mutate(tmb = case_when(
    tmb_cont >= 10 ~ TRUE,
    tmb_cont < 10 ~ FALSE
  )) %>%
  mutate(pfs_before_6_mos = case_when(
    (`PFS IND` == 1 & PFS <= 6) ~ "yes",
    TRUE ~ "no"
  )) %>%
  mutate(rr = case_when(
    `Best response` %in% c("CR", "PR") ~ 1,
    `Best response` == "SD" & pfs_before_6_mos == "no" ~ 1,
    `Best response` %in% c("PD", "SD") ~ 0,
    TRUE ~ NA_real_
  ))


survfit2(Surv(time.pfs, pfs) ~ 1, data = gm) %>%
  ggsurvfit::ggsurvfit(.)

gm <- gm %>% dplyr::select(any_of(c(names(study.dat.all), "Histology")))

# eventtime censoring:
# all pfs events after 36 months
gm <- gm %>%
  mutate( pfs = replace(pfs, time.pfs > time_censor_pfs, 0)) %>%
  mutate(time.pfs = replace(time.pfs, time.pfs > time_censor_pfs, time_censor_pfs))


gm <- gm %>% filter(!is.na(Tumor))

#save(gm, here::here("data", "goodman.RData"))
table(gm$Tumor)
gm %>% group_by(Tumor) %>% count()

study.dat.all <- bind_rows(study.dat.all, gm)


