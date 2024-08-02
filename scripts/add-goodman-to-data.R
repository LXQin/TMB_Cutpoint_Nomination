library(tidyverse)
library(patchwork)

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
    pfs = case_when(`Best response` == "PD" ~ 1, TRUE ~ 0),
    tmb_log10 = log10( tmb_cont + .5 ))%>%
  mutate(study = "Goodman") %>%
  mutate(tmb = case_when(
    tmb_cont >= 10 ~ TRUE,
    tmb_cont < 10 ~ FALSE
  )) %>%
  mutate(rr = case_when(
    `Best response` %in% c("CR", "PR") ~ 1,
    `Best response` %in% c("PD", "SD") ~ 0,
    TRUE ~ NA_real_
  ))

gm <- gm %>% dplyr::select(any_of(c(names(study.dat.all), "Histology")))

# Filter out cancers not included in other data sets --------
# table(gm$Histology, gm$Tumor, useNA ="always") %>%
#   as.data.frame() %>%
#   filter(Freq > 0 | is.na(Freq)) %>%
#   View()

gm <- gm %>% filter(!is.na(Tumor))

study.dat.all <- bind_rows(study.dat.all, gm)
