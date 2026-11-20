library(tidyverse)
library(patchwork)
library(ggh4x)

data_date <- "2026-05-31"
load(here::here("data", paste0("study.dat.all", "_", data_date, ".RData")))

# Supplemental Table 2 ---------------------------------------------------


# Table S2: THIS HAS TOTALS TO CHECK OMITTED
check_endpoint_totals <- study.dat.all %>%
  filter(Tumor != "All cancer types") %>%
  group_by(study, Tumor) %>%
  summarise(
    n = n(),
    n_pfs = sum(!is.na(pfs)),
    n_pfs_event = sum(pfs, na.rm = TRUE),
    n_os = sum(!is.na(os)),
    n_os_event = sum(os, na.rm = TRUE),
    n_rr = sum(!is.na(rr)),
    n_rr_event = sum(rr, na.rm = TRUE),
    n_cbr = sum(!is.na(cbr)),
    n_cbr_event = sum(cbr, na.rm = TRUE),

  ) %>% arrange(study)

# Supplemental Table 2
write_csv(check_endpoint_totals, file = here::here("data", "check_endpoint_totals.csv"))

check_endpoint_totals %>%
  group_by(study) %>%
  summarise(total_n = sum(n, na.rm = TRUE)) %>%
  dplyr::select(study, total_n) %>%
  distinct() %>% arrange(desc(total_n))

# checked these against excel
pfs_n <- check_endpoint_totals %>%
  dplyr::select(study, Tumor, n_pfs) %>%
  filter(n_pfs > 0) %>%
  filter(n_pfs > 19) %>%
  unique() %>%
  group_by(Tumor) %>%
  summarise(n_studies_total = n())


os_n <- check_endpoint_totals %>%
  dplyr::select(study, Tumor, n_os) %>%
  filter(n_os > 0) %>%
  filter(n_os > 19) %>%
  unique() %>%
  group_by(Tumor) %>%
  summarise(n_studies_total = n())

rr_n <- check_endpoint_totals %>%
  dplyr::select(study, Tumor, n_rr) %>%
  filter(n_rr > 0) %>%
  filter(n_rr > 19) %>%
  unique() %>%
  group_by(Tumor) %>%
  summarise(n_studies_total = n())

studies_ordered_by_n <- check_endpoint_totals %>%
  ungroup() %>%
  mutate(study = fct_recode(
    study,
    `Miao, D #1` = "Miao.1",
    `Miao, D #2` = "Miao.2",
    `Rizvi, NA` = "Rizvi.15",
    `Rizvi, H` = "Rizvi.18",
    `Van Allen` = "Van_Allen"
  )) %>%
  group_by(study) %>%
  summarise(n_studies_total = sum(n)) %>%
  arrange(desc(n_studies_total)) %>%
  pull(study)

#save(studies_ordered_by_n, file = here::here("data", "studies_ordered_by_n.RData"))

save(studies_ordered_by_n, file = here::here("data", "studies_ordered_by_n.RData"))

source(here::here("scripts", "source-scripts", "build-study-color-map.R"))


# TMB ---------------------------------------------------------------------
study.dat.all %>% filter(Tumor != "All cancer types") %>%
  dplyr::select(tmb_cont, Tumor) %>%
  tbl_continuous(variable = tmb_cont)


