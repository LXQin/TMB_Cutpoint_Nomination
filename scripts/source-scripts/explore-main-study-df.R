library(tidyverse)
library(gtsummary)
library(Biobase)


load(here::here("data", "study.dat.all_2026-05-18.RData"))

# Explore ----------------------------------------------------------------

study.dat.all %>%
  group_by(study, Tumor) %>%
  count()

study.dat.all %>%
  dplyr::select(study, Tumor) %>%
  unique() %>%
  group_by(Tumor) %>%
  count()

x <- study.dat.all %>%
  filter(study == "Braun")
# Check CBR Numbers match old RR numbers

study.dat.all %>%
  dplyr::select(study, Tumor, tmb) %>%
  tbl_summary(by = Tumor) %>%
  add_overall()


# Supplemental Table 1 ---------------------------------------------------


study.dat.all %>%
  dplyr::select(study, Tumor, tmb_cont) %>%
  tbl_continuous(variable = tmb_cont, by = Tumor) %>%
  add_overall() |>
  modify_missing_symbol(
    symbol = "MISSING",
    columns = stat_1,
    rows = row_type == "level"
    
  )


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

load(here::here("raw-data", "ICB_snv_filtered.RData"))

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