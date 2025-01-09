library(tidyverse)

#folder <- "with-goodman_2024-11-11"
folder <- "without-goodman_2024-12-19"

source(here::here("scripts", "create-main-study-df.R"))

if(str_detect(folder, "with-goodman")) {
  source(here::here("scripts", "add-goodman-to-data.R"))
}

source(here::here("scripts", "total-n-per-cohort.R"))
source(here::here("scripts", "generate-results-dfs.R"))

#source(here::here("scripts", "tmb-summary-tables.R"))

