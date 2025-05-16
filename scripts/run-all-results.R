library(tidyverse)

#folder <- "with-goodman_2025-01-21"
folder <- "without-goodman_2025-05-16"
#folder <- "without-goodman_2025-01-12"

source(here::here("scripts", "source-scripts", "create-main-study-df.R"))

if(str_detect(folder, "with-goodman")) {
  source(here::here("scripts", "add-goodman-to-data.R"))
}

source(here::here("scripts", "source-scripts", "total-n-per-cohort.R"))

source(here::here("scripts", "source-scripts", "generate-results-dfs.R"))

#source(here::here("scripts", "tmb-summary-tables.R"))

