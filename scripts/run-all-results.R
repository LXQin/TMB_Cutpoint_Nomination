library(tidyverse)

#folder <- "with-goodman_2025-01-21"
folder <- "without-goodman_2026-05-31"
#folder <- "without-goodman_2025-01-12"
 
#source(here::here("scripts", "source-scripts", "create-main-study-df.R"))

if(str_detect(folder, "with-goodman")) {
  source(here::here("scripts", "add-goodman-to-data.R"))
}

source(here::here("scripts", "source-scripts", "total-n-per-cohort.R"))

source(here::here("scripts", "source-scripts", "generate-results-dfs.R"))










# Sensitivity Analyses -------
#exclude_parameters <- c("Samstein", "Samstein_Melanoma")
#exclude_parameters <- c("Liu", "Liu_Melanoma")
#exclude_parameters <- c("Miao.2", "Miao.2_Melanoma")
#exclude_parameters <- c("Van_Allen", "Van_Allen_Melanoma")

#source(here::here("scripts", "source-scripts", "sensitivity-generate-results-dfs.R"))

# Misc Tables --------------
#source(here::here("scripts", "tmb-summary-tables.R"))

