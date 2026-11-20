library(MultiAssayExperiment)
library(S4Vectors)
library(tidyverse)
library(readxl)
library(dplyr)

# Load original --------------------
# First check in old main data for Recist information

load(here::here("raw-data", "ICB_snv_filtered.RData"))
source(file = here::here('scripts', 'source-scripts', 'interaction_estimation_simulations_functions_Karissa.R'))

select_cols = FALSE

snv_extract <- map(snv, function(x) {
  res <- phenoData(x)@data
  n <- names(res)

  if(select_cols) {
    if("recist" %in% n) {
      res2 <- res %>%  dplyr::select("patientid" = patient,
                "Tumor" = primary,
                "time.pfs" = t.pfs,
                "pfs" = pfs,
                "time.os" = t.os,
                "os" = os,
                "recist" = recist)
      return(res2)
    }

  } else {
    return(res)
  }

})

map(snv_extract, ~names(.x))
all_df <- map(snv_extract, ~filter(.x, primary %in%  c('Melanoma', 'Lung', 'Kidney', 'Ureteral', 'Bladder')))

all_df <- map(all_df,
   ~.x %>% 
     dplyr::select(patient, recist, response, all_of(c("t.pfs","pfs","t.os","os"))))



# Read in all Data Files --------------------------------------------------

# Get list of all .rds files
rds_files <- list.files(path = here::here("raw-data", "raw-study-data"),
                        pattern = "\\.rds$", full.names = TRUE)


# Load into a named list
data_list_raw <- lapply(rds_files, readRDS)
data_list <- data_list_raw
names(data_list) <- tools::file_path_sans_ext(basename(rds_files))

data_list <- map(data_list, ~as_tibble(colData(.x)))


# Load Miao 2 -------------------------------------------------------------

miao.2 <- read_excel( here::here("raw-data", "raw-study-data", "Miao.2.xlsx"))
miao.2 <- miao.2 %>%
  dplyr::select(
              "patientid" = patient_id,
              "Tumor" = cancer_type,
              "time.pfs" = pfs_days,
              "pfs" = pfs_censor,
              "time.os" = os_days  ,
              "os" = os_censor,
              "recist" = RECIST) %>%
  mutate(response = NA,
         tmb = NA,
         pfs = as.numeric(pfs),
         os = as.numeric(os)) %>%
  filter(Tumor %in% c("Bladder", "Kidney", "Lung", "Ureteral", "Melanoma"))



# Clean All ---------------------------------------------------------------


data_list_clean <- map(data_list, function(df) {

  if("CNV_ID" %in% names(df)) {
    df <- filter(df, !is.na(CNV_ID))
  }

  df_res <- dplyr::select(df,
    patientid,
    "Tumor" = cancer_type,
    "time.pfs" = survival_time_pfs,
    "pfs" = event_occurred_pfs,
    "time.os" = survival_time_os,
    "os" = event_occurred_os,
    recist, response,
    tmb = nsTMB_perMb
  ) %>%
    filter(!is.na(tmb)) %>%
    filter(Tumor %in% c("Bladder", "Kidney", "Lung", "Ureteral", "Melanoma"))

  df_res
})


data_list_clean$ICB_Miao2 <- miao.2
data_list_clean %>% unlist()
names(data_list_clean)

data_list_clean <- keep(data_list_clean, ~nrow(.x) > 0)



new_data <- imap_dfr(data_list_clean, ~mutate(.x, study = .y))

new_data <- new_data %>%
  mutate(rr = as.numeric(recode(response, 'NR'='0', 'R'='1')))



# Compare with Original ---------------------------------------------------

compare_study <- function(old_df = study.dat.all,
                          new_df = new_data,
                          study_old, study_new, tumor) {
  old <- old_df %>%
    filter(study == study_old, Tumor == tumor) %>%
    dplyr::select(patientid = "rr_id", rr )

  new <- new_df %>%
    filter(study == study_new, Tumor == tumor) %>%
    mutate(study = str_remove(study, "ICB_")) %>%
    dplyr::select(patientid, rr, response, recist )

#  return(list("old" = old, "new" = new))
  print(nrow(old))
  print(nrow(new))

  old %>%
    full_join(new, by = "patientid")
}

#compare <- compare_study(study_old = "Mariathasan", study_new = "ICB_Mariathasan", tumor = "Kidney")

#old <- compare$old
#new <- compare$new

mariath_blad <- study.dat.all %>%
  filter(study == "Mariathasan") %>%
  filter(Tumor == "Kidney")

new_mariath_blad <- new_data %>%
  filter(study == "ICB_Mariathasan") %>%
  filter(Tumor == "Kidney")


# confirmed that the NAs are SDs with not enough follow-up
compare <- mariath_blad %>% right_join(
  new_mariath_blad,
  by = c("study", "Tumor", "tmb", "os", "time.os", "pfs", "time.pfs", "rr"))








# Compare Totals ----------------------------------------------------------


new_check_endpoint_totals <- new_data %>%
 # filter(Tumor != "All cancer types") %>%
  group_by(study, Tumor) %>%
  summarise(
    n = n(),
    n_pfs = sum(!is.na(pfs) & !is.na(time.pfs)),
    n_pfs_event = sum(pfs, na.rm = TRUE),
    n_os = sum(!is.na(os)),
    n_os_event = sum(os, na.rm = TRUE),
    n_rr = sum(!is.na(rr)),
    n_rr_event = sum(rr, na.rm = TRUE),
    n_with_recist = sum(!is.na(recist)),
    n_cr_event = sum(recist == "CR", na.rm = TRUE),
    n_pr_event = sum(recist == "PR", na.rm = TRUE),
    n_pd_event = sum(recist == "PD", na.rm = TRUE),

  ) %>% arrange(Tumor)


new_check_endpoint_totals %>% flyCSV::flyCSV()

#new_data %>% filter(study == "ICB_Mariathasan" & Tumor == "Bladder") %>% View()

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

  ) %>% arrange(Tumor)

check_endpoint_totals %>% flyCSV::flyCSV()





van_allen <- readRDS(here::here("raw-data",
                "raw-study-data",
                "ICB_Van_Allen.rds"))

van_allen_df <- colData(van_allen)

van_allen_df <- as_tibble(van_allen_df)


van_allen_df <- van_allen_df %>%
  dplyr::select("Tumor" = cancer_type,
                "time.pfs" = survival_time_pfs,
                "pfs" = event_occurred_pfs,
                "os" = survival_time_os,
                "time.os" = event_occurred_os,
                recist, response)


# Run main study data -----------------------------------------------------

study.dat.all$study
Tumor = str_split(study.dat.all$study, "_(?=[^_]+$)", simplify = TRUE) %>%
  as.data.frame()

va <- study.dat.all %>%
  mutate(
) %>%
  dplyr::select(study, Tumor, time.pfs, pfs, os, time.os, rr)

#by = join_by(Tumor, time.pfs, pfs, os, time.os)

all <- van_allen_df %>%
  full_join(va, .)


