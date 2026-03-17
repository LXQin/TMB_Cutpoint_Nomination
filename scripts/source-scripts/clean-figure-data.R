library(tidyverse)
library(patchwork)
library(ggh4x)
library(scales)

#load(here::here("data", "studies_ordered_by_n.RData"))

load(here::here("data", "NEWstudies_ordered_by_n.RData"))

# Remove Studies ----------------------------------------------------------

# THIS HAS TOTALS TO CHECK OMITTED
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


# Remove Studies < 20 data points -----------------------------------------

# Identify study-tumor pairs with fewer than 20 data points for each endpoint (to be removed)
pfs_remove <- check_endpoint_totals %>%
  filter(n_pfs < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor))

os_remove <- check_endpoint_totals %>%
  filter(n_os < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor))

rr_remove <- check_endpoint_totals %>%
  filter(n_rr < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor))


# Prep Individual Studies Data -------------------------------------------------

# * OS ----------
os_dat <- CHRs.os %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor)) %>%
  mutate(analysis = "Overall Survival (HR)")

# Jung already removed
check <- os_dat %>%
  dplyr::filter(for_removal %in% os_remove$for_removal) %>%
  dplyr::select(for_removal) %>%
  distinct()
check

os_dat <- os_dat %>%
  dplyr::filter(!(for_removal %in% os_remove$for_removal))

table(os_dat$study_author)
table(os_dat$study_author, os_dat$Tumor)

# * PFS ------------
pfs_dat <- CHRs.pfs %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor)) %>%
  mutate(analysis = "Progression-free Survival (HR)")

check <- pfs_dat %>%
  dplyr::filter(for_removal %in% pfs_remove$for_removal) %>%
  dplyr::select(for_removal) %>% distinct()

check

pfs_dat <- pfs_dat %>%
  dplyr::filter(!(for_removal %in% pfs_remove$for_removal))

table(pfs_dat$study_author)
table(pfs_dat$study_author, pfs_dat$Tumor)

# * RR ----------------------
rr_dat <- CHRs.rr %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor))%>%
  mutate(analysis = "Clinical Benefit Rate (OR)")

check <- rr_dat %>%
  dplyr::filter(for_removal %in% rr_remove$for_removal) %>%
  dplyr::select(for_removal) %>% distinct()

check

rr_dat <- rr_dat %>%
  dplyr::filter(!(for_removal %in% rr_remove$for_removal))

table(rr_dat$study_author)
table(rr_dat$study_author, rr_dat$Tumor)


# * Bind All & Create Variables --------------------------------------------

# Combine cleaned OS, PFS, and RR datasets into one
all <- os_dat %>%
  bind_rows(pfs_dat) %>%
  bind_rows(rr_dat)

# Create plotting variables: significance, point size, p-value bins
all <- all %>%
  mutate(point.sig = case_when(
    pv <= 0.05 ~ "significant",
    pv > 0.05 ~ "not significant")) %>%
  mutate(point.size.nonsig =
           case_when(
             pv > 0.05 ~ .5,
             TRUE ~ 0)) %>%
  mutate(point.size.sig =
           case_when(
             pv <= 0.05 ~ 1/pv,
             pv > 0.05 ~ 0)) %>%

  mutate(point.size.IJ =
           case_when(
             (pv <= 0.0001) ~ "p ≤ 0.0001",
             (pv <= 0.001) ~ "0.0001 < p ≤ 0.001",
             (pv <= 0.01) ~ "0.001 < p ≤ 0.01",
             (pv <= 0.05) ~ "0.01 < p ≤ 0.05",
             pv > 0.05 ~ "p > 0.05",
             TRUE ~ NA_character_
           )) %>%

  # create HRs
  mutate(TE = exp(TE)) %>%

  # Truncate extreme HR/OR values
  mutate(TE = case_when(
    analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3 ~ 3,
    analysis == "Clinical Benefit Rate (OR)" & TE > 10 ~ 10,
    TRUE ~ TE))


# Prep Meta Data ----------------------------------------------------------


os_dat <- RMA.pvals.os %>%
  mutate(analysis = "Overall Survival (HR)")

pfs_dat <- RMA.pvals.pfs %>%
  mutate(analysis = "Progression-free Survival (HR)")

rr_dat <- RMA.pvals.rr %>%
  mutate(analysis = "Clinical Benefit Rate (OR)")

all_m <- os_dat %>%
  bind_rows(pfs_dat) %>%
  bind_rows(rr_dat)


all_m <- all_m %>%
  filter(model=='Two-stage') %>%
  dplyr::select(
    TE = effect,
    pv = pv,
    Tumor = Tumor,
    cutpoint = cutpoint,
    analysis
  ) %>%
  mutate( studlab = "Overall",
          seTE = NA) %>%

  # significance
  mutate(point.sig = case_when(
    pv<= 0.05 ~ "significant",
    pv > 0.05 ~ "not significant")) %>%
  mutate(point.size.nonsig =
           case_when(
             pv > 0.05 ~ .5,
             TRUE ~ 0)) %>%
  mutate(point.size.sig =
           case_when(
             pv <= 0.05 ~ 1/pv,
             pv > 0.05 ~ 0)) %>%


  mutate(point.size.IJ =
           case_when(
             (pv <= 0.0001) ~ "p ≤ 0.0001",
             (pv <= 0.001) ~ "0.0001 < p ≤ 0.001",
             (pv <= 0.01) ~ "0.001 < p ≤ 0.01",
             (pv <= 0.05) ~ "0.01 < p ≤ 0.05",
             pv > 0.05 ~ "p > 0.05",
             TRUE ~ NA_character_
           )) %>%

  # create HRs
  mutate(TE = exp(TE)) %>%

  #  large HR truncated
  mutate(TE = case_when(
    (analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3) ~ 3,
    (analysis %in% c("Clinical Benefit Rate (OR)") & TE > 10) ~ 10,

    TRUE ~ TE)) %>%
  filter(Tumor != 'All cancer types')



# * Relevel -----------------------------------------------------------------


all_m$Tumor <- fct_relevel(all_m$Tumor, "Melanoma",
                           "Lung",
                           "Bladder",
                           "Ureteral",
                           "Kidney")


all_m$point.size.IJ <- fct_relevel(all_m$point.size.IJ,
                                   "p ≤ 0.0001",
                                   "0.0001 < p ≤ 0.001",
                                   "0.001 < p ≤ 0.01",
                                   "0.01 < p ≤ 0.05",
                                   "p > 0.05")

all_m$point.size.IJ <- fct_rev(all_m$point.size.IJ)


all_m <- all_m %>%
  mutate(studlab = fct_recode(
    studlab,
    `Miao, D #1` = "Miao.1",
    `Miao, D #2` = "Miao.2",
    `Rizvi, NA` = "Rizvi.15",
    `Rizvi, H` = "Rizvi.18",
    `Van Allen` = "Van_Allen"
  ))




# Combine All Data --------------------------------------------------------


all_all_raw <- all %>%
  bind_rows(all_m)
#
# all_all <- all %>%
#   left_join(all_m, by = c("Tumor", "cutpoint", "analysis"),suffix = c("", "_overall"))

all_all_raw <- all_all_raw %>%
  mutate(facet = case_when(
    studlab == "Overall" ~ "Overall Effect",
    TRUE ~ "Individual Study"
  )) %>%
  mutate(overall_point = case_when(
    studlab == "Overall" ~ "Overall Effect",
    TRUE ~ "Individual Study"
  ))



# * Relevel -----------------------------------------------------------------

# Reorder tumor types for consistent plotting
all$Tumor2 <- fct_relevel(all$Tumor, "Melanoma",
                          "Lung",
                          "Bladder",
                          "Ureteral",
                          "Kidney")

# Recode study labels to clearer names
all <- all %>%
  mutate(studlab = fct_recode(
    studlab,
    `Miao, D #1` = "Miao.1",
    `Miao, D #2` = "Miao.2",
    `Rizvi, NA` = "Rizvi.15",
    `Rizvi, H` = "Rizvi.18",
    `Van Allen` = "Van_Allen"
  ))


all$point.size.IJ <- fct_relevel(all$point.size.IJ,
                                 "p ≤ 0.0001",
                                 "0.0001 < p ≤ 0.001",
                                 "0.001 < p ≤ 0.01",
                                 "0.01 < p ≤ 0.05",
                                 "p > 0.05")

all$point.size.IJ <- fct_rev(all$point.size.IJ)
