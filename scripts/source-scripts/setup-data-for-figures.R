library(tidyverse)
library(patchwork)
library(ggh4x)
library(scales)


#load(here::here("data", "studies_ordered_by_n.RData"))
load(here::here("data", "studies_ordered_by_n.RData"))#

results_file <- tail(sort(list.files(here::here("data"), pattern = "^results_dfs_.*\\.RData$", full.names = TRUE)), 1)
load(results_file)

load(here::here("data", paste0("study.dat.all", "_", Sys.Date(), ".RData")))

# ─────────────────────────────────────────────────────────────
# STEP 1: Identify study-tumor pairs with < 20 observations
# ─────────────────────────────────────────────────────────────

endpoint_totals <- study.dat.all %>%
  filter(Tumor != "All cancer types") %>%
  group_by(study, Tumor) %>%
  summarise(
    n_pfs = sum(!is.na(pfs)),
    n_os = sum(!is.na(os)),
    n_rr = sum(!is.na(rr)),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = starts_with("n_"), names_to = "endpoint", values_to = "n") %>%
  filter(n < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor)) %>%
  separate(endpoint, into = c("drop", "endpoint"), sep = "_", remove = TRUE) %>%
  distinct(for_removal, endpoint)

# ─────────────────────────────────────────────────────────────
# STEP 2: Function to clean per-endpoint datasets
# ─────────────────────────────────────────────────────────────

clean_data <- function(data, endpoint_label, removal_df) {
  data %>%
    filter(Tumor != "All cancer types") %>%
    mutate(
      study_author = studlab,
      for_removal = paste0(study_author, "_", Tumor),
      analysis = endpoint_label
    ) %>%
    filter(!for_removal %in% removal_df$for_removal)
}

os_dat <- clean_data(CHRs.os, "Overall Survival (HR)", filter(endpoint_totals, endpoint == "os"))
pfs_dat <- clean_data(CHRs.pfs, "Progression-free Survival (HR)", filter(endpoint_totals, endpoint == "pfs"))
#rr_dat <- clean_data(CHRs.rr, "Clinical Benefit Rate (OR)", filter(endpoint_totals, endpoint == "rr"))
rr_dat <- clean_data(CHRs.rr, "Overall Response (OR)", filter(endpoint_totals, endpoint == "rr"))

# ─────────────────────────────────────────────────────────────
# STEP 3: Combine and prepare study-level data
# ─────────────────────────────────────────────────────────────

all <- bind_rows(os_dat, pfs_dat, rr_dat) %>%
  mutate(
    point.sig = if_else(pv <= 0.05, "significant", "not significant"),
    point.size.nonsig = if_else(pv > 0.05, 0.5, 0),
    point.size.sig = if_else(pv <= 0.05, 1/pv, 0),
    point.size.IJ = case_when(
      pv <= 0.0001 ~ "p ≤ 0.0001",
      pv <= 0.001  ~ "0.0001 < p ≤ 0.001",
      pv <= 0.01   ~ "0.001 < p ≤ 0.01",
      pv <= 0.05   ~ "0.01 < p ≤ 0.05",
      TRUE         ~ "p > 0.05"
    ),
    TE = exp(TE)
    # TE = case_when(
    #   analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3 ~ 3,
    #   analysis == "Clinical Benefit Rate (OR)" & TE > 10 ~ 10,
    #   TRUE ~ TE
    # )
  )

# ─────────────────────────────────────────────────────────────
# STEP 4: Prepare meta-analysis data
# ─────────────────────────────────────────────────────────────

meta_data <- bind_rows(
  RMA.pvals.os %>% mutate(analysis = "Overall Survival (HR)"),
  RMA.pvals.pfs %>% mutate(analysis = "Progression-free Survival (HR)"),
 # RMA.pvals.rr %>% mutate(analysis = "Clinical Benefit Rate (OR)")
  RMA.pvals.rr %>% mutate(analysis = "Overall Response (OR)")
  
) %>%
  filter(model == "Two-stage", Tumor != "All cancer types") %>%
  transmute(
    TE = exp(effect),
    pv,
    Tumor,
    cutpoint,
    analysis,
    studlab = "Overall",
    seTE = NA,
    point.sig = if_else(pv <= 0.05, "significant", "not significant"),
    point.size.nonsig = if_else(pv > 0.05, 0.5, 0),
    point.size.sig = if_else(pv <= 0.05, 1/pv, 0),
    point.size.IJ = case_when(
      pv <= 0.0001 ~ "p ≤ 0.0001",
      pv <= 0.001  ~ "0.0001 < p ≤ 0.001",
      pv <= 0.01   ~ "0.001 < p ≤ 0.01",
      pv <= 0.05   ~ "0.01 < p ≤ 0.05",
      TRUE         ~ "p > 0.05"
    )
    # TE = case_when(
    #   analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3 ~ 3,
    #   analysis == "Clinical Benefit Rate (OR)" & TE > 10 ~ 10,
    #   TRUE ~ TE
    # )
  )

# ─────────────────────────────────────────────────────────────
# STEP 5: Combine all & finalize labels
# ─────────────────────────────────────────────────────────────

all_all_raw <- bind_rows(all, meta_data) %>%
  mutate(
    facet = if_else(studlab == "Overall", "Overall Effect", "Individual Study"),
    overall_point = facet,
    Tumor = fct_relevel(Tumor, "Melanoma", "Lung", "Bladder", "Ureteral", "Kidney"),
    point.size.IJ = fct_rev(fct_relevel(point.size.IJ,
                                        "p ≤ 0.0001", "0.0001 < p ≤ 0.001",
                                        "0.001 < p ≤ 0.01", "0.01 < p ≤ 0.05", "p > 0.05")),
    studlab = fct_recode(studlab,
                         `Miao, D #1` = "Miao.1",
                         `Miao, D #2` = "Miao.2",
                         `Rizvi, NA` = "Rizvi.15",
                         `Rizvi, H` = "Rizvi.18",
                         `Van Allen` = "Van_Allen")
  )

save(all_all_raw, file = here::here("data", paste0("all_all_raw_", Sys.Date(), ".RData")))
