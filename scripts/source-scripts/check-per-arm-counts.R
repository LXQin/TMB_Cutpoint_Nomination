library(tidyverse)

#load(here::here("data", "study.dat.all_2026-04-10.RData"))

load(here::here("data", "study.dat.all_2026-05-18.RData"))

sample_size_lim <- 20
min_per_arm     <- 5
cutpoints       <- 1:20

arm_counts <- function(dat, endpoint_filter, events_high_expr, events_low_expr) {
  dat %>%
    filter(!is.na(tmb_cont)) %>%
    filter({{ endpoint_filter }}) %>%
    expand_grid(cutpoint = cutpoints) %>%
    mutate(tmb_high = as.integer(tmb_cont >= cutpoint)) %>%
    group_by(study, Tumor, cutpoint) %>%
    summarise(
      n_total      = n(),
      n_high       = sum(tmb_high),
      n_low        = sum(1 - tmb_high),
      events_high  = sum({{ events_high_expr }}),
      events_low   = sum({{ events_low_expr }}),
      .groups = "drop"
    ) %>%
    mutate(
      fails_total   = n_total < sample_size_lim,
      fails_per_arm = n_high < min_per_arm | n_low < min_per_arm,
      eligible      = !fails_total & !fails_per_arm
    )
}

os_counts  <- arm_counts(
  study.dat.all,
  !is.na(time.os) & !is.na(os),
  os[tmb_high == 1],  os[tmb_high == 0]
) %>% mutate(endpoint = "OS")

pfs_counts <- arm_counts(
  study.dat.all,
  !is.na(time.pfs) & !is.na(pfs),
  pfs[tmb_high == 1], pfs[tmb_high == 0]
) %>% mutate(endpoint = "PFS")

orr_counts <- arm_counts(
  study.dat.all,
  !is.na(rr),
  rr[tmb_high == 1],  rr[tmb_high == 0]
) %>% mutate(endpoint = "ORR")

x <- bind_rows(os_counts, pfs_counts, orr_counts)

print(x, n = Inf)
