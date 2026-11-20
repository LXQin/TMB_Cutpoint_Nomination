# Box 1 toy example: REMA vs replicability analysis on hypothetical cohorts

library(meta)
library(metarep)
library(tidyverse)

# Toy summary data ---------------------------------------------------------

toy_a <- tribble(
  ~study , ~n_e , ~mean_e , ~sd_e , ~n_c , ~mean_c , ~sd_c ,
  "D"    ,  102 ,     113 ,    10 ,  110 ,     110 ,    10 ,
  "E"    ,   30 ,     142 ,    26 ,   30 ,     130 ,    30
)

toy_b <- tribble(
  ~study , ~n_e , ~mean_e , ~sd_e , ~n_c , ~mean_c , ~sd_c ,
  "A"    ,  100 ,     190 ,    24 ,  100 ,     130 ,    30 ,
  "B"    ,  102 ,     115 ,    22 ,  110 ,     110 ,    22 ,
  "C"    ,   30 ,     160 ,    26 ,   30 ,     145 ,    30
)

# Analysis -----------------------------------------------------------------

run_toy <- function(dat) {
  # random-effects MA of mean differences (REML tau^2, the meta default)
  m <- metacont(
    n.e = n_e,
    mean.e = mean_e,
    sd.e = sd_e,
    n.c = n_c,
    mean.c = mean_c,
    sd.c = sd_c,
    studlab = study,
    data = dat,
    sm = "MD",
    common = FALSE,
    random = TRUE
  )

  # replicability analysis, one-sided (increased effect)
  metarep(
    x = m,
    t = 0.2, # matches truncT in main analysis and original Box 1 figures
    alternative = "greater",
    report.u.max = TRUE,
    common.effect = FALSE
  )
}

rep_a <- run_toy(toy_a)
rep_b <- run_toy(toy_b)

# one-sided REMA p-value (text reports p = 0.059 for panel B)
pnorm(rep_b$TE.random / rep_b$seTE.random, lower.tail = FALSE)

# Figures ------------------------------------------------------------------

pdf(here::here("Box1A.pdf"), width = 11, height = 3)
forest(rep_a)
dev.off()

pdf(here::here("Box1B.pdf"), width = 11, height = 3.5)
forest(rep_b)
dev.off()
