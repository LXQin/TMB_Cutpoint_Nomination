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

# Original toy code from Iman (for reference) -------------------------------
# Note: metob$pval gives per-study two-sided p-values, not the pooled REMA p

library(metarep)
library(meta)
library(dplyr)



# example 3/3 replicability -------------------------------------------

toy <- data.frame( study = c('C', 'D', 'E'),
                   mean1 = c( 190,115, 160),
                   mean2 = c(130,110,  145),
                   SE1 = c(24,22,26),
                   SE2 = c(30,22, 30 ),
                   n2 = c(100, 110, 30),
                   n1 = c(100, 102, 30))
metob <- metacont(studlab = toy$study, sm='MD',
                  n.e =toy$n1, mean.e = toy$mean1, sd.e = toy$SE1,
                  n.c = toy$n2, mean.c = toy$mean2, sd.c = toy$SE2 ,
                  random = T, common = F)

metarep::metarep(metob,t = 0.2,report.u.max = T,alternative = 'greater') %>% forest(digits=2)
round(digits = 5, metob$pval)



# example 2/2 replicability -------------------------------------------

toy <- data.frame( study = c('A', 'B'),
                   mean1 = c(113, 142),
                   mean2 = c(110,  130),
                   SE1 = c(10,26),
                   SE2 = c(10, 30 ),
                   n2 = c( 110, 30),
                   n1 = c(102, 30) )
metob <- metacont(studlab = toy$study, sm='MD',
                  n.e =toy$n1, mean.e = toy$mean1, sd.e = toy$SE1,
                  n.c = toy$n2, mean.c = toy$mean2, sd.c = toy$SE2 ,
                  random = T, common = F)

(met <- metarep::metarep(metob,t = 0.2,report.u.max = T,alternative = 'greater'))
forest(met,digits=2)
round(digits = 5, metob$pval)
