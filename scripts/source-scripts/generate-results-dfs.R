# generate-results-dfs.R
#
# Sweeps candidate TMB cutpoints (10th–90th percentile of the combined dataset)
# and runs two-stage random-effects meta-analyses + replicability analyses for
# three endpoints:
#   OS  — Overall Survival          (Cox PH; log-hazard ratios)
#   PFS — Progression-Free Survival (Cox PH; log-hazard ratios)
#   ORR — Objective Response Rate   (logistic regression; log-odds ratios)
#
# Output data frames (used by downstream figure/table scripts):
#   CHRs.os / .pfs / .rr              per-study effect estimates at each cutpoint
#   RMA.pvals.os / .pfs / .rr         random-effects meta-analysis summary
#   replica_analysis.os / .pfs / .rr  replicability analysis (r-value, u_max)

library(ggpubr)
library(tidyverse)
library(gtsummary)
library(metarep)

load(here::here("raw-data", "ICB_snv_filtered.RData"))
source(
  file = here::here(
    'scripts',
    'source-scripts',
    'interaction_estimation_simulations_functions_Karissa.R'
  )
)
data_date <- "2026-05-31"

load(here::here("data", paste0("study.dat.all", "_", data_date, ".RData")))

# --- Global parameters --------------------------------------------------------
time_censor_os <- 36 # OS follow-up truncation (months)
time_censor_pfs <- 24 # PFS follow-up truncation (months)
sample.size.lim <- 20 # minimum patients per study to be included in meta-analysis

selected.tumors <- c('Melanoma', 'Lung', 'Kidney', 'Ureteral', 'Bladder') #,  'Other'
# Forest plots at TMB = 10 written here as a diagnostic check
pdf(here::here("outputs", 'forestplots_at_10.pdf'), width = 9, height = 3.5)


# Generate Tables For Paper -----------------------------------------------

# the following lines prodoce tables used in the manuscript
# nums.table <- rbind( tab_TMB10[colnames(tab_TMB10_event)] , tab_TMB10_event)
# nums.table <- replace_dups(nums.table, column = 'study')
# nums.table <- replace_dups(nums.table, column = 'Tumor')

# write_csv(nums.table %>%
#             ungroup()  %>%
#             mutate_all(replace.na) ,
#           here::here('data', 'TMB_numbers.csv'))

# Sample sizes per tumor/study
# study.dat.all.samplesize <- study.dat.all %>%
#   filter(Tumor != 'All cancer types') %>%
#   group_by(study, Tumor) %>%
#   summarise(n=n()) # %>% mutate(n=n/355)
#
# # View(study.dat.all.samplesize %>% filter(n>19))

# Next re-analyze the data via meta-analysis for $c=1,2,\dots,20$
# where is the $90^{th}$ percentile of TMB in the combined data set.

# create empty data to hold results
replica_analysis.os <- RMA.pvals.os <- CHRs.os <- NULL

# generate cutpoint vector
cutpoints <- seq(
  from = round(quantile(study.dat.all$tmb_cont, 0.10)),
  to = round(quantile(study.dat.all$tmb_cont, 0.9)),
  by = 1
)

# add all cancer types results
# Duplicate rows with a combined study label so the loop can treat pan-cancer
# as just another tumor type alongside the individual histologies
study.dat.all <- study.dat.all %>%
  mutate(study = paste(study, Tumor, sep = '_')) %>%
  mutate(Tumor = 'All cancer types') %>%
  rbind(., study.dat.all)

ce <- F # common.effect = FALSE → use random-effects model throughout
# truncation parameter for the replicability analysis
truncT <- 0.2

# the variable "skip.study" is used in many occasions to set rules for discarding groups according to various rules of thumb
selected.tumors <- c('All cancer types', selected.tumors)

# Overall Survival (OS) analysis ------------------

for (j in seq_along(selected.tumors)) {
  for (cutp in cutpoints) {
    # Binarize TMB at the candidate cutpoint: 1 = high (>= cutp), 0 = low
    # tmb10 is kept alongside for reference (standard FDA threshold)
    study.dat.os <- study.dat.all %>%
      filter(Tumor == selected.tumors[j], !is.na(time.os), !is.na(os)) %>%
      mutate(tmb = (tmb_cont >= cutp) * 1, tmb10 = (tmb_cont >= 10) * 1)

    if (nrow(study.dat.os) == 0) {
      next
    }

    studies <- unique(study.dat.os$study)

    HR <- SE <- PV <- NULL

    # * Univariable Analysis --------------
    # extracting summary statistics for each individual study:

    for (site in studies) {
      skip.study <- F

      tt <- subset(study.dat.os, study == site)
      # # New conditions:
      if (nrow(tt) < sample.size.lim) {
        skip.study <- T
      }
      if ((sum(tt$tmb == 0) < 5) | (sum(tt$tmb == 1) < 5)) {
        skip.study <- T
      }
      # if (sum( (tt$os[tt$tmb10==1]) )<5) skip.study <- T
      # if (sum( (tt$os[tt$tmb10==0]) )<5) skip.study <- T
      # old condition:
      # if (sum(tt$os)<5) skip.study <- T

      if (skip.study) {
        HR <- c(NA, HR)
        SE <- c(NA, SE)
        PV <- c(NA, PV)
      } else {
        surv.fit <- coxph(Surv(time.os, os) ~ tmb, data = tt)
        # SE (column 3 of coefficients) > 10 flags a degenerate/non-convergent fit
        # (e.g. complete separation or near-zero events in one arm); discard these
        if (!is.na(((summary(surv.fit))$coefficients)[, 3])) {
          tmp <- (((summary(surv.fit))$coefficients)[, 3] > 10)
        } else {
          tmp <- T
        }
        if (tmp) {
          HR <- c(NA, HR)
          SE <- c(NA, SE)
          PV <- c(NA, PV)
        } else {
          x <- summary(surv.fit)
          # 'coef' is the log-HR; exponentiate for the HR on the natural scale
          HR <- c(x$coefficients[, 'coef'], HR)
          SE <- c(((summary(surv.fit))$coefficients)[, 3], SE)
          PV <- c(((summary(surv.fit))$coefficients)[, 5], PV)
        }
      }
    }

    # Summary statistics:
    CHRs.os <- rbind(
      data.frame(
        TE = HR,
        seTE = SE,
        pv = PV,
        studlab = rev(studies),
        Tumor = selected.tumors[j],
        cutpoint = cutp
      ),
      CHRs.os
    )

    # * Meta Analysis ----------------------------------
    # Next we perform meta + replicability analyses,
    # for that we need at least 3 studies with valid HR and SE

    if (sum(!is.na(HR)) < 2) {
      next
    }

    rem.studies <- (is.na(HR) | is.na(SE))

    # performing meta-analysis using the summary statistics:
    meta <- metagen(
      TE = HR[!rem.studies],
      seTE = SE[!rem.studies],
      studlab = rev(studies)[!rem.studies],
      fixed = FALSE,
      random = TRUE,
      control = list(maxiter = 10000, stepadj = 0.5)
    )

    # ME cox PH model based on IPD. This might be removed from the paper.

    RMA.C.results <- data.frame(
      pv = meta$pval.random,
      effect = meta$TE.common,
      Tumor = selected.tumors[j],
      cutpoint = cutp,
      number.studies = meta$k,
      AIC = NA,
      c.index = NA,
      model = 'Two-stage'
    )

    # * Replicability Analysis ----------------------------------

    # replicability analysis next, left-sided alternative only.
    # 'less': high-TMB patients have lower hazard (i.e. better OS) → log-HR < 0
    RMA.pvals.os <- rbind(RMA.C.results, RMA.pvals.os)

    if (sum(!is.na(HR)) < 2) {
      next
    }
    meta.rep.L <- tryCatch(
      metarep(
        x = meta,
        t = truncT,
        common.effect = ce,
        report.u.max = T,
        alternative = 'less'
      ),
      error = function(e) NULL
    )
    if (is.null(meta.rep.L)) {
      uml <- NA
      rvl <- NA
    } else {
      uml <- metarep::find_umax(
        x = meta,
        alternative = 'less',
        t = truncT,
        common.effect = ce
      )$u_max
      rvl <- meta.rep.L$r.value
      # Write diagnostic forest plot at TMB = 10 (skip pan-cancer, j==1)
      if ((cutp == 10) & (j > 1)) {
        par(mar = c(0, 0, 0, 0))
        plot(
          x = 0:6,
          y = 0:6,
          ann = F,
          bty = "n",
          type = "n",
          xaxt = "n",
          yaxt = "n"
        )
        text(x = 3, y = 3, paste0('OS: ', selected.tumors[j]))
        forest(meta.rep.L)
      }
    }

    replica_analysis.os <- rbind(
      data.frame(
        Tumor = selected.tumors[j],
        cutpoint = cutp,
        u_max_L = uml,
        r_value_L = rvl,
        number.studies = meta$k
      ),
      replica_analysis.os
    )
  }

  no_valid_studies_os <- CHRs.os %>%
    filter(Tumor == selected.tumors[j]) %>%
    group_by(studlab) %>%
    summarise(any_valid = any(!is.na(TE)), .groups = "drop") %>%
    filter(!any_valid) %>%
    pull(studlab)
  if (length(no_valid_studies_os) > 0) {
    message(
      "OS [",
      selected.tumors[j],
      "]: No eligible cutpoints for: ",
      paste(no_valid_studies_os, collapse = ", "),
      " — excluded by inclusion criteria (n < 20 total or < 5 per arm) at every cutpoint."
    )
  }
}


# Progression Free Survival (PFS) ---------------------------------------------

# study.dat.all <- study.dat.all %>%
#  # filter(!(study %in% c("Liu_Melanoma", "Liu_Melanoma_All cancer types"))) %>%
#   filter(study != "Samstein") %>%
#   filter(study != "Samstein_Melanoma")

replica_analysis.pfs <- RMA.pvals.pfs <- CHRs.pfs <- NULL
# selected.tumors = "Melanoma"

for (j in seq_along(selected.tumors)) {
  for (cutp in cutpoints) {
    study.dat.pfs <- study.dat.all %>%
      filter(Tumor == selected.tumors[j], !is.na(time.pfs), !is.na(pfs)) %>%
      mutate(tmb = (tmb_cont >= cutp) * 1, tmb10 = (tmb_cont >= 10) * 1)

    if (nrow(study.dat.pfs) == 0) {
      next
    }

    # * Univariable Analysis --------------
    # extracting summary statistics for each individual study:

    studies <- unique(study.dat.pfs$study)
    HR <- SE <- SE_raw <- PV <- NULL
    for (site in studies) {
      skip.study <- F
      tt <- subset(study.dat.pfs, study == site)
      # New conditions:
      if (nrow(tt) < sample.size.lim) {
        skip.study <- T
      }
      if ((sum(tt$tmb == 0) < 5) | (sum(tt$tmb == 1) < 5)) {
        skip.study <- T
      }
      # if (sum( (tt$pfs[tt$tmb10==1]) )<5) skip.study <- T
      # if (sum( (tt$pfs[tt$tmb10==0]) )<5) skip.study <- T
      # old condition:
      # if (sum(tt$pfs)<5) skip.study <- T
      # if (sum(1-tt$pfs)<5) skip.study <- T

      if (skip.study) {
        HR <- c(NA, HR)
        SE <- c(NA, SE)
        SE_raw <- c(NA, SE_raw)
        PV <- c(NA, PV)
      } else {
        surv.fit <- coxph(Surv(time.pfs, pfs) ~ tmb, data = tt)
        # Discard degenerate fits (SE > 10); see OS section for rationale
        raw_se <- ((summary(surv.fit))$coefficients)[, 3]
        if (!is.na(raw_se)) {
          tmp <- (raw_se > 10)
        } else {
          tmp <- T
        }
        if (tmp) {
          HR <- c(NA, HR)
          SE <- c(NA, SE)
          SE_raw <- c(raw_se, SE_raw)
          PV <- c(NA, PV)
        } else {
          x <- summary(surv.fit)
          HR <- HR <- c(x$coefficients[, 'coef'], HR)
          SE <- c(raw_se, SE)
          SE_raw <- c(raw_se, SE_raw)
          PV <- c(((summary(surv.fit))$coefficients)[, 5], PV)
        }
      }
    }

    CHRs.pfs <- rbind(
      data.frame(
        TE = HR,
        seTE = SE,
        seTE_raw = SE_raw,
        pv = PV,
        studlab = rev(studies),
        Tumor = selected.tumors[j],
        cutpoint = cutp
      ),
      CHRs.pfs
    )

    # * Meta Analysis ----------------------------------
    if (sum(!is.na(HR)) < 2) {
      next
    }
    rem.studies <- (is.na(HR) | is.na(SE))
    meta <- metagen(
      TE = HR[!rem.studies],
      seTE = SE[!rem.studies],
      studlab = rev(studies)[!rem.studies],
      fixed = FALSE,
      random = TRUE,
      control = list(maxiter = 10000, stepadj = 0.5)
    )

    # * Replicability Analysis ----------------------------------
    # 'less': high-TMB → lower hazard (better PFS) → log-HR < 0

    RMA.C.results <- data.frame(
      pv = meta$pval.random,
      effect = meta$TE.common,
      Tumor = selected.tumors[j],
      cutpoint = cutp,
      number.studies = meta$k,
      AIC = NA,
      c.index = NA,
      model = 'Two-stage'
    )

    RMA.pvals.pfs <- rbind(RMA.C.results, RMA.pvals.pfs)

    if (sum(!is.na(HR)) < 2) {
      next
    }

    meta.rep.L <- tryCatch(
      metarep(
        x = meta,
        t = truncT,
        common.effect = ce,
        report.u.max = T,
        alternative = 'less'
      ),
      error = function(e) NULL
    )
    if (is.null(meta.rep.L)) {
      uml <- NA
      rvl <- NA
    } else {
      uml <- metarep::find_umax(
        x = meta,
        alternative = 'less',
        t = truncT,
        common.effect = ce
      )$u_max
      rvl <- meta.rep.L$r.value
      if ((cutp == 10) & (j > 1)) {
        par(mar = c(0, 0, 0, 0))
        plot(
          x = 0:6,
          y = 0:6,
          ann = F,
          bty = "n",
          type = "n",
          xaxt = "n",
          yaxt = "n"
        )
        text(x = 3, y = 3, paste0('PFS: ', selected.tumors[j]))
        forest(meta.rep.L)
      }
    }
    replica_analysis.pfs <- rbind(
      data.frame(
        Tumor = selected.tumors[j],
        cutpoint = cutp,
        u_max_L = uml,
        r_value_L = rvl,
        number.studies = meta$k
      ),
      replica_analysis.pfs
    )
  }

  no_valid_studies_pfs <- CHRs.pfs %>%
    filter(Tumor == selected.tumors[j]) %>%
    group_by(studlab) %>%
    summarise(any_valid = any(!is.na(TE)), .groups = "drop") %>%
    filter(!any_valid) %>%
    pull(studlab)
  if (length(no_valid_studies_pfs) > 0) {
    message(
      "PFS [",
      selected.tumors[j],
      "]: No eligible cutpoints for: ",
      paste(no_valid_studies_pfs, collapse = ", "),
      " — excluded by inclusion criteria (n < 20 total or < 5 per arm) at every cutpoint."
    )
  }
}


# Response Rate ---------------------------------------------------------------
# Uses logistic regression (binomial GLM) instead of Cox PH.
# Effect size collected is the log-OR for the TMB binary predictor.
# event.e/n.e = responders/total in TMB-high arm; event.c/n.c = TMB-low arm.
# These counts are passed to metabin for the meta-analysis step.

### Response to ICB (RR), same like before so no comments added
replica_analysis.rr <- RMA.pvals.rr <- CHRs.rr <- NULL

for (j in seq_along(selected.tumors)) {
  for (cutp in cutpoints) {
    study.dat.rr <- study.dat.all %>%
      filter(Tumor == selected.tumors[j], !is.na(rr)) %>%
      mutate(tmb = (tmb_cont >= cutp) * 1, tmb10 = (tmb_cont >= 10) * 1)

    if (nrow(study.dat.rr) == 0) {
      next
    }

    studies <- unique(study.dat.rr$study)
    OR <- SE <- PV <- event.e <- event.c <- n.e <- n.c <- NULL
    for (site in studies) {
      skip.study <- F
      tt <- subset(study.dat.rr, study == site)
      # New conditions:
      if (nrow(tt) < sample.size.lim) {
        skip.study <- T
      }
      if ((sum(tt$tmb == 0) < 5) | (sum(tt$tmb == 1) < 5)) {
        skip.study <- T
      }
      # if (sum( (tt$rr[tt$tmb==1]) )<5) skip.study <- T
      # if (sum( (tt$rr[tt$tmb==0]) )<5) skip.study <- T
      # old condition:
      # if (sum(tt$rr)<5) skip.study <- T
      # if (sum(1-tt$rr)<5) skip.study <- T

      if (skip.study) {
        OR <- c(NA, OR)
        SE <- c(NA, SE)
        PV <- c(NA, PV)
        event.e <- c(NA, event.e)
        event.c <- c(NA, event.c)
        n.e <- c(NA, n.e)
        n.c <- c(NA, n.c)
      } else {
        logistic.fit <- glm(tt$rr ~ tt$tmb, family = binomial(link = "logit"))
        tmp2 <- ((summary(logistic.fit))$coefficients)
        # If TMB predictor is dropped (e.g. no variation in outcome), pad with a
        # sentinel row so column indexing below remains consistent
        if (nrow(tmp2) < 2) {
          tmp2 <- rbind(tmp2, c(NA, 10^6, NA, NA))
        }

        # Discard degenerate fits (SE > 10); see OS section for rationale
        if (!any(is.na(tmp2[2, 1:2]))) {
          tmp <- (tmp2[2, 2] > 10)
        } else {
          tmp <- T
        }
        if (tmp) {
          OR <- c(NA, OR)
          SE <- c(NA, SE)
          PV <- c(NA, PV)
          event.e <- c(NA, event.e)
          event.c <- c(NA, event.c)
          n.e <- c(NA, n.e)
          n.c <- c(NA, n.c)
        } else {
          OR <- c(tmp2[2, 1], OR)
          SE <- c(tmp2[2, 2], SE)
          PV <- c(tmp2[2, 4], PV)
          event.e <- c(sum(tt$rr[tt$tmb == 1]), event.e)
          event.c <- c(sum(tt$rr[tt$tmb == 0]), event.c)
          n.e <- c(sum(tt$tmb), n.e)
          n.c <- c(sum(1 - tt$tmb), n.c)
        }
      }
    }

    CHRs.rr <- rbind(
      data.frame(
        TE = OR,
        seTE = SE,
        pv = PV,
        studlab = rev(studies),
        Tumor = selected.tumors[j],
        cutpoint = cutp
      ),
      CHRs.rr
    )

    if (sum(!is.na(OR)) < 2) {
      next
    }
    rem.studies <- (is.na(OR) | is.na(SE))

    # metabin uses event counts directly (more appropriate for binary outcomes
    # than the generic metagen approach used for OS/PFS)
    meta <- tryCatch(
      metabin(
        event.e = event.e[!rem.studies],
        n.e = n.e[!rem.studies],
        event.c = event.c[!rem.studies],
        n.c = n.c[!rem.studies],
        studlab = rev(studies)[!rem.studies],
        sm = 'OR',
        random = T,
        common = F,
        control = list(maxiter = 10000, stepadj = 0.5)
      ),
      error = function(e) NULL
    )
    if (is.null(meta)) {
      RMA.C.results <- data.frame(
        pv = NA,
        effect = NA,
        Tumor = selected.tumors[j],
        cutpoint = cutp,
        number.studies = length(OR),
        AIC = NA,
        c.index = NA,
        model = 'Two-stage'
      )
    } else {
      RMA.C.results <- data.frame(
        pv = meta$pval.random,
        effect = meta$TE.common,
        Tumor = selected.tumors[j],
        cutpoint = cutp,
        number.studies = meta$k,
        AIC = NA,
        c.index = NA,
        model = 'Two-stage'
      )
    }
    ####### Mixed-effects logistic regression here if needed
    # print(paste("tumor", j))
    # print(paste("cutpoint", cutp))
    # RMA.C.results <- rbind(data.frame(pv = meta$pval.random, effect = meta$zval.random,
    #                           Tumor = selected.tumors[j], cutpoint = cutp,
    #                           number.studies = meta$k, AIC = NA, c.index = NA,
    #                           model = 'Two-stage'),
    #
    #          data.frame(pv = coxme.mod$p, effect = coxme.mod$beta,
    #                           Tumor = selected.tumors[j], cutpoint = cutp,
    #                           number.studies = length(unique(study.dat.os$study)), AIC = coxme.AIC,
    #                     c.index = coxme.c.index,
    #                           model = 'One-stage' )
    #          )

    RMA.pvals.rr <- rbind(RMA.C.results, RMA.pvals.rr)

    if (sum(!is.na(OR)) < 2) {
      next
    }

    # In ORR, we are interested in testing whether high-TMB increases response;
    # 'greater' alternative: high-TMB → higher odds of response (opposite direction vs OS/PFS)
    meta.rep.L <- tryCatch(
      metarep(
        x = meta,
        t = truncT,
        common.effect = ce,
        report.u.max = T,
        alternative = 'greater'
      ),
      error = function(e) NULL
    )
    if (is.null(meta.rep.L)) {
      uml <- NA
      rvl <- NA
    } else {
      uml <- metarep::find_umax(
        x = meta,
        alternative = 'greater',
        t = truncT,
        common.effect = ce
      )$u_max
      rvl <- meta.rep.L$r.value
      if ((cutp == 10) & (j > 1)) {
        par(mar = c(0, 0, 0, 0))
        plot(
          x = 0:6,
          y = 0:6,
          ann = F,
          bty = "n",
          type = "n",
          xaxt = "n",
          yaxt = "n"
        )
        text(x = 3, y = 3, paste0('ORR: ', selected.tumors[j]))
        forest(meta.rep.L)
      }
    }
    replica_analysis.rr <- rbind(
      data.frame(
        Tumor = selected.tumors[j],
        cutpoint = cutp,
        u_max_L = uml,
        r_value_L = rvl,
        number.studies = ifelse(is.null(meta), NA, meta$k)
      ),
      replica_analysis.rr
    )
  }

  no_valid_studies_rr <- CHRs.rr %>%
    filter(Tumor == selected.tumors[j]) %>%
    group_by(studlab) %>%
    summarise(any_valid = any(!is.na(TE)), .groups = "drop") %>%
    filter(!any_valid) %>%
    pull(studlab)
  if (length(no_valid_studies_rr) > 0) {
    message(
      "ORR [",
      selected.tumors[j],
      "]: No eligible cutpoints for: ",
      paste(no_valid_studies_rr, collapse = ", "),
      " — excluded by inclusion criteria (n < 20 total or < 5 per arm) at every cutpoint."
    )
  }
}

dev.off()

# Save all result dataframes ---------------------------------------------------
save(
  CHRs.os,
  RMA.pvals.os,
  replica_analysis.os,
  CHRs.pfs,
  RMA.pvals.pfs,
  replica_analysis.pfs,
  CHRs.rr,
  RMA.pvals.rr,
  replica_analysis.rr,
  file = here::here("data", paste0("results_dfs_", Sys.Date(), ".RData"))
)
