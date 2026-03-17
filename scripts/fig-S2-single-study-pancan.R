library(tidyverse)
library(patchwork)
library(scales)


#source(here::here("scripts", "clean-data-for-figs_2025.R"))

#load(here::here("data", "studies_ordered_by_n.RData"))

selected.tumors <- c("Melanoma", "Lung", "Kidney", "Ureteral", "Bladder") #

study.dat.all <- study.dat.all %>%
  filter(Tumor %in% selected.tumors)

studies <- unique(study.dat.all$study)

# generate cutpoint vector
cutpoints <- seq(
  from = round(quantile(study.dat.all$tmb_cont, 0.10)),
  to = round(quantile(study.dat.all$tmb_cont, 0.9)), by = 1
)


# OS ---------------------------------------------------------------------


pancan_single_os <- NULL

for (site in studies) {

  skip.study <- F

  for (cutp in cutpoints) {

    HR <- SE <- PV <- n_tumors <- author <- NULL

    study.dat.os <- study.dat.all %>%
      filter(Tumor %in% selected.tumors, !is.na(time.os), !is.na(os)) %>%
      mutate(tmb = (tmb_cont >= cutp) * 1, tmb10 = (tmb_cont >= 10) * 1)

    tt <- subset(study.dat.os, study == site)

    tt <- tt %>% group_by(Tumor) %>%
      mutate(n = n())

    tt <- tt %>%
      filter(n >= 20)

    # New conditions:
    if (nrow(tt) < sample.size.lim) skip.study <- T

    if (skip.study) {
      HR <- c(NA, HR)
      SE <- c(NA, SE)
      PV <- c(NA, PV)
      n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
      author <- c(site, author)

    } else {
      surv.fit <- coxph(Surv(time.os, os) ~ tmb, data = tt)

      if (!is.na(((summary(surv.fit))$coefficients)[, 3])) {
        tmp <- (((summary(surv.fit))$coefficients)[, 3] > 10)
      } else {
        tmp <- T
      }

      if (tmp) {
        HR <- c(NA, HR)
        SE <- c(NA, SE)
        PV <- c(NA, PV)
        n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
        author <- c(site, author)

      } else {

        x <- summary(surv.fit)
        HR <- HR <- c(x$coefficients[, "coef"], HR)
        SE <- c(((summary(surv.fit))$coefficients)[, 3], SE)
        PV <- c(((summary(surv.fit))$coefficients)[, 5], PV)
        n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
        author <- c(site, author)

      }
    }


    pancan_single_os <- rbind(data.frame(
    TE = HR,
    seTE = SE,
    pv = PV,
    studlab = author,
    n_tumors = n_tumors,
    cutpoint = cutp
  ), pancan_single_os)
  }
}



# PFS ---------------------------------------------------------------------


pancan_single_pfs <- NULL


for (site in studies) {

  skip.study <- F

  for (cutp in cutpoints) {

    HR <- SE <- PV <- n_tumors <- author <- NULL

    study.dat.pfs <- study.dat.all %>%
      filter(Tumor %in% selected.tumors, !is.na(time.pfs), !is.na(pfs)) %>%
      mutate(tmb = (tmb_cont >= cutp) * 1, tmb10 = (tmb_cont >= 10) * 1)

    tt <- subset(study.dat.pfs, study == site)

    tt <- tt %>% group_by(Tumor) %>%
      mutate(n = n())

    tt <- tt %>%
      filter(n >= 20)

    # New conditions:
    if (nrow(tt) < sample.size.lim) skip.study <- T

    if (skip.study) {
      HR <- c(NA, HR)
      SE <- c(NA, SE)
      PV <- c(NA, PV)
      n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
      author <- c(site, author)

    } else {
      surv.fit <- coxph(Surv(time.pfs, pfs) ~ tmb, data = tt)

      if (!is.na(((summary(surv.fit))$coefficients)[, 3])) {
        tmp <- (((summary(surv.fit))$coefficients)[, 3] > 10)
      } else {
        tmp <- T
      }

      if (tmp) {
        HR <- c(NA, HR)
        SE <- c(NA, SE)
        PV <- c(NA, PV)
        n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
        author <- c(site, author)

      } else {

        x <- summary(surv.fit)
        HR <- HR <- c(x$coefficients[, "coef"], HR)
        SE <- c(((summary(surv.fit))$coefficients)[, 3], SE)
        PV <- c(((summary(surv.fit))$coefficients)[, 5], PV)
        n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
        author <- c(site, author)

      }
    }


    pancan_single_pfs <- rbind(data.frame(
      TE = HR,
      seTE = SE,
      pv = PV,
      studlab = author,
      n_tumors = n_tumors,
      cutpoint = cutp
    ), pancan_single_pfs)
  }
}


# CBR ---------------------------------------------------------------------


pancan_single_rr <- NULL

for (site in studies) {

  skip.study <- F

  for (cutp in cutpoints) {

    HR <- SE <- PV <- n_tumors <- author <- NULL

    study.dat.rr <- study.dat.all %>%
      filter(Tumor %in% selected.tumors, !is.na(rr)) %>%
      mutate(tmb = (tmb_cont >= cutp) * 1, tmb10 = (tmb_cont >= 10) * 1)

    tt <- subset(study.dat.rr, study == site)

    tt <- tt %>% group_by(Tumor) %>%
      mutate(n = n())

    # pr <- tt %>% filter(n < 20) %>% pull(Tumor) %>% unique()
    # print(paste0(cutp, " : ", pr))
    #
    # pr2 <- tt %>% filter(n >=  20) %>% pull(Tumor) %>% unique()
    # print(paste0("included ", cutp, " : ", pr2))

    tt <- tt %>%
      filter(n >= 20)

    # New conditions:
    if (nrow(tt) < sample.size.lim) skip.study <- T

    if (skip.study) {
      HR <- c(NA, HR)
      SE <- c(NA, SE)
      PV <- c(NA, PV)
      n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
      author <- c(site, author)

    } else {
   #   surv.fit <- coxph(Surv(time.pfs, pfs) ~ tmb, data = tt)

      logistic.fit <- glm( tt$rr ~ tt$tmb , family=binomial( link="logit" )  )
      tmp2 <- ((summary(logistic.fit))$coefficients)
      if (nrow(tmp2) < 2 ) tmp2 <- rbind(tmp2,c(NA, 10^6, NA, NA))


      if( !any(is.na(tmp2[2,1:2])) ){
        tmp <- (tmp2[2,2] > 10)
      }else{
        tmp <- T
      }

      if (tmp) {
        HR <- c(NA, HR)
        SE <- c(NA, SE)
        PV <- c(NA, PV)
        n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
        author <- c(site, author)

      } else {

        x <- summary(surv.fit)
        HR <- c(tmp2[2,1], HR)
        SE <- c(tmp2[2,2], SE)
        PV <- c(tmp2[2,4] , PV)

        n_tumors <- c(length(unique(tt$Tumor)), n_tumors)
        author <- c(site, author)

      }
    }


    pancan_single_rr <- rbind(data.frame(
      TE = HR,
      seTE = SE,
      pv = PV,
      studlab = author,
      n_tumors = n_tumors,
      cutpoint = cutp
    ), pancan_single_rr)
  }
}


# * OS ---
os_dat <- pancan_single_os %>%
  mutate(analysis = "Overall Survival (HR)")

table(os_dat$studlab)

# * PFS ---
pfs_dat <- pancan_single_pfs %>%
  mutate(analysis = "Progression-free Survival (HR)")

table(pfs_dat$studlab)

# * RR ---
rr_dat <- pancan_single_rr %>%
  mutate(analysis = "Clinical Benefit Rate (OR)")

table(rr_dat$studlab)


# Bind All ----------------------------------------------------------------


all <- os_dat %>%
  bind_rows(pfs_dat) %>%
  bind_rows(rr_dat)

# Create plotting variables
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
  mutate(TE = exp(TE))
# %>%
#
#   #  large HR truncated
#   mutate(TE = case_when(
#     (analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3) ~ 3,
#     (analysis %in% c("Clinical Benefit Rate (OR)") & TE > 10) ~ 10,
#
#     TRUE ~ TE))

# * Relevel -----------------------------------------------------------------




all <- all %>%
  mutate(studlab = fct_recode(
    studlab,
    `Miao, D #1` = "Miao.1",
    `Miao, D #2` = "Miao.2",
    `Rizvi, NA` = "Rizvi.15",
    `Rizvi, H` = "Rizvi.18",
    `Van Allen` = "Van_Allen"
  ))


l = length(studies_ordered_by_n)
default_colors <- c(hue_pal()(l))

all <- all %>%
  filter(studlab != "Roh")

all_study_levels <- levels(as.factor(all$studlab))
in_studies <- which(studies_ordered_by_n %in% all$studlab)
which(!(studies_ordered_by_n %in% all$studlab))
studies_sub <- studies_ordered_by_n[in_studies]
#
#studies_sub <- c(studies_sub, as.factor("Overall"))

all$studlab<- factor(all$studlab, levels = studies_sub)

default_colors <- default_colors[in_studies]
default_colors <- c(default_colors, "black")



all$point.size.IJ <- fct_relevel(all$point.size.IJ,
                                 "p ≤ 0.0001",
                                 "0.0001 < p ≤ 0.001",
                                 "0.001 < p ≤ 0.01",
                                 "0.01 < p ≤ 0.05",
                                 "p > 0.05")

all$point.size.IJ <- fct_rev(all$point.size.IJ)




all$analysis <- fct_relevel(all$analysis,
                            "Overall Survival (HR)",
                            "Progression-free Survival (HR)",
                            "Clinical Benefit Rate (OR)")

# Plot --------------------------------------------------------------------

formatter <- function(...){
  function(x) format(round(x, 1), ...)
}



p <- all %>%

  ggplot(.) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.5) +
  geom_line(aes(x = cutpoint,
                y = log2(TE),
                group=studlab,
                color=studlab)) +


  # point ---
  geom_point(data = all,
             aes(x = cutpoint,
                 fill = studlab,
                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black") +
  guides(alpha = "none") +

  # point ---
  geom_point(data = filter(all, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),
                 color = studlab,
                 shape = point.sig),
             fill = "white",
             # alpha = point.sig,
             #  size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +


  facet_wrap( ~ analysis, drop = FALSE, scales = "free") +

  scale_x_continuous(breaks = 0:35) +
 # scale_y_continuous(labels = formatter(nsmall = 1)) +

  scale_color_manual(values = default_colors,
                     na.translate=FALSE,
                     drop = FALSE
  ) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(21, 21), guide = "none") +

 # theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 16)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
 # ylim(c(-2, 5))  +
  theme(strip.text.y = element_blank(),
        panel.grid.minor = element_blank()) +
  ylab(expression("Log"[2]*" Estimate"))

p


# Save --------------------------------------------------------------------
p2 <- p +
  geom_vline(xintercept = 10, size = .4)


ggsave(plot = p2,
       filename = here::here("outputs", folder, "suppl-fig-single-pancan_log_2025-06-08.png"),
       height = 7, width = 19)


# ggsave(plot = p2,
#        filename = here::here("outputs", folder, "suppl-fig-single-pancan_v2.png"),
#        height = 7, width = 19)

# p3 <- p +
#   geom_vline(xintercept = 10, size = .4, linetype = "dashed")
#
# ggsave(plot = p3,
#        filename = here::here("outputs", folder, "fig-3-rema_lineat10_v2.png"),
#        height = 5, width = 14)


# p2 <- p +
#   theme(panel.grid = element_blank(),
#         axis.text.x = element_text(angle=90, size = 10))
#
# ggsave(plot = p2,
#        filename = here::here("outputs", folder, "fig-3-rema_no-grid.png"),
#        height = 5, width = 14)
#
#

all %>% group_by(analysis) %>%
  summarise(m = max(log2(TE), na.rm = TRUE))
all %>% group_by(analysis) %>%
  summarise(m = min(log2(TE), na.rm = TRUE))

# Plot Patchwork ----------------------------------------------------------
library(ggplot2)
library(dplyr)
library(patchwork)

# Define y-axis limits for each analysis
ylims <- list(
  analysis1 = c(-3, 3),
  analysis2 = c(-3, 3),
  analysis3 = c(-2, 5)
)

# Create separate plots for each analysis with custom y-axis limits
plot_list_raw <- all %>%
  mutate(analysis2 = analysis) %>%
  nest(.by = analysis2)  # Split the data by 'analysis'

plot_list <- map(plot_list_raw$data, function(data) {
    analysis_name <- unique(data$analysis) # Get the analysis name

    not_sig <- filter(data, point.sig == "not significant")

    data$point.size.IJ <- fct_rev(fct_relevel(data$point.size.IJ,
                                      "p ≤ 0.0001",
                                      "0.0001 < p ≤ 0.001",
                                      "0.001 < p ≤ 0.01",
                                      "0.01 < p ≤ 0.05",
                                      "p > 0.05"))

    not_sig$point.size.IJ <- fct_rev(fct_relevel(not_sig$point.size.IJ,
                                      "p ≤ 0.0001",
                                      "0.0001 < p ≤ 0.001",
                                      "0.001 < p ≤ 0.01",
                                      "0.01 < p ≤ 0.05",
                                      "p > 0.05"))

    ylim_values <- ylims[[analysis_name]] # Get ylims for this analysis

    p <- ggplot(data) +
      geom_hline(yintercept = 0, color = 'black', alpha = 0.5) +
      geom_line(aes(x = cutpoint, y = log2(TE), group = studlab, color = studlab))
      # geom_point(data = not_sig,
      #            aes(x = cutpoint, y = log2(TE), color = studlab, shape = point.sig),
      #            show.legend = FALSE, size = 1)


    if(analysis_name == "Overall Survival (HR)") {
      p <- p +
        geom_point(aes(x = cutpoint, fill = studlab, y = log2(TE), shape = point.sig,
                         alpha = point.sig, size = point.size.IJ),
                   color = "black"
                    ) +
        geom_point(data = not_sig,
                                  aes(x = cutpoint,
                                      y = log2(TE),
                                      color = studlab,
                                      shape = point.sig),
                                  fill = "white",
                                  show.legend = FALSE,
                                  size = 1)
    } else {
      p <- p +
        geom_point(aes(x = cutpoint, fill = studlab, y = log2(TE), shape = point.sig,
                       alpha = point.sig, size = point.size.IJ), color = "black",
                   show.legend = FALSE) +
        geom_point(data = not_sig,
                   aes(x = cutpoint,
                       y = log2(TE),
                       color = studlab,
                       shape = point.sig),
                   fill = "white",
                   show.legend = FALSE,
                   size = 1)
    }
      p +
        guides(alpha = "none") +
        scale_x_continuous(breaks = 0:35) +
        scale_color_manual(values = default_colors, na.translate = FALSE, drop = FALSE) +
        xlab('TMB cutoff') +
        ylab(NULL) +
        scale_fill_discrete(guide = "none",
                            na.translate = FALSE, drop = FALSE) +
        scale_size_discrete(na.translate = FALSE,
                            drop = FALSE, range = c(1, 3)) +
        scale_alpha_manual(values = c(.4, .8), drop = FALSE) +
        scale_shape_manual(values = c(21, 21), guide = "none", drop = FALSE) +
        theme_bw(base_size = 16) +
        labs(color = "Study", shape = "", linetype = "", size = "p-values", alpha = "") +
        theme(strip.text.y = element_blank(), panel.grid.minor = element_blank()) +
        coord_cartesian(ylim = ylim_values) + # Set custom ylims
        geom_vline(xintercept = 10, size = .4)
  })

# Combine plots with patchwork
combined_plot <- (
  (plot_list[[1]] + ggtitle("Overall Survival (HR)")) +
    ylab(expression("Log"[2]*" Estimate")) +
  (plot_list[[2]] + ggtitle("Progression-free Survival (HR)")) +
  (plot_list[[3]] + ggtitle("Clinical Benefit Rate (OR)"))) +
  plot_layout(nrow = 1, guides = "collect")

# Print the combined plot
print(combined_plot)

ggsave(plot = combined_plot,
       filename = here::here("outputs", folder, "fig-S2_single-study-pancan_2025-06-08.png"),
       height = 8, width = 20)



