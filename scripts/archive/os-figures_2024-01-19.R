library(tidyverse)
library(patchwork)

#source(here::here("scripts", "generate-results-dfs.R"))

# OS ----------------------------------------------------------------------


# * Prep Data  ---------------------------------------------------

# Meta-analysis HRs
meta_hrs_os <- RMA.pvals.os %>%
  # filter(Tumor != 'All cancer types' ) %>%
  filter(model=='Two-stage') %>%
  dplyr::select(
    TE = effect,
    pv = pv,
    Tumor = Tumor,
    cutpoint = cutpoint
  ) %>%
  mutate( studlab = "Overall",
          seTE = NA) %>%
  mutate(point.sig = case_when(
    pv < 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant")) %>%
  mutate(point.sig = case_when(
    pv < 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant")) %>%
  mutate(point.size.nonsig =
           case_when(
             pv >= 0.05 ~ .5,
             TRUE ~ 0)) %>%
  mutate(point.size.sig =
           case_when(
             pv < 0.05 ~ 1/pv,
             pv >= 0.05 ~ 0)) %>%
  mutate(point.size.IJ =
           case_when(
             pv < 0.05 ~ pv,
             pv >= 0.05 ~ 1) ) %>%
  mutate(point.size.IJ =  abs(round( log(point.size.IJ,base=10),digits = 0 ) ) ) %>%
  mutate(point.size.IJ =
           case_when(
             (pv < 0.05)&(pv >0.01) ~ -log(pv,base=10),
             pv >= 0.05 ~ point.size.IJ,
             pv <= 0.01 ~ point.size.IJ ) ) %>%


  # create HRs
  mutate(TE = exp(TE)) %>%
  #  large HR truncated
  mutate(TE = case_when(TE > 3 ~ 3,
                        TRUE ~ TE)) %>%
  mutate(effect_pos_neg = case_when(
    TE <= 1 ~ "HR ≤ 1",
    TE > 1 ~ "HR > 1"
  ))



uni_hrs_os <- CHRs.os %>%
  mutate(point.sig = case_when(
    pv< 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant"))%>%
  mutate(point.size.nonsig =
           case_when(
             pv >= 0.05 ~ .5,
             TRUE ~ 0)) %>%
  mutate(point.size.sig =
           case_when(
             pv < 0.05 ~ 1/pv,
             pv >= 0.05 ~ 0)) %>%

  # mutate(point.size.IJ =
  #          case_when(
  #            pv < 0.05 ~ pv,
  #            pv >= 0.05 ~ 1) ) %>%
  # mutate(point.size.IJ =  abs(round( log(point.size.IJ,base=10),digits = 0 ) ) ) %>%
  # mutate(point.size.IJ =
  #          case_when(
  #            (pv < 0.05)&(pv >0.01) ~ -log(pv,base=10),
  #            pv >= 0.05 ~ point.size.IJ,
  #            pv <= 0.01 ~ point.size.IJ ) ) %>%

  mutate(point.size.IJ =
           case_when(
             (pv < 0.0001) ~ "p < 0.0001",
             (pv < 0.001) ~ "p < 0.001",
             (pv < 0.01) ~ "p < 0.01",
             (pv < 0.05) ~ "p < 0.05",
             TRUE ~ NA_character_
           )) %>%

  # create HRs
  mutate(TE = exp(TE)) %>%

  #  large HR truncated
  mutate(TE = case_when(TE > 3 ~ 3,
                        TRUE ~ TE))



## use the following for point size by e-# ----
# point.size.IJ.breaks <- c(-log(0.5,base=10),2:8)
# point.size.IJ.labels <- c('0.05', paste0('1e-',2:8) )
# B <- 1.4


# subset for plots
uni_hrs_os <-  uni_hrs_os %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' )

# *2 Panel HRs Uni + HR Meta ---------------------------------------------------

# create breaks
min_p <- min(uni_hrs_os$pv)
1/min_p
max(uni_hrs_os$point.size.sig[uni_hrs_os$point.size.sig >0 ])

cut_p <- seq(from =  0.00005, to = .05, by = .008)
cut_scale <- rev(1/cut_p)


# ** Univariable HRs ---------------------------------------------------
uni_data <- uni_hrs_os

# meta_data <- meta_hrs_os %>%
#   filter(Tumor != 'All cancer types' )
#
# meta_data_allcancers_os <- meta_hrs_os %>%
#   filter(Tumor == 'All cancer types' ) %>%
#   mutate(outcome = 'OS')

uni_data$point.size.IJ = fct_rev(as.factor(uni_data$point.size.IJ))
uni_hrs_os_plot <- uni_data %>%
  filter(Tumor != 'All cancer types' ) %>%
  mutate(analysis='Overall Survival (HR)')  %>%

  ggplot(.) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(uni_data, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig,
                 # alpha = point.sig,
                 size = point.size.nonsig),
             size = 4) +
#  scale_size_discrete(limits = force)
  # point ---
  geom_point(data = uni_data,
             aes(x = cutpoint,
                 fill = studlab,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                # size = B^point.size.IJ
                 ),
             color = "black") +


  # geom_point(data = filter(uni_data, point.sig == "significant"),
  #            aes(x = cutpoint,
  #                y = TE,
  #                fill = studlab,
  #                shape = point.sig,
  #                alpha = point.sig,
  #                size = point.size.sig
  #            ), color = "black", show.legend = FALSE) +
  #
# geom_point(data = filter(uni_data, point.sig == "not significant"),
#            aes(x = cutpoint,
#                y = TE,
#                fill = studlab,
#                shape = point.sig,
#                alpha = point.sig,
#                size = point.size.nonsig
#            ), color = "black", show.legend = FALSE) +

facet_grid(Tumor~analysis) +

  scale_x_continuous(breaks = 0:35) +

  xlab('Cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none") +
  scale_size_discrete(na.translate=FALSE) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(8, 21)) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic()+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank() ) +

  ylim(0, 3)

uni_hrs_os_plot

