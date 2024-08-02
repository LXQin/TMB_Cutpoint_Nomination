library(tidyverse)
library(patchwork)
library(ggh4x)

#source(here::here("scripts", "generate-results-dfs.R"))

os_dat <- CHRs.os %>%
  mutate(analysis = "Overall Survival (HR)")

pfs_dat <- CHRs.pfs %>%
  mutate(analysis = "Progression-free Survival (HR)")

rr_dat <- CHRs.rr %>%
  mutate(analysis = "Clinical Benefit Rate (OR)")

all <- os_dat %>%
  bind_rows(pfs_dat) %>%
  bind_rows(rr_dat)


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

  #  large HR truncated
  mutate(TE = case_when(
    (analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3) ~ 3,
    (analysis %in% c("Clinical Benefit Rate (OR)") & TE > 10) ~ 10,

                        TRUE ~ TE)) %>%
  filter(Tumor != 'All cancer types')





# Relevel -----------------------------------------------------------------


all$Tumor <- fct_relevel(all$Tumor, "Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney")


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

# Plot --------------------------------------------------------------------


uni_hrs_os_plot <- all %>%

  ggplot(.) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(all, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig,
                 # alpha = point.sig,
                 size = point.size.nonsig),
             show.legend = FALSE,
             size = 2) +


  # point ---
  geom_point(data = all,
             aes(x = cutpoint,
                 fill = studlab,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black") +
  guides(alpha = "none") +

  facet_grid2(Tumor ~ analysis, scales = "free", independent = "y") +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21)) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic()+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "")

uni_hrs_os_plot



# Patchwork --------------------------------------------------------------------


all_study_levels <- levels(all$studlab)

# * PFS ----------------------------------------------------------------------


dat <- all %>%
  filter(analysis == "Progression-free Survival (HR)")

dat$studlab <- fct_relevel(dat$studlab, all_study_levels)

pfs <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = TE,
                group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig),
                 # alpha = point.sig,
               #  size = point.size.nonsig),
             show.legend = FALSE,
             size = 2) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 fill = studlab,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ .,  drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +
  scale_color_discrete(drop = FALSE) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4))  +
  theme(strip.text.y = element_blank())


pfs


# * OS ---------------------------------------------------------------------

dat <- all %>%
  filter(analysis == "Overall Survival (HR)")

dat$studlab <- fct_relevel(dat$studlab, all_study_levels)

os <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig,
                 # alpha = point.sig,
                 size = point.size.nonsig),
             show.legend = FALSE,
             size = 2) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 fill = studlab,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ .) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_color_discrete(drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4)) +
  theme(strip.text.y = element_blank())

os

# * RR ----------------------------------------------------------------------

dat <- all %>%
  filter(analysis == "Clinical Benefit Rate (OR)")

dat$studlab <- fct_relevel(dat$studlab, all_study_levels)


rr <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig,
                 # alpha = point.sig,
                 size = point.size.nonsig),
             show.legend = FALSE,
             size = 2) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 fill = studlab,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ .) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB Cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  scale_color_discrete(drop = FALSE) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 11))

rr



# * Put Together --------------------------------------------------------------
library(patchwork)

os + pfs + rr + plot_layout(guides = 'collect')


ggsave(here::here("outputs", "outputs_2024-06-26", "uni-fig-2.png"),
       height = 8, width = 15)


