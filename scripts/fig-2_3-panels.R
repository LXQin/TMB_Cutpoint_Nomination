library(tidyverse)
library(patchwork)
library(ggh4x)
library(scales)

load(here::here("data", "studies_ordered_by_n.RData"))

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

# * OS ---
os_dat <- CHRs.os %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor)) %>%
  mutate(analysis = "Overall Survival (HR)")

# Jung already removed
check <- os_dat %>%
  dplyr::filter(for_removal %in% os_remove$for_removal) %>%
  dplyr::select(for_removal) %>% distinct()

check

os_dat <- os_dat %>%
  dplyr::filter(!(for_removal %in% os_remove$for_removal))

table(os_dat$study_author)
table(os_dat$study_author, os_dat$Tumor)

# * PFS ---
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

# * RR ---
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
  mutate(TE = exp(TE)) %>%

  #  large HR truncated
  mutate(TE = case_when(
    (analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & TE > 3) ~ 3,
    (analysis %in% c("Clinical Benefit Rate (OR)") & TE > 10) ~ 10,

    TRUE ~ TE))

# * Relevel -----------------------------------------------------------------


all$Tumor2 <- fct_relevel(all$Tumor, "Melanoma",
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


# levels(all$studlab) <-
#
#   c("Samstein",
#     "Braun",
#     "Mariathasan",
#     "Miao, D #2",
#     "Liu",
#     "Van Allen",
#     "Riaz",
#     "Nathanson",
#     "Jung",
#     "Hugo",
#     "Miao, D #1",
#     "Rizvi, NA ",
#     "Rizvi, H",
#     "Snyder")
# #    "Roh")

all$point.size.IJ <- fct_relevel(all$point.size.IJ,
                                 "p ≤ 0.0001",
                                 "0.0001 < p ≤ 0.001",
                                 "0.001 < p ≤ 0.01",
                                 "0.01 < p ≤ 0.05",
                                 "p > 0.05")

all$point.size.IJ <- fct_rev(all$point.size.IJ)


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
#%>%
#  mutate(study_tumor = paste0(study, "_", Tumor))

# all_m <- all_m %>%
#   filter(!(study_tumor %in% remove_studies$study))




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


# Palette  --------------------------------------------------------------------
# Define the default ggplot2 color palette for discrete scales
#l <- unique(all_all$studlab) %>% length()
# l = 15
# default_colors <- c(hue_pal()(l))
#
# # remove last color (Roh)
# default_colors <- default_colors[1:(length(default_colors)-1)]
#
# default_colors <- c(default_colors, "black")
#
# all_study_levels <- levels(all_all$studlab)


l = length(studies_ordered_by_n)
default_colors <- c(hue_pal()(l))

all_study_levels <- levels(as.factor(all_all_raw$studlab))
in_studies <- which(studies_ordered_by_n %in% all_all_raw$studlab)
which(!(studies_ordered_by_n %in% all_all_raw$studlab))
studies_sub <- studies_ordered_by_n[in_studies]
#
studies_sub <- c(studies_sub, as.factor("Overall"))

all_all_raw$studlab<- factor(all_all_raw$studlab, levels = studies_sub)

default_colors <- default_colors[in_studies]
default_colors <- c(default_colors, "black")




# 2- 3 Panel Plots --------------------------------------------------------------------


# * Individual Studies ----------------------------------------------------------------------

all_all <- all_all_raw %>%
  filter(studlab != "Overall")

studies_sub <- studies_ordered_by_n[in_studies]
all_all$studlab <- factor(all_all$studlab, levels = studies_sub)

# ** PFS --------
dat <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(studlab != "Overall")


# all_study_levels_no_overall <- all_study_levels[1:(length(all_study_levels)-1)]
#
# dat$studlab <- fct_drop(dat$studlab)
# levels(dat$studlab) <-  all_study_levels_no_overall

dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))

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
             size = 1) +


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
  scale_shape_manual(values=c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4))  +
  theme(strip.text.y = element_blank())  +
  ggtitle("Progression-free Survival (HR)")


pfs


# ** OS ---------------------------------------------------------------------

dat <- all_all %>%
  filter(analysis == "Overall Survival (HR)")
#%>%
#  filter(studlab != "Overall")

dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))

# all_study_levels_no_overall <- all_study_levels[1:(length(all_study_levels)-1)]
#
# dat$studlab <- fct_drop(dat$studlab)
# levels(dat$studlab) <-  all_study_levels_no_overall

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
             size = 1) +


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
  scale_color_manual(values = default_colors,
                     na.translate=FALSE,
                     drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4)) +
  theme(strip.text.y = element_blank()) +
  ggtitle("Overall Survival (HR)") +
  ylab("Estimate")

os

# ** RR ----------------------------------------------------------------------

dat <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)")
#%>%
 # filter(studlab != "Overall")

dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))

# dat$studlab <- fct_drop(dat$studlab)
# levels(dat$studlab) <-  all_study_levels_no_overall
#
# dat$studlab <- fct_relevel(dat$studlab, all_study_levels)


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
             size = 1) +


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
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +

  scale_color_manual(values = default_colors,
                     na.translate=FALSE,
                     drop = FALSE
  )  +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 11)) +
  ggtitle("Clinical Benefit Rate (OR)")

rr



# ** Put Together --------------------------------------------------------------
library(patchwork)

os + pfs + rr + plot_layout(guides = 'collect') &
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(filename = here::here("outputs",
                             folder,
                             "fig-2_single-cohort.png"),
       height = 8, width = 13)


# os + pfs + rr + plot_layout(guides = 'collect') &
#   theme(
#
#     panel.grid = element_blank(),
#     axis.text.x = element_text(angle=90, size = 8))
#
#
#
# ggsave(here::here("outputs",
#                   folder,
#                   "fig-2_single-cohort.png_no-grid.png"),
#        height = 8, width = 13)

# add line at tmb = 10
(os +
    geom_vline(xintercept = 10, size = .4)) +
  (pfs + geom_vline(xintercept = 10, size = .4)) +
  (rr + geom_vline(xintercept = 10, size = .4)) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))


ggsave(here::here("outputs",
                  folder,
                  "fig-2_single-cohort_lineat10.png"),
       height = 8, width = 13)

# add line at tmb = 10
(os +
    geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (pfs + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (rr + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))


ggsave(here::here("outputs",
                  folder,
                  "fig-2_single-cohort_lineat10_v2.png"),
       height = 8, width = 13)


# * Overall Effect ----------------------------------------------------------------------

all_all <- all_all_raw %>%
  filter(studlab == "Overall")

# studies_sub <- c(studies_sub, as.factor("Overall"))
#
# all_all$studlab<- factor(all_all$studlab, levels = studies_sub)


# ** PFS --------


dat <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)")


dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney"))


pfs <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = TE)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,

                 shape = point.sig),
             # alpha = point.sig,
             #  size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             fill = "black",
             color = "black") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ .,  drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +
  scale_color_discrete(drop = FALSE) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4))  +
  theme(strip.text.y = element_blank())  +
  ggtitle("Progression-free Survival (HR)")


pfs


# ** OS ---------------------------------------------------------------------

dat <- all_all %>%
  filter(analysis == "Overall Survival (HR)")


dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))



os <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,

                 shape = point.sig,

                 size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black",
             fill = "black") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ ., drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_color_discrete(drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4)) +
  theme(strip.text.y = element_blank()) +
  ggtitle("Overall Survival (HR)") +
  ylab("Estimate")

os

# ** RR ----------------------------------------------------------------------

dat <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)")



dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))

rr <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,

                 shape = point.sig,
                 # alpha = point.sig,
                 size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black", fill = "black") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ ., drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB Cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +
  scale_color_discrete(drop = FALSE) +
  # scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
  #                       limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(1, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 11)) +
  ggtitle("Clinical Benefit Rate (OR)")

rr



# ** Put Together --------------------------------------------------------------
library(patchwork)

os + pfs + rr + plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(filename = here::here("outputs", folder,
                             "fig-4_rema-cohorts.png_noline.png"),
       height = 8, width = 13)


# os + pfs + rr + plot_layout(guides = 'collect') &
#   theme(
#
#     panel.grid = element_blank(),
#     axis.text.x = element_text(angle=90, size = 8))
#
#
#
# ggsave(here::here("outputs",
#                   folder,
#                   "fig-2_3-panel-overall_no-grid.png"),
#        height = 8, width = 13)
(os +
    geom_vline(xintercept = 10, size = .4)) +
  (pfs + geom_vline(xintercept = 10, size = .4)) +
  (rr + geom_vline(xintercept = 10, size = .4)) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(here::here("outputs",
                  folder,
                  "fig-4_rema-cohorts.png_lineat10.png"),
       height = 8, width = 13)


(os +
    geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (pfs + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (rr + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(here::here("outputs",
                  folder,
                  "fig-4_rema-cohorts.png_lineat10_v2.png"),
       height = 8, width = 13)

