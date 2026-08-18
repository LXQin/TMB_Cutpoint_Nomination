
#source(here::here("scripts", "clean-data-for-figs_2025.R"))

# Palette  --------------------------------------------------------------------

l = length(studies_ordered_by_n)
default_colors <- c(hue_pal()(l))

all_study_levels <- levels(as.factor(all_all_raw$studlab))
in_studies <- which(studies_ordered_by_n %in% all_all_raw$studlab)
which(!(studies_ordered_by_n %in% all_all_raw$studlab))
studies_sub <- studies_ordered_by_n[in_studies]
studies_sub <- c(studies_sub, as.factor("Overall"))

all_all_raw$studlab<- factor(all_all_raw$studlab, levels = studies_sub)

default_colors <- default_colors[in_studies]
default_colors <- c(default_colors, "black")

studies_sub <- studies_ordered_by_n[in_studies]
all_all_raw$studlab <- factor(all_all_raw$studlab, levels = studies_sub)


# 2- 3 Panel Plots --------------------------------------------------------------------

df_plot <- all_all_raw %>%
  filter(studlab != "Overall") %>%
  mutate(analysis = recode(analysis,
    "Progression-free Survival (HR)" = "Progression-free Survival Log2(HR)",
    "Overall Survival (HR)"          = "Overall Survival Log2(HR)",
    "Overall Response (OR)"          = "Objective Response Log2(OR)"
  ))

levels(df_plot$point.sig)

#  PFS --------

dat_pfs <- df_plot %>%
  filter(analysis == "Progression-free Survival Log2(HR)")

levels(dat_pfs$studlab)
levels(dat_pfs$Tumor)

# all_study_levels_no_overall <- all_study_levels[1:(length(all_study_levels)-1)]
#
# dat$studlab <- fct_drop(dat$studlab)
# levels(dat$studlab) <-  all_study_levels_no_overall

# dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
#                                           "Lung",
#                                           "Bladder",
#                                           "Ureteral",
#                                           "Kidney"))

pfs <- ggplot(dat_pfs) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = log2(TE),
                group=studlab,
                color=studlab)) +


  # point ---
  geom_point(data = dat_pfs,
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
  geom_point(data = filter(dat_pfs, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),
                 color = studlab,
                 shape = point.sig),
             fill = "white",
             # alpha = point.sig,
             #  size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +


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

  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(-3, 1.3))  +
  theme(strip.text.y = element_blank(), plot.title = element_text(size = 12))  +
  ggtitle("Progression-free Survival Log2(HR)")


pfs


# OS ---------------------------------------------------------------------

dat_os <- df_plot %>%
  filter(analysis == "Overall Survival Log2(HR)")

levels(dat_os$studlab)
levels(dat_os$Tumor)

levels(dat_pfs$studlab)
levels(dat_pfs$Tumor)


os <- ggplot(dat_os) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = log2(TE),
                group=studlab,
                color=studlab)) +



  # point ---
  geom_point(data = dat_os,
             aes(x = cutpoint,
                 fill = studlab,
                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ

             ),
             color = "black") +
  guides(alpha = "none") +
  # point ---
  geom_point(data = filter(dat_os, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),
                 color = studlab,
                 shape = point.sig,

                 size = point.size.nonsig),
             fill = "white",
             show.legend = FALSE,
             size = 1) +


  facet_grid(Tumor ~ .) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_color_manual(values = default_colors,
                     na.translate=FALSE,
                     drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(-3, 1.3))  +
  theme(strip.text.y = element_blank(), plot.title = element_text(size = 12)) +
  ggtitle("Overall Survival Log2(HR)") +
  ylab(expression("Log"[2]*" Estimate"))

os

#os + pfs + plot_layout(guides = 'collect')

# ** RR ----------------------------------------------------------------------

dat <- df_plot %>%
  filter(analysis == "Objective Response Log2(OR)")


dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))


rr <- ggplot(dat) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = log2(TE),
                group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 fill = studlab,
                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ

             ),
             color = "black") +
  guides(alpha = "none") +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y =  log2(TE),
                 color = studlab,
                 shape = point.sig,

                 size = point.size.nonsig),
             fill = "white",
             show.legend = FALSE,
             size = 1) +
  facet_grid(Tumor ~ .,  drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB Cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +

  scale_color_manual(values = default_colors,
                     na.translate=FALSE,
                     drop = FALSE
  )  +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+
#  theme(strip.text.y = element_blank()) +

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(-1.45, 4.55)) +
  theme(plot.title = element_text(size = 12)) +
  ggtitle("Objective Response Log2(OR)")

rr



# ** Put Together --------------------------------------------------------------
library(patchwork)

os + pfs + rr + plot_layout(guides = 'collect') &
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))

# add line at tmb = 10
(os +
    geom_vline(xintercept = 10, size = .4)) +
  (pfs + geom_vline(xintercept = 10, size = .4)) +
  (rr + geom_vline(xintercept = 10, size = .4)) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(filename = here::here("outputs",
                             folder,
                             "fig-2_log2HR_ylim-2to075.png"),
       height = 8, width = 13)

# ggsave(filename = here::here("outputs",
#                              folder,
#                              "fig-2_log-single-cohort_2025-06-06.png"),
#        height = 8, width = 13)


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


#
# ggsave(here::here("outputs",
#                   folder,
#                   "fig-2_single-cohort_lineat10.png"),
#        height = 8, width = 13)

# add line at tmb = 10
# (os +
#     geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
#   (pfs + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
#   (rr + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
#   plot_layout(guides = 'collect') &
#   theme(

#     panel.grid.minor = element_blank(),
#     axis.text.x = element_text(angle=90, size = 8))


# ggsave(here::here("outputs",
#                   folder,
#                   "fig-2_single-cohort_log-e.png"),
#        height = 8, width = 13)

