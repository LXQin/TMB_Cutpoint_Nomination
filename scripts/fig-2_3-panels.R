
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
  filter(studlab != "Overall")

levels(df_plot$point.sig)

#  PFS --------

dat_pfs <- df_plot %>%
  filter(analysis == "Progression-free Survival (HR)")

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
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = TE,
                group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(dat_pfs, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig),
             # alpha = point.sig,
             #  size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +


  # point ---
  geom_point(data = dat_pfs,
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
 # theme(strip.text.y = element_blank())  +
  ggtitle("Progression-free Survival (HR)")


pfs


# OS ---------------------------------------------------------------------

dat_os <- df_plot %>%
  filter(analysis == "Overall Survival (HR)")

levels(dat_os$studlab)
levels(dat_os$Tumor)

levels(dat_pfs$studlab)
levels(dat_pfs$Tumor)
#
# dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
#                                           "Lung",
#                                           "Bladder",
#                                           "Ureteral",
#                                           "Kidney"))

# all_study_levels_no_overall <- all_study_levels[1:(length(all_study_levels)-1)]
#
# dat$studlab <- fct_drop(dat$studlab)
# levels(dat$studlab) <-  all_study_levels_no_overall

os <- ggplot(dat_os) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +

  # point ---
  geom_point(data = filter(dat_os, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 color = studlab,
                 shape = point.sig,
                 # alpha = point.sig,
                 size = point.size.nonsig),
             show.legend = FALSE,
             size = 1) +



  # point ---
  geom_point(data = dat_os,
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

os + pfs + plot_layout(guides = 'collect')
# ** RR ----------------------------------------------------------------------

dat <- df_plot %>%
#  filter(analysis == "Clinical Benefit Rate (OR)")
  filter(analysis == "Overall Response (OR)") 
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

# --- Step 1: Identify empty facet combinations ---
# Get all combinations of your faceting variables
all_combinations <- expand.grid(
  Tumor = unique(dat$Tumor),  # row facet variable
  analysis     = unique(dat$analysis)       # col facet variable
)

# Find which combinations have NO data
# empty_facets <- all_combinations %>%
#   anti_join(na.omit(dat), by = c("Tumor", "analysis"))

empty_facets <- data.frame(
  Tumor = factor("Ureteral", levels = levels(dat$Tumor))
)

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

  facet_grid(Tumor ~ .,  drop = FALSE) +
  
  # Grey out empty panels — must come BEFORE other geoms
  geom_rect(
    data        = empty_facets,
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
    fill        = "grey4",
    alpha = 0.3,
    color       = NA,
    inherit.aes = FALSE   # don't inherit x/y/color mappings from main aes()
  ) +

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
  ggtitle("Overall Response (OR)")
#  ggtitle("Clinical Benefit Rate (OR)")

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


os + pfs + rr + plot_layout(guides = 'collect') &
  theme(

    panel.grid = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(here::here("outputs",
                  folder,
                  "fig-2_single-cohort.png_no-grid.png"),
       height = 8, width = 13)

# add line at tmb = 10
(os +
    geom_vline(xintercept = 10, size = .4)) +
  (pfs + geom_vline(xintercept = 10, size = .4)) +
  (rr + geom_vline(xintercept = 10, size = .4)) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))

#
# ggsave(here::here("outputs",
#                   folder,
#                   "fig-2_single-cohort_lineat10.png"),
#        height = 8, width = 13)

# add line at tmb = 10
(os +
    geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (pfs + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (rr + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))


# ggsave(here::here("outputs",
#                   folder,
#                   "fig-2_single-cohort_lineat10_v2.png"),
#        height = 8, width = 13)
#
