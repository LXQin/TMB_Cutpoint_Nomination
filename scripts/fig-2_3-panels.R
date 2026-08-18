
load(here::here("data", paste0("all_all_raw_", "2026-05-19", ".RData")))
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

studies_sub <- as.character(studies_ordered_by_n[in_studies])  # force character: avoids inheriting all factor levels
all_all_raw$studlab <- factor(all_all_raw$studlab, levels = studies_sub)

color_map <- setNames(
  default_colors[seq_along(studies_sub)],
  studies_sub
)

# 2- 3 Panel Plots --------------------------------------------------------------------

df_plot <- all_all_raw %>%
  filter(studlab != "Overall") %>%
  mutate(analysis = recode(analysis,
    "Overall Response (OR)" = "Objective Response (OR)"
  ))

levels(df_plot$point.sig)

pv_size_values <- c(
  "p > 0.05"              = 1,
  "0.01 < p ≤ 0.05"      = 1.5,
  "0.001 < p ≤ 0.01"     = 2,
  "0.0001 < p ≤ 0.001"   = 2.5,
  "p ≤ 0.0001"           = 3
)

#  PFS --------

dat_pfs <- df_plot %>%
  filter(analysis == "Progression-free Survival (HR)")
dat_pfs$studlab <- factor(dat_pfs$studlab, levels = names(color_map))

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

dummy <- data.frame(
  studlab = factor(names(color_map), levels = names(color_map)),
  cutpoint = NA,
  TE = NA
)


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

  scale_color_manual(
    values = color_map,
     limits = names(color_map),
     breaks = names(color_map),
     na.translate = FALSE, 
     drop = FALSE) +
  scale_fill_manual(
    values = color_map, 
    limits = names(color_map),
    breaks = names(color_map),
    guide = "none",
    na.translate = FALSE,
    drop = FALSE) +
  scale_size_manual(values = pv_size_values, limits = names(pv_size_values),
                    breaks = names(pv_size_values),
                    na.translate = FALSE, drop = FALSE) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(1, 21), guide = "none") +

  xlab('TMB cutoff') +
  ylab(NULL) +

  theme(axis.text.x = element_text(angle=90)) +
  theme_bw(base_size = 14) +
  labs(color = "Study", size = "p-values") +
  ylim(c(0, 4)) +
  ggtitle("Progression-free Survival (HR)") +

  # Dummy Data -------
  geom_point(
    data = dummy,
    aes(x = cutpoint, y = TE, color = studlab),
    alpha = 0,
    inherit.aes = FALSE,
    show.legend = TRUE
  ) 


pfs


# OS ---------------------------------------------------------------------

dat_os <- df_plot %>%
  filter(analysis == "Overall Survival (HR)")
dat_os$studlab <- factor(dat_os$studlab, levels = names(color_map))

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
                 shape = point.sig),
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

  facet_grid(Tumor ~ ., drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_color_manual(values = color_map, limits = names(color_map),
                     na.translate = FALSE, drop = FALSE) +
  scale_fill_manual(values = color_map, limits = names(color_map),
                    guide = "none", na.translate = FALSE) +
  scale_size_manual(values = pv_size_values, limits = names(pv_size_values),
                    breaks = names(pv_size_values),
                    na.translate = FALSE, drop = FALSE,
                    guide = guide_legend(override.aes = list(
                      fill = "grey50", color = "black", alpha = 0.8, shape = 21
                    ))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(1, 21), guide = "none") +

  xlab('TMB cutoff') +
  ylab("Estimate") +

  theme(axis.text.x = element_text(angle=90)) +
  theme_bw(base_size = 14) +
  theme(strip.text.y = element_blank()) +
  labs(color = "Study", size = "p-values") +
  ylim(c(0, 4)) +
  ggtitle("Overall Survival (HR)")

os

os + pfs + plot_layout(guides = 'collect')
# ** RR ----------------------------------------------------------------------

dat <- df_plot %>%
#  filter(analysis == "Clinical Benefit Rate (OR)")
  filter(analysis == "Objective Response (OR)")
dat$studlab <- factor(dat$studlab, levels = names(color_map))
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
                 shape = point.sig),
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
  # geom_rect(
  #   data        = empty_facets,
  #   aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
  #   fill        = "grey4",
  #   alpha = 0.3,
  #   color       = NA,
  #   inherit.aes = FALSE   # don't inherit x/y/color mappings from main aes()
  # ) +

  scale_x_continuous(breaks = 0:35) +

  scale_color_manual(values = color_map, limits = names(color_map),
                     na.translate = FALSE, drop = FALSE) +
  scale_fill_manual(values = color_map, limits = names(color_map),
                    guide = "none", na.translate = FALSE) +
  scale_size_manual(values = pv_size_values, limits = names(pv_size_values),
                    breaks = names(pv_size_values),
                    na.translate = FALSE, drop = FALSE,
                    guide = guide_legend(override.aes = list(
                      fill = "grey50", color = "black", alpha = 0.8, shape = 21
                    ))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values = c(1, 21), guide = "none") +

  xlab('TMB Cutoff') +
  ylab(NULL) +

  theme(axis.text.x = element_text(angle=90)) +
  theme_bw(base_size = 14) +
  labs(color = "Study", size = "p-values") +
  ylim(c(0, 11)) +
  ggtitle("Objective Response (OR)")
#  ggtitle("Clinical Benefit Rate (OR)")

rr



# ** Put Together --------------------------------------------------------------
library(patchwork)

# Shared scales applied via & ensure guides are truly identical across plots
shared_color <- scale_color_manual(values = color_map, limits = names(color_map),
                                   na.translate = FALSE, drop = FALSE)
shared_size  <- scale_size_manual(values = pv_size_values, limits = names(pv_size_values),
                                  breaks = names(pv_size_values),
                                  na.translate = FALSE, drop = FALSE,
                                  guide = guide_legend(override.aes = list(
                                    fill = "grey50", color = "black", alpha = 0.8, shape = 21
                                  )))

os + pfs + rr + plot_layout(guides = 'collect') &
  shared_color & shared_size &
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))



ggsave(filename = here::here("outputs",
                             folder,
                             "fig-2_single-cohort.png"),
       height = 8, width = 13)


os + pfs + rr + plot_layout(guides = 'collect') &
  shared_color & shared_size &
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
  shared_color & shared_size &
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
  shared_color & shared_size &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))


ggsave(here::here("outputs",
                  folder,
                  "fig-2_single-cohort_lineat10_v2.png"),
       height = 8, width = 13)

