#load(here::here("data", paste0("all_all_raw_", Sys.Date(), ".RData")))
#source(here::here("scripts", "source-scripts", "clean-data-for-figs_2025.R"))

# * Overall Effect ----------------------------------------------------------------------

all_all <- all_all_raw %>%
  filter(studlab == "Overall")

# studies_sub <- c(studies_sub, as.factor("Overall"))
#
# all_all$studlab<- factor(all_all$studlab, levels = studies_sub)


# ** PFS --------

#
dat <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)")


dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))


pfs <- ggplot(dat) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = log2(TE))) +

  # # point ---
  # geom_point(data = filter(dat, point.sig == "not significant"),
  #            aes(x = cutpoint,
  #                y = TE,
  #
  #                shape = point.sig),
  #            # alpha = point.sig,
  #            #  size = point.size.nonsig),
  #            show.legend = FALSE,
  #            size = 1) +



  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             fill = "black",
             color = "black") +
  guides(alpha = "none") +
  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),

                 shape = point.sig),
             fill = "white",
             show.legend = FALSE,
             size = 1) +

 # guides(alpha = "none") +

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
  scale_shape_manual(values=c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
#  ylim(c(0, 4))  +
  ylim(c(-2, 1)) +
  theme(strip.text.y = element_blank(), plot.title = element_text(size = 12))  +
  ggtitle("Progression-free Survival Log2(HR)")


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
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = log2(TE))) +

  # # point ---
  # geom_point(data = filter(dat, point.sig == "not significant"),
  #            aes(x = cutpoint,
  #                y = TE,
  #
  #                shape = point.sig,
  #
  #                size = point.size.nonsig),
  #            show.legend = FALSE,
  #            size = 1) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black",
             fill = "black") +
  guides(alpha = "none") +
  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),

                 shape = point.sig),
             fill = "white",
             show.legend = FALSE,
             size = 1) +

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
  scale_shape_manual(values=c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
 # ylim(c(0, 4)) +
  ylim(c(-2, 1)) +
  theme(strip.text.y = element_blank(), plot.title = element_text(size = 12)) +
  ggtitle("Overall Survival Log2(HR)") +
 # ylab("Estimate")
  ylab(expression("Log"[2]*" Estimate"))
 # ylab(y=expression(Blah[1][d]))

os

# ** RR ----------------------------------------------------------------------

dat <- all_all %>%
  filter(analysis == "Overall Response (OR)")



dat$Tumor <- factor(dat$Tumor, levels = c("Melanoma",
                                          "Lung",
                                          "Bladder",
                                          "Ureteral",
                                          "Kidney"))

rr <- ggplot(dat) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +
  geom_line(aes(x = cutpoint,
                y = log2(TE))) +

  # # point ---
  # geom_point(data = filter(dat, point.sig == "not significant"),
  #            aes(x = cutpoint,
  #                y = TE,
  #
  #                shape = point.sig,
  #                # alpha = point.sig,
  #                size = point.size.nonsig),
  #            show.legend = FALSE,
  #            size = 1) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             color = "black", fill = "black") +
  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),

                 shape = point.sig),
             fill = "white",
             show.legend = FALSE,
             size = 1) +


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
  scale_shape_manual(values = c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 14)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
 # ylim(c(0, 11)) +
  theme(plot.title = element_text(size = 12)) +
  ggtitle("Objective Response Log2(OR)")

rr



# ** Put Together --------------------------------------------------------------
library(patchwork)

# os + pfs + rr + plot_layout(guides = 'collect') &
#   theme(
#
#     panel.grid.minor = element_blank(),
#     axis.text.x = element_text(angle=90, size = 8))


#
# ggsave(filename = here::here("outputs", folder,
#                              "fig-4_rema-cohorts.png_noline.png"),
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
                  "fig-4A_rema-logscale.png"),
       height = 8, width = 13)

# ggsave(here::here("outputs",
#                   folder,
#                   "fig-4_rema-cohorts.png_lineat10.png"),
#        height = 8, width = 13)


(os +
    geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (pfs + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  (rr + geom_vline(xintercept = 10, size = .4, linetype = "dashed")) +
  plot_layout(guides = 'collect') &
  theme(

    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle=90, size = 8))





