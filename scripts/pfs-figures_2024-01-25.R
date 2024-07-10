library(tidyverse)
library(patchwork)

#source(here::here("scripts", "generate-results-dfs.R"))

# PFS ----------------------------------------------------------------------


# * Prep Data  ---------------------------------------------------

# Meta-analysis HRs
meta_hrs_pfs <- RMA.pvals.pfs %>%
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



uni_hrs_pfs <- CHRs.pfs %>%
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
                        TRUE ~ TE))


# subset for plots
uni_hrs_pfs <-  uni_hrs_pfs %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' )

# *2 Panel HRs Uni + HR Meta ---------------------------------------------------

# create breaks
min_p <- min(uni_hrs_pfs$pv)
1/min_p
max(uni_hrs_pfs$point.size.sig[uni_hrs_pfs$point.size.sig >0 ])

cut_p <- seq(from =  0.0004, to = .05, by = .008)
cut_scale <- rev(1/cut_p)


# ** Univariable HRs ---------------------------------------------------
uni_data <- uni_hrs_pfs  # %>% filter(Tumor %in% c('Lung', 'Melanoma')) # Uncomment for full-only panels
meta_data <- meta_hrs_pfs %>%
  filter((Tumor != 'All cancer types' ))  # %>%  filter(Tumor %in% c('Lung', 'Melanoma')) # Uncomment for full-only panels

meta_data_allcancers_pfs <- meta_hrs_pfs %>%
  filter((Tumor == 'All cancer types' )) %>%
  mutate(outcome = 'PFS')


uni_hrs_pfs_plot <- uni_data %>%
  mutate(analysis='Individual Study HR')  %>%
  #  mutate(Measure='ORR: Center-specific log(OR)') %>%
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

  # point ---
  geom_point(data = uni_data,
             aes(x = cutpoint,
                 fill = studlab,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = B^point.size.IJ),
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

facet_grid( Tumor ~ analysis) +

  scale_x_continuous(breaks = 0:35) +

  xlab('Cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none") +
  scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
                        limits = range(rev(B^point.size.IJ.breaks))) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(8, 21)) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic()+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank() ) +
  ylim(0, 2)

uni_hrs_pfs_plot




# ** Meta Analysis HRs ---------------------------------------------------


l <- levels(as.factor(uni_data$Tumor))
meta_data$Tumor<- as.factor(meta_data$Tumor)
ml <- levels(meta_data$Tumor)
levels(meta_data$Tumor) <- c(ml, setdiff(l, ml))
l

meta_data$Tumor <- fct_relevel(meta_data$Tumor, "Bladder",
                               "Kidney",
                               "Lung",
                               "Melanoma","Ureteral")

meta_hrs_pfs_plot <- meta_data %>%
  mutate(analysis='Meta-Analysis Overall HR')  %>%
  # line ---
  ggplot(aes(x = cutpoint, y = TE)) +

  geom_line(data = meta_data,
            aes(x = cutpoint,
                y = TE,
                # linetype = "MA Random Effect"
            ),
            color = "black", size = 0.5, alpha = 0.8) +

  # scale_linetype_manual(values = "dashed") +

  # point ---
  geom_point(data = filter(meta_data, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.nonsig), color = "black",
             fill = "grey16", size = 3) +

  # point ---
  geom_point(data = filter(meta_data, point.sig == "significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = B^point.size.IJ), color = "black",
             fill = "grey16") +

  facet_grid(Tumor~analysis, drop=FALSE) +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(8, 21)) +
  scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels),
                        limits = range(rev(B^point.size.IJ.breaks))) +

  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +

  theme_classic() +
  theme(strip.text.y = element_blank())+

  theme(legend.position = "none") +

  ylab('HR') +
  geom_hline(yintercept = 1, alpha = 0.3) +


  scale_x_continuous(breaks = 0:35) +
  xlab("Cutoff") +
  ylim(0, 2)

meta_hrs_pfs_plot

#ggsave(pfs_meta_p, file = here::here("outputs", "pfs_meta_p.png"))



# ** Join OS Plots -----------------------------------------------------------




(pfs_all <- gridExtra::grid.arrange( meta_hrs_pfs_plot + theme(plot.margin = unit(c(0,0,0,0.5), "cm")),
                                    uni_hrs_pfs_plot + theme(plot.margin = unit(c(0,0,0,0), "cm")),
                                    ncol = 2, widths = c(1,1.3) ) )


ggsave(pfs_all, width = 14, height = 8, filename = here::here("outputs", "pfs_fullonly_2_panel_HR_2024-01-25.pdf"))






(rr_all_notheme <- gridExtra::grid.arrange( meta_hrs_rr_plot + theme(plot.margin = unit(c(0,0,0,0.5), "cm")),
                                    uni_hrs_rr_plot + theme(legend.position = 'none', plot.margin = unit(c(0,0,0,0), "cm")),
                                    ncol = 2, widths = c(1,1.3) ) )

(rr_all_pfs <- gridExtra::grid.arrange(rr_all_notheme, pfs_all, ncol=2, widths=c(1,1.15)))

ggsave(rr_all_pfs , width = 16, height = 8, filename = here::here("outputs", "pfsorr_sparse_2_panel_HR_2024-01-25.pdf"))
