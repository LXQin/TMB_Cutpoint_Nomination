library(tidyverse)
library(patchwork)

#source(here::here("scripts", "generate-results-dfs.R"))

# rr ----------------------------------------------------------------------


# * Prep Data  ---------------------------------------------------

# Meta-analysis ORs
meta_hrs_rr <- RMA.pvals.rr %>%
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


  # create ORs
  mutate(TE = exp(TE)) %>%
  #  large OR truncated
  mutate(TE = case_when(TE > 10 ~ 10,
                        TRUE ~ TE)) %>%
  mutate(effect_pos_neg = case_when(
    TE <= 1 ~ "OR ≤ 1",
    TE > 1 ~ "OR > 1"
  ))


## use the following for point size by e-# ----
point.size.IJ.breaks <- c(-log(0.5,base=10),2:8)
point.size.IJ.labels <- c('0.05', paste0('1e-',2:8) )
B <- 1.4



uni_hrs_rr <- CHRs.rr %>%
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

  # create ORs
  mutate(TE = exp(TE)) %>%

  #  large OR truncated
  mutate(TE = case_when(TE > 10 ~ 10,
                        TRUE ~ TE))


# subset for plots
uni_hrs_rr <-  uni_hrs_rr %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' )

# *2 Panel ORs Uni + OR Meta ---------------------------------------------------

# create breaks
min_p <- min(uni_hrs_rr$pv)
1/min_p
max(uni_hrs_rr$point.size.sig[uni_hrs_rr$point.size.sig >0 ])

cut_p <- seq(from =  0.0003, to = .05, by = .01)
cut_scale <- rev(1/cut_p)


# ** Univariable ORs ---------------------------------------------------
uni_data <- uni_hrs_rr # %>% filter(Tumor != 'Kidney' ) # Uncomment for full-only panels
meta_data <- meta_hrs_rr %>%
  filter(Tumor != 'All cancer types' ) # %>%  filter(Tumor != 'Kidney' ) # Uncomment for full-only panels

meta_data_allcancers_orr <- meta_hrs_rr %>%
  filter(Tumor == 'All cancer types' ) %>%
  mutate(outcome = 'ORR')

uni_hrs_rr_plot <- uni_data %>%
  #  mutate(Measure='ORR: Center-specific log(OR)') %>%
  mutate(analysis='Individual Study OR')  %>%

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

  facet_grid(Tumor~analysis) +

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

  ylim(0, 11)
  # theme(legend.position = "bottom")

uni_hrs_rr_plot




# ** Meta Analysis ORs ---------------------------------------------------

l <- levels(as.factor(uni_data$Tumor))
meta_data$Tumor<- as.factor(meta_data$Tumor)
ml <- levels(meta_data$Tumor)
levels(meta_data$Tumor) <- c(ml, setdiff(l, ml))
l


meta_data$Tumor <- fct_relevel(meta_data$Tumor, "Bladder",
                               "Kidney",
                               "Lung",
                               "Melanoma","Ureteral")

meta_hrs_rr_plot <- meta_data %>%
  mutate(analysis='Meta-Analysis Overall OR')  %>%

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
  ylim(0, 11) +

  theme_classic() +
  theme(strip.text.y = element_blank()) +
  theme(legend.position = "none") +

  ylab('OR') +
  geom_hline(yintercept = 1, alpha = 0.3) +


  scale_x_continuous(breaks = 0:35) +
  xlab("Cutoff")

meta_hrs_rr_plot

#ggsave(rr_meta_p, file = here::here("outputs", "rr_meta_p.png"))



# ** Join rr Plots -----------------------------------------------------------


(rr_all <- gridExtra::grid.arrange( meta_hrs_rr_plot + theme(plot.margin = unit(c(0,0,0,0.5), "cm")),
                                   uni_hrs_rr_plot + theme(plot.margin = unit(c(0,0,0,0), "cm")),
                                   ncol = 2, widths = c(1,1.3) ) )


ggsave(rr_all, width = 14, height = 8, filename = here::here("outputs", "ORR_fullonly_2_panel_HR_2024-01-25.pdf"))

# do sparse and partial
