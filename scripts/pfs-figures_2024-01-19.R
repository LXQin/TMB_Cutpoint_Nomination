library(tidyverse)
library(patchwork)

#source(here::here("scripts", "generate-results-dfs.R"))

# PFS ----------------------------------------------------------------------


# * Prep Data  ---------------------------------------------------

# Meta-analysis HRs
meta_hrs_pfs <- RMA.pvals.pfs %>%
  filter(Tumor != 'All cancer types' ) %>%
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
uni_data <- uni_hrs_pfs
meta_data <- meta_hrs_pfs

uni_hrs_pfs_plot <- uni_data %>%
  #  mutate(Measure='OS: Center-specific log(HR)') %>%
  ggplot(.) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.7) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +
  geom_point(data = filter(uni_data, point.sig == "significant"),
             aes(x = cutpoint,
                 y = TE,
                 fill = studlab,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.sig
             ), color = "black", show.legend = FALSE) +

  geom_point(data = filter(uni_data, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 fill = studlab,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.nonsig
             ), color = "black", show.legend = FALSE) +

  facet_grid(rows = "Tumor") +

  scale_x_continuous(breaks = 0:35) +

  xlab('Cutoff') +
  ylab("HRs") +

  scale_size_continuous(breaks = cut_scale, labels = rev(cut_p), range = c(.6, 6)) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(22, 21)) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic()+
  labs(color="Study", shape = "", linetype = "", size = "p-values (< .05)", alpha = "") +
  theme(strip.text.y = element_blank()) +

  ylim(0, 3) +
  theme(legend.position = "bottom")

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

  # line ---
  ggplot(aes(x = cutpoint, y = TE)) +

  geom_line(data = meta_data,
            aes(x = cutpoint,
                y = TE,
                linetype = "MA Random Effect"),
            color = "black", size = 1) +

  scale_linetype_manual(values = "dashed") +

  # point ---
  geom_point(data = filter(meta_data, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.nonsig), color = "black",
             fill = "grey16") +

  # point ---
  geom_point(data = filter(meta_data, point.sig == "significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.sig), color = "black",
             fill = "grey16") +

  facet_grid(rows = "Tumor", drop=FALSE) +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(22, 21)) +
  scale_size_continuous(breaks = cut_scale, labels = rev(cut_p), range = c(.6, 6)) +

  labs(color="Study", shape = "", linetype = "", size = "p-values (< .05)", alpha = "") +
  theme(strip.text.y = element_blank()) +
  ylim(0, 3) +

  theme_classic() +
  #  theme(legend.position = "left") +

  ylab("Meta-analysis HR") +
  geom_hline(yintercept = 1) +


  scale_x_continuous(breaks = 0:35) +
  xlab("Cutoff")

meta_hrs_pfs_plot

#ggsave(os_meta_p, file = here::here("outputs", "os_meta_p.png"))



# ** Join OS Plots -----------------------------------------------------------


os_all <- (uni_hrs_pfs_plot +
             meta_hrs_pfs_plot) +

  #  plot_layout(guides = "collect") +
  plot_annotation(
    caption = '* HR was truncated at 3'
  )
os_all


ggsave(os_all, width = 11, height = 8, filename = here::here("outputs", "pfs_2_panel_HR_2024-01-19.png"))


