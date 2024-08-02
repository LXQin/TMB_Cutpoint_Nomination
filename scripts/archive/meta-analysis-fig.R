library(tidyverse)
library(patchwork)
library(ggh4x)

#source(here::here("scripts", "generate-results-dfs.R"))

os_dat <- RMA.pvals.os %>%
  mutate(analysis = "Overall Survival (HR)")

pfs_dat <- RMA.pvals.pfs %>%
  mutate(analysis = "Progression-free Survival (HR)")

rr_dat <- RMA.pvals.rr %>%
  mutate(analysis = "Clinical Benefit Rate (OR)")

all <- os_dat %>%
  bind_rows(pfs_dat) %>%
  bind_rows(rr_dat)


all <- all %>%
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
             (pv <= 0.001) ~ "p > 0.0001 & ≤ 0.001",
             (pv <= 0.01) ~ "p > 0.001 & ≤ 0.01",
             (pv <= 0.05) ~ "p > 0.01 & ≤ 0.05",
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



names(all)

# Relevel -----------------------------------------------------------------


all$Tumor <- fct_relevel(all$Tumor, "Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney")


all$point.size.IJ <- fct_relevel(all$point.size.IJ,
                                 "p ≤ 0.0001",
                                 "p > 0.0001 & ≤ 0.001",
                                 "p > 0.001 & ≤ 0.01",
                                 "p > 0.01 & ≤ 0.05",
                                 "p > 0.05")

all$point.size.IJ <- fct_rev(all$point.size.IJ)


all <- all %>%
  mutate(studlab = fct_recode(
    studlab,
    `Miao, D #1` = "Miao.1",
    `Miao, D #2` = "Miao.2",
    `Rizvi, NA` = "Rizvi.15",
    `Rizvi, H` = "Rizvi.18",
    `Van Allen` = "Van_Allen"
  ))



# Patchwork --------------------------------------------------------------------



# * PFS ----------------------------------------------------------------------


dat <- all %>%
  filter(analysis == "Progression-free Survival (HR)")

pfs_m <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = TE)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig)
               #  size = point.size.nonsig)
             , color = "black",
             fill = "grey16", size = 2) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ), color = "black",
             fill = "grey16") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ ., drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = FALSE) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 4))  +
  theme(strip.text.y = element_blank()) +
  ggtitle("Progression-Free Survival")

pfs_m


# * OS ---------------------------------------------------------------------

dat <- all %>%
  filter(analysis == "Overall Survival (HR)")


os_m <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = TE)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig),
              #   size = point.size.nonsig),
             color = "black",
             fill = "grey16", size = 2) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ), color = "black",
             fill = "grey16") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ ., drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = FALSE) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 3))  +
  theme(strip.text.y = element_blank())  +
  ggtitle("Overall Survival")

os_m


# * RR ----------------------------------------------------------------------

dat <- all %>%
  filter(analysis == "Clinical Benefit Rate (OR)")

rr_m <- ggplot(dat) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = TE)) +

  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig),
                # size = point.size.nonsig
                 color = "black",
             fill = "grey16", size = 2) +


  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ), color = "black",
             fill = "grey16") +
  guides(alpha = "none") +

  facet_grid(Tumor ~ ., drop = FALSE) +

  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(1, 21), guide = FALSE) +

  theme(axis.text.x = element_text(angle=90))+

  theme_classic(base_size = 14) +
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(0, 11))  +
  ggtitle("Clinical Benefit Rate")

rr_m




# * Put Together --------------------------------------------------------------
library(patchwork)

os + pfs + rr + plot_layout(guides = 'collect')

# ggsave(here::here("outputs", "outputs_2024-06-23", "meta-fig-3.png"),
#        height = 8, width = 15)



# * Put With Individual Studies  --------------------------------------------------------------

(pfs + pfs_m ) +
  plot_layout(nrow = 1,guides = 'collect')

all_os <- wrap_elements((os + os_m) +
                          plot_annotation('Overall Survival') +
                          plot_layout(nrow = 1,guides = 'collect'))

all_pfs <- wrap_elements(
  (pfs + pfs_m ) +
  plot_annotation('Progression-free Survival') +
  plot_layout(nrow = 1,guides = 'collect'))


all_rr <-  wrap_elements((rr + rr_m) +
  plot_annotation('Clinical Benefit Rate') +
  plot_layout(nrow = 1,guides = 'collect'))


all_os + all_pfs + all_rr +
  plot_layout(nrow = 1,guides = 'collect')


ggsave(here::here("outputs", "outputs_2024-07-01", "all-fig-3.png"),
       height = 8, width = 15)

