library(tidyverse)
library(patchwork)

#source(here::here("scripts", "generate-results-dfs.R"))
load(here::here("data", paste0("all_all_raw_", Sys.Date(), ".RData")))


os_dat <- RMA.pvals.os %>%
  mutate(analysis = "Overall Survival (HR)")

pfs_dat <- RMA.pvals.pfs %>%
  mutate(analysis = "Progression-free Survival (HR)")

rr_dat <- RMA.pvals.rr %>%
  mutate(analysis = "Objective Response (OR)")

all <- os_dat %>%
  bind_rows(pfs_dat) %>%
  bind_rows(rr_dat)

all <- all %>%
  filter(Tumor == 'All cancer types')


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
  mutate(effect = exp(effect)) %>%
  mutate(TE = effect)
#
#   #  large HR truncated
#   mutate(TE = case_when(
#     (analysis %in% c("Overall Survival (HR)", "Progression-free Survival (HR)") & effect > 3) ~ 3,
#     (analysis %in% c("Clinical Benefit Rate (OR)") & effect > 10) ~ 10,
#
#     TRUE ~ effect))
#%>%
#  filter(Tumor != 'All cancer types')






# Relevel -----------------------------------------------------------------


all$Tumor <- fct_relevel(all$Tumor, "Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney")



all$point.size.IJ <- fct_relevel(all$point.size.IJ,
                                 "p ≤ 0.0001",
                                 "0.0001 < p ≤ 0.001",
                                 "0.001 < p ≤ 0.01",
                                 "0.01 < p ≤ 0.05",
                                 "p > 0.05")

all$point.size.IJ <- fct_rev(all$point.size.IJ)




all$analysis <- fct_relevel(all$analysis,
                        "Overall Survival (HR)",
                        "Progression-free Survival (HR)",
                        "Objective Response (OR)")
                       # "Clinical Benefit Rate (OR)")

# Plot --------------------------------------------------------------------

p <- all %>%

  ggplot(.) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.5) +
  geom_line(aes(x = cutpoint,
                y = log2(TE))) +
  facet_grid( ~ analysis) +

  # Add Points ----------

  # base outline of non sig point
  geom_point(data = filter(all, point.sig == "not significant"),
             aes(x = cutpoint,

                 y = log2(TE),
                 size = point.size.IJ
             ),
             shape = 21,
             color = "black",
             fill = "white",
             show.legend = FALSE) +


  # add alpha fill
  geom_point(data = all,
             aes(x = cutpoint,

                 y = log2(TE),
                 alpha = point.size.IJ,
                 size = point.size.IJ
             ),
             fill = "black",
             color = "black") +


  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(expression("Log"[2]*" Estimate"))+
 # ylim(c(0, 3)) +

 # scale_fill_discrete(guide = "none", drop = FALSE) +
#  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  scale_alpha_manual("p-values",
    breaks =  c("p > 0.05",
                "0.01 < p ≤ 0.05",
                "0.001 < p ≤ 0.01",
                "0.0001 < p ≤ 0.001",
                "p ≤ 0.0001"),
    values = c(0, .5, .6, .7, .95)) +
  scale_size_manual("p-values",
    breaks = c("p > 0.05",
               "0.01 < p ≤ 0.05",
               "0.001 < p ≤ 0.01",
               "0.0001 < p ≤ 0.001",
               "p ≤ 0.0001"),
    values = c(2, 3.5, 4, 5, 5.5)) +
 # scale_shape_manual(values=c(1, 21)) +

  theme_bw(base_size = 14) +
 theme(panel.grid.minor = element_blank(),
       axis.text.x = element_text(angle=90, size = 10))

p

# Save --------------------------------------------------------------------


p2 <- p +
  geom_vline(xintercept = 10, size = .4)

# Patchwork Plot --------------------------------------------------------------------
library(ggplot2)
library(dplyr)
library(patchwork)

# Define y-axis limits for each analysis
ylims <- list(
  analysis1 = c(-3, 3),
  analysis2 = c(-3, 3),
  analysis3 = c(-2, 5)
)


p <- all %>%

  ggplot(.) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.5) +
  geom_line(aes(x = cutpoint,
                y = log2(TE))) +
  facet_grid( ~ analysis) +

  # Add Points ----------

# base outline of non sig point
geom_point(data = filter(all, point.sig == "not significant"),
           aes(x = cutpoint,

               y = log2(TE),
               size = point.size.IJ
           ),
           shape = 21,
           color = "black",
           fill = "white",
           show.legend = FALSE) +


  # add alpha fill
  geom_point(data = all,
             aes(x = cutpoint,

                 y = log2(TE),
                 alpha = point.size.IJ,
                 size = point.size.IJ
             ),
             fill = "black",
             color = "black") +


  scale_x_continuous(breaks = 0:35) +

  xlab('TMB cutoff') +
  ylab(expression("Log"[2]*" Estimate"))+
  # ylim(c(0, 3)) +

  # scale_fill_discrete(guide = "none", drop = FALSE) +
  #  scale_size_discrete(na.translate=FALSE, drop = FALSE) +
  scale_alpha_manual("p-values",
                     breaks =  c("p > 0.05",
                                 "0.01 < p ≤ 0.05",
                                 "0.001 < p ≤ 0.01",
                                 "0.0001 < p ≤ 0.001",
                                 "p ≤ 0.0001"),
                     values = c(0, .5, .6, .7, .95)) +
  scale_size_manual("p-values",
                    breaks = c("p > 0.05",
                               "0.01 < p ≤ 0.05",
                               "0.001 < p ≤ 0.01",
                               "0.0001 < p ≤ 0.001",
                               "p ≤ 0.0001"),
                    values = c(2, 3.5, 4, 5, 5.5)) +
  # scale_shape_manual(values=c(1, 21)) +

  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle=90, size = 10))

p

# Save --------------------------------------------------------------------


p2 <- p +
  geom_vline(xintercept = 10, size = .4)

ggsave(plot = p2,
       filename = here::here("outputs", folder, "fig-4B-rema_log_2025-06-02.png"),
       height = 5, width = 14)


ggsave(plot = p,
       filename = here::here("outputs", folder, "fig-4B-rema_noline.png"),
       height = 5, width = 14)

# p3 <- p +
#   geom_vline(xintercept = 10, size = .4, linetype = "dashed")
#
# ggsave(plot = p3,
#        filename = here::here("outputs", folder, "fig-3-rema_lineat10_v2.png"),
#        height = 5, width = 14)


# p2 <- p +
#   theme(panel.grid = element_blank(),
#         axis.text.x = element_text(angle=90, size = 10))
#
# ggsave(plot = p2,
#        filename = here::here("outputs", folder, "fig-3-rema_no-grid.png"),
#        height = 5, width = 14)
#
#

