library(ggrepel)
library(ggtext)
library(tidyverse)

# source(here::here("scripts", "generate-results-dfs.R"))
# source(here::here("scripts", "paper-stats_2024-07-09.R"))

# `number.studies` is from `generate-results-df.R` and is the number of studies that result from `metagen()` as `k`

# PFS ---------------------------------------------------------------------
cutoff.data.pfs.raw <- CHRs.pfs %>%
  left_join(replica_analysis.pfs) %>%
  filter(Tumor != "All cancer types") %>%
  # pfs_n is generated in paper-stats.R script and is total number of included studies for each tumor (n > 19)
  left_join(pfs_n, by = "Tumor")

# Old Metric ---------------------------------------------------------------
cutoff.data.pfs.old <- cutoff.data.pfs.raw %>%

  # >= 20 n to be eligible
  rename("n_eligible_studies" = n_studies_total,
         "n_included_studies_at_cutpoint" = number.studies) %>%

  # `number.studies` (now called `n_included_studies_at_cutpoint`) is generated in the `generate-results-dfs.R` script and is non-NA HRs/ORs (meta$k)
  mutate(m = ( u_max_L/n_included_studies_at_cutpoint + log(n_included_studies_at_cutpoint/n_eligible_studies))) %>%
  # Replicability only exists when at least 2 studies replicate.
  mutate(m = replace(m, u_max_L < 2 , 0)) %>%
  pivot_longer(cols = c('m','u_max_L','n_included_studies_at_cutpoint'), names_to = 'Metric', values_to = 'value')


# PFS New Metric (added 2026-02-10)---------------------------------------------

cutoff.data.pfs <- cutoff.data.pfs.raw %>%
  rename(
    "u_max_L" = u_max_L,
    "J0" = n_studies_total,         # total eligible studies (J0)
    "J"  = number.studies           # analyzable at cutoff (J)
  )

# 2) Build a lookup tabl- one B_adaptive per unique J0
# This implements:
# a(J0) = max_J (1/J) * {log(J0/J) + J0/J}
# b(J0) = min_J (2/J) * {log(J0/J) + J0/J}
# B(J0) = (a + b)/2
B_lookup <- cutoff.data.pfs %>%
  distinct(J0) %>%
  mutate(
    B_adaptive = vapply(J0, function(J0i) {
      if (is.na(J0i) || J0i < 2) return(NA_real_)
      Js <- 2:J0i
      h  <- log(J0i / Js) + (J0i / Js)
      aj0 <- max((1 / Js) * h)
      bj0 <- min((2 / Js) * h)
      (aj0 + bj0) / 2
    }, numeric(1))
  )

cutoff.data.pfs <- cutoff.data.pfs %>%
  left_join(B_lookup, by = "J0") %>%
  mutate(

    # penalty bracket (only defined when J > 0)
    g = if_else(J > 0, log(J0 / J) + (J0 / J), NA_real_),

    # choose B: default ---
    B_default = 1,

    penalty_adaptive = B_adaptive * g,
    penalty_default = B_default * g,

    # adjusted metric
    m_adaptive = (u_max_L / J) - penalty_adaptive,
    m_default = case_when(
      u_max_L >= 2 ~ ((u_max_L / J) - penalty_default),
      u_max_L < 2 ~ 0
  ))

# If you want the long format like before:
cutoff.data.pfs.default <- cutoff.data.pfs %>%
  dplyr::select(-contains("penalty"),
                -all_of("g"),
                -contains("B_"),
                -m_adaptive) %>%
  rename("n_eligible_studies" = J0,
         "n_included_studies_at_cutpoint" = J,
         "m" = m_default) %>%
  pivot_longer(cols = c( "m",
                        "u_max_L", "n_included_studies_at_cutpoint"),
               names_to = "Metric",
               values_to = "value")

cutoff.data.pfs.adaptive <- cutoff.data.pfs %>%
  dplyr::select(-contains("penalty"),
                -all_of("g"),
                -contains("B_"),
                -m_default) %>%
  rename("n_eligible_studies" = J0,
         "n_included_studies_at_cutpoint" = J,
         "m" = m_adaptive) %>%
  mutate(m = replace(m, u_max_L < 2 , 0)) %>%
  pivot_longer(cols = c( "m",
                         "u_max_L", "n_included_studies_at_cutpoint"),
               names_to = "Metric",
               values_to = "value")


cutoff.data.pfs <- cutoff.data.pfs.new


# Response Rate -----------------------------------------------------------

## Response: Replicability analysis metrics ($m$ and $u_{max}^L$ ) vs cutpoint
cutoff.data.rr <- CHRs.rr %>%
  left_join(replica_analysis.rr) %>%
  filter(Tumor != 'All cancer types')
  # group_by(Tumor, cutpoint ,u_max_L ,r_value_L , n_included_studies_at_cutpoint) %>%
  # summarise(number.studies.total=n()) %>%
  # mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>% #NA?

cutoff.data.rr <- cutoff.data.rr %>%
  left_join(rr_n, by = "Tumor") %>%

  # >= 20 n to be eligible
  rename("n_eligible_studies" = n_studies_total,
         "n_included_studies_at_cutpoint" = number.studies) %>%

  mutate(m = ( u_max_L/n_included_studies_at_cutpoint + log(n_included_studies_at_cutpoint/n_eligible_studies)  ) ) %>%
  mutate(m = replace(m, u_max_L < 2 , 0)) %>%
  pivot_longer(cols = c('m','u_max_L','n_included_studies_at_cutpoint' ),
               names_to = 'Metric', values_to = 'value')




# OS ----------------------------------------------------------------------



### Next we plot the values of metrics $m$ and $u_{max}^{L}$ vs. the cut-off.
## OS: Replicability analysis metrics ($m$ and $u_{max}^L$ ) vs cutpoint

cutoff.data.os <- CHRs.os %>%

  #combine univariable with rep analysis
  left_join(replica_analysis.os) %>% # left_join(int.pvs) %>% left_join(RMA.pvals, by = c("Tumor", "cutpoint")) %>%
  filter(Tumor != 'All cancer types')


cutoff.data.os <- cutoff.data.os %>%
  left_join(os_n, by = "Tumor") %>%

  # >= 20 n to be eligible
  rename("n_eligible_studies" = n_studies_total,
         "n_included_studies_at_cutpoint" = number.studies) %>%

  mutate(m = ( u_max_L/n_included_studies_at_cutpoint + log(n_included_studies_at_cutpoint/n_eligible_studies)  ) ) %>%
  mutate(m = replace(m, u_max_L < 2 , 0)) %>% #NA?
  pivot_longer(cols = c('m','u_max_L','n_included_studies_at_cutpoint' ), names_to = 'Metric', values_to = 'value')




# Combine All  ------------------------------------------------------------

cpfs <- cutoff.data.pfs %>%
  mutate(endpoint = "Progression-free Survival (HR)")

cos <- cutoff.data.os %>%
  mutate(endpoint = "Overall Survival (HR)")

crr <- cutoff.data.rr %>%
  mutate(endpoint = "Clinical Benefit Rate (OR)")

call <- cpfs %>%
  bind_rows(cos) %>%
  bind_rows(crr)
#%>%
 # filter(Tumor != "Kidney")

m_dat <- call
#%>%
#  filter(Metric=='m')

m_dat <- m_dat %>%
  dplyr::select(Tumor, cutpoint, r_value_L, n_eligible_studies,
                #nsk,
                Metric, value, endpoint) %>%
  distinct()

m_dat <- m_dat %>%
  pivot_wider(names_from = c("Metric"), values_from = "value")

# m_stat_figure <- m_dat %>%
#   mutate(Tumor = factor(Tumor, levels = c('Melanoma', 'Lung', 'Bladder','Ureteral')),
#          endpoint = replace(endpoint, endpoint == "Response Rate", 'ORR')) %>%
#   ggplot(.,
#          aes(x = cutpoint, y = value)) +
#   geom_line() + geom_point(size=1) +
#   # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+
#   facet_grid(rows = vars(Tumor), cols = vars(endpoint)) +
#   # scale_x_continuous(breaks = 0:35)+
#   # ylab(expression(frac(u,J) + log(frac(J,J[0])) )) +
#   # ylab(expression(u[adj]-statistic)) +
#   ylab('Metric Score') +
#   ylim(c(0, 1)) +
#   theme(axis.text.x =  element_text(angle=90)) + theme_bw()
#
# m_stat_figure
#
# ggsave(m_stat_figure , width = 5, height = 4, filename = here::here("outputs", "m_stat_combined_2024-01-25.pdf"))
# ggsave(m_stat_figure , width = 5, height = 4, filename = here::here("outputs", "figS2.pdf"))




# Relevel -----------------------------------------------------------------


m_dat$Tumor <- fct_relevel(m_dat$Tumor,
                           "Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney")



m_dat$endpoint <- fct_relevel(m_dat$endpoint,
                            "Overall Survival (HR)",
                            "Progression-free Survival (HR)",
                            "Clinical Benefit Rate (OR)"

)

# Plot --------------------------------------------------------------------


#Create a data frame with the faceting variables
# and some dummy data (that will be overwritten)
tp <- unique(m_dat[,c('Tumor','endpoint')])

tp$cutpoint <- tp$m <- 1


# Get Data Frame of Maximums -----
#
# max_val <- m_dat %>%
#   group_by(Tumor, endpoint) %>%
#   slice_max(value, with_ties = TRUE)  %>%
#   slice_max(cutpoint) %>%
#   dplyr::select(Tumor, max_cut = cutpoint, endpoint, value, r_value_L) %>%
#   mutate(max_label = paste0("atop('c = ", max_cut, "',",
#                             "u[adj] == ", round(value, 2), ",",
#                             "'r == ", round(r_value_L, 3), "')")) %>%
#
#   mutate(max_label = case_when(is.na(value) ~ NA_character_,
#                                TRUE ~ max_label)) %>%
#   unique()

max_val <- m_dat %>%
  group_by(Tumor, endpoint) %>%
  slice_max(m, with_ties = TRUE)  %>%
  slice_max(cutpoint) %>%
  mutate(max_cut = cutpoint) %>%
  mutate(max_label = paste0("bold(atop(tilde(c) == ", max_cut, ", ",
                            "atop(u[adj] ( ", max_cut," )==", " ", round(m, 2), ", ",
                            "r^{frac(", u_max_L, ",", n_included_studies_at_cutpoint, ")} == ", round(r_value_L, 4), ") ))" )) %>%

  mutate(max_label = case_when(is.na(m) ~ NA_character_,
                               TRUE ~ max_label)) %>%
  dplyr::select(Tumor, max_cut, endpoint, m, r_value_L, max_label) %>%
  unique()


m_stat_figure <- m_dat %>%
  left_join(max_val) %>%
  mutate(max_label = case_when(
    cutpoint == max_cut ~ max_label,
    TRUE ~ NA_character_
  )) %>%
  mutate(max_label =
           case_when(
             endpoint == "Progression-free Survival (HR)" &
               Tumor %in% c("Lung",
                            "Melanoma",
                            "Bladder", "Ureteral", "Kidney") ~ NA_character_,
             endpoint == "Clinical Benefit Rate (OR)"  &
               Tumor %in% c("Bladder", "Ureteral", "Kidney") ~ NA_character_,
             endpoint == "Overall Survival (HR)"  &
               Tumor %in% c("Lung", "Ureteral", "Kidney") ~ NA_character_,

             TRUE ~ max_label))



m_stat_figure$Tumor <- fct_relevel(m_stat_figure$Tumor,
                           "Melanoma",
                           "Lung",
                           "Bladder",
                           "Ureteral",
                           "Kidney")

m <- m_stat_figure %>%
  #  mutate(Tumor = factor(Tumor, levels = c('Melanoma', 'Lung', 'Bladder'))) %>%
  ggplot(.,
         aes(x = cutpoint, y = m)) +
  geom_line(color = "navy") +
  geom_point(size=1.5, color = "navy", fill = "navy") +
  # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+

  ggrepel::geom_label_repel(data = filter(m_stat_figure, !is.na(max_label)),
                           aes(label = max_label),
                           arrow = arrow(length = unit(0.02, "npc")),
                           min.segment.length = 0,
                           force_pull = -.5,
                           nudge_y = .29,
                          max.overlaps = Inf,
                            force = 3,
                           point.padding = 1,
                           box.padding = 1,
                           nudge_x = 2,

                         size = 8,
                         alpha = .7,
                         #  label.padding = ,
                           parse = TRUE
  ) +
  coord_cartesian(clip = "off") +
  facet_grid(Tumor ~ endpoint, drop = FALSE) +

  ylab(bquote("Replicability Metric u("~tilde(c)~")")) +
  ylab("Replicability Metric u(c)") +
  xlab("TMB cutoff") +
  #  ylab(expression(u[adj]-statistic)) +
  theme_bw(base_size = 20) +
  theme(axis.text.x =  element_text(angle=90)) +
  ylim(c(-.1, 1.5)) +
  scale_y_continuous(breaks = c(0, .2, .4, .6, .8, 1.0)) +

  # cannot be established --
  geom_rect(data = filter(tp, endpoint == 'Progression-free Survival (HR)',
                          Tumor %in% c(
                            "Melanoma",
                            "Lung")),
            fill = "skyblue", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.2) +


  geom_rect(data = filter(tp, endpoint == 'Overall Survival (HR)',
                          Tumor %in% c( "Ureteral", "Lung", "Kidney")),
            fill = "skyblue", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.2) +


  geom_rect(data = filter(tp, endpoint == 'Clinical Benefit Rate (OR)',
                          Tumor %in% c( "Bladder")),
            fill = "skyblue", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.2) +


  geom_rect(data = filter(tp, endpoint == 'Progression-free Survival (HR)',
                          Tumor %in% c( "Bladder", "Ureteral", "Kidney")),
            fill = "grey4", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.3) +

  geom_rect(data = filter(tp, endpoint == 'Clinical Benefit Rate (OR)',
                          Tumor %in% c( "Ureteral", "Kidney")),
            fill = "grey4", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.3) +
  scale_x_continuous(breaks = 0:20) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(size=12))
#  theme(panel.border = element_rect(color="black", fill=NA, linewidth = .5))


m


ggsave(plot = m,
       filename = here::here("outputs", folder, "fig-5_replicability-cohorts.png"),
       height =15, width = 11)


ggsave(plot = m,
       filename = here::here("outputs", folder, "v2-fig-5_replicability-cohorts.png"),
       height =15, width = 11)

# m2 <- m +
#   theme(panel.grid = element_blank(),
#         axis.text.x = element_text(size=12))
#
# ggsave(plot = m2,
#        filename = here::here("outputs", folder, "fig-4_replicability_no-grid.png"),
#        height =15, width = 11)
#


# Write Results Data to CSV -----------------------------------------------

write_csv(m_dat, here::here("outputs", folder, "replicability-results.csv"))

