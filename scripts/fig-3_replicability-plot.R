library(ggrepel)
library(ggtext)
library(tidyverse)

# source(here::here("scripts", "generate-results-dfs.R"))
# source(here::here("scripts", "paper-stats_2024-07-09.R"))

# `number.studies` is from `generate-results-df.R` and is the number of studies that result from `metagen()` as `k`
create_m_data <- function(
    df_rep = replica_analysis.os,
    df_other = CHRs.os,
    df_n = os_n) {

  # PFS ---------------------------------------------------------------------
  df_res <- df_other %>%
    left_join(df_rep) %>%
    filter(Tumor != "All cancer types") %>%
    # pfs_n is generated in paper-stats.R script and is total number of included studies for each tumor (n > 19)
    left_join(df_n, by = "Tumor")

  # Old Metric ---------------------------------------------------------------
  df_old_res <- df_res %>%

    # >= 20 n to be eligible
    rename("n_eligible_studies" = n_studies_total,
           "n_included_studies_at_cutpoint" = number.studies) %>%

    # `number.studies` (now called `n_included_studies_at_cutpoint`) is generated in the `generate-results-dfs.R` script and is non-NA HRs/ORs (meta$k)
    mutate(m = ( u_max_L/n_included_studies_at_cutpoint + log(n_included_studies_at_cutpoint/n_eligible_studies))) %>%
    # Replicability only exists when at least 2 studies replicate.
    mutate(m = replace(m, u_max_L < 2 , 0)) %>%
    pivot_longer(cols = c('m','u_max_L','n_included_studies_at_cutpoint'), names_to = 'Metric', values_to = 'value')


  # PFS New Metric (added 2026-02-10)---------------------------------------------

  df_new_res <- df_res %>%
    rename(
      "u_max_L" = u_max_L,
      "J0" = n_studies_total,         # total eligible studies (J0)
      "J"  = number.studies           # analyzable at cutoff (J)
    )

  # 2) Build a lookup tabl- one B_adaptive per unique J0
  B_lookup <- df_new_res %>%
    distinct(J0) %>%
    mutate(
      B_adaptive = vapply(J0, function(J0i) {
        if (is.na(J0i) || J0i < 2) return(NA_real_)
        Js <- 2:J0i
        aj0 <- max((1 / Js)/ (log(J0i / Js) + (J0i / Js)))
        bj0 <- min((2 / Js) / (log(J0i / Js) + (J0i / Js)))
        (aj0 + bj0) / 2                   # B(J0) = (a + b)/2
      }, numeric(1))
    )

  df_new_res <- df_new_res %>%
    left_join(B_lookup, by = "J0") %>%
    mutate(

      # penalty bracket (only defined when J > 0)
       g = if_else(J > 0, log(J0 / J) + (J0 / J), NA_real_),

      # define B (default or adaptive)
      B_default = 1,

      penalty_adaptive = B_adaptive * g,
      penalty_default = B_default * log (J/J0),
   #   penalty_default = B_default * g,

      # adjusted metric
      m_adaptive = (u_max_L / J) - penalty_adaptive,
      m_default = case_when(
        u_max_L >= 2 ~ ((u_max_L / J) - penalty_default),
        u_max_L < 2 ~ 0
      ))

 # return(df_new_res)
  # Long format
  df_new_res_default <- df_new_res %>%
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

  df_new_res_adapt <- df_new_res %>%
    dplyr::select(-contains("penalty"),
                  -all_of("g"),
                  -contains("B_"),
                  -m_default) %>%
    rename("n_eligible_studies" = J0,
           "n_included_studies_at_cutpoint" = J,
           "m" = m_adaptive) %>%
  #  mutate(m = replace(m, u_max_L < 2 , 0)) %>%
    pivot_longer(cols = c( "m",
                           "u_max_L", "n_included_studies_at_cutpoint"),
                 names_to = "Metric",
                 values_to = "value")

  return(list(df_new_res_default = df_new_res_default,
              df_new_res_adapt = df_new_res_adapt))

}

cutoff.data.pfs.all <- create_m_data(
  df_rep = replica_analysis.pfs,
  df_other = CHRs.pfs,
  df_n = pfs_n)


cutoff.data.os.all <- create_m_data(
  df_rep = replica_analysis.os,
  df_other = CHRs.os,
  df_n = os_n)


cutoff.data.rr.all <- create_m_data(
  df_rep = replica_analysis.rr,
  df_other = CHRs.rr,
  df_n = os_n)


# enter penalty version here ------------------------------------------
#cutoff.data.pfs <- cutoff.data.pfs.all$df_new_res_default
cutoff.data.pfs <- cutoff.data.pfs.all$df_new_res_adapt

#cutoff.data.os <- cutoff.data.os.all$df_new_res_default
cutoff.data.os <- cutoff.data.os.all$df_new_res_adapt

#cutoff.data.rr <- cutoff.data.rr.all$df_new_res_default
cutoff.data.rr <- cutoff.data.rr.all$df_new_res_adapt

# Combine All  ------------------------------------------------------------

cpfs <- cutoff.data.pfs %>%
  mutate(endpoint = "Progression-free Survival (HR)")

cos <- cutoff.data.os %>%
  mutate(endpoint = "Overall Survival (HR)")

crr <- cutoff.data.rr %>%
  mutate(endpoint = "Objective Response (OR)")


call <- cpfs %>%
  bind_rows(cos)%>%
  bind_rows(crr)

m_dat <- call

m_dat <- m_dat %>%
  dplyr::select(Tumor, cutpoint,
                r_value_L,
                n_eligible_studies,
                Metric, value, endpoint) %>%
  distinct()

m_dat <- m_dat %>%
  pivot_wider(names_from = c("Metric"), values_from = "value")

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
                              "Objective Response (OR)"

)

# Plot --------------------------------------------------------------------


#Create a data frame with the faceting variables
# and some dummy data (that will be overwritten)
tp <- unique(m_dat[,c('Tumor','endpoint')])

tp$cutpoint <- tp$m <- 1


# Get Data Frame of Maximums -----

max_val <- m_dat %>%
  filter(u_max_L >= 2) %>%  # only replicable cutoffs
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
               Tumor %in% c(
            
                            "Bladder", "Ureteral", "Kidney") ~ NA_character_,
             endpoint == "Objective Response (OR)"  &
               Tumor %in% c( "Ureteral", "Kidney") ~ NA_character_,

            #  endpoint == "Overall Survival (HR)"  &
            #    Tumor %in% c("Lung", "Ureteral", "Kidney") ~ NA_character_,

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

  # scale for default penalty
  # ylim(c(-.1, 1.5)) +
  # scale_y_continuous(breaks = c(0, .2, .4, .6, .8, 1.0)) +

  # scale for adaptive penalty
   ylim(c(-1, 1)) +
 # scale_y_continuous(breaks = c(0, .2, .4, .6, .8, 1.0)) +

  # cannot be established --
  # geom_rect(data = filter(tp, endpoint == 'Progression-free Survival (HR)',
  #                         Tumor %in% c(
  #                           "Melanoma",
  #                           "Lung")),
  #           fill = "skyblue", xmin = -Inf,xmax = Inf,
  #           ymin = -Inf,ymax = Inf,alpha = 0.2) +


  # geom_rect(data = filter(tp, endpoint == 'Overall Survival (HR)',
  #                         Tumor %in% c( "Ureteral", "Lung", "Kidney")),
  #           fill = "skyblue", xmin = -Inf,xmax = Inf,
  #           ymin = -Inf,ymax = Inf,alpha = 0.2) +


  # geom_rect(data = filter(tp, endpoint == 'Response (ORR)',
  #                         Tumor %in% c( "Bladder")),
  #           fill = "skyblue", xmin = -Inf,xmax = Inf,
  #           ymin = -Inf,ymax = Inf,alpha = 0.2) +


  geom_rect(data = filter(tp, endpoint == 'Progression-free Survival (HR)',
                          Tumor %in% c( "Bladder", "Ureteral", "Kidney")),
            fill = "grey4", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.3) +

  geom_rect(data = filter(tp, endpoint == "Objective Response (OR)",
                          Tumor %in% c( "Ureteral", "Kidney")),
            fill = "grey4", xmin = -Inf,xmax = Inf,#
            ymin = -Inf,ymax = Inf,alpha = 0.3) +
  
  scale_x_continuous(breaks = 0:20) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(size=12))
# theme(panel.border = element_rect(color="black", fill=NA, linewidth = .5))


m

#
# ggsave(plot = m,
#        filename = here::here("outputs", folder, "mstat-fig-default-penalty.png"),
#        height =15, width = 11)

ggsave(plot = m,
       filename = here::here("outputs", folder, "fig3-mstat-fig-adaptive-penalty.png"),
       height =15, width = 11)



# Write Results Data to CSV -----------------------------------------------

write_csv(m_dat, here::here("outputs", folder, "replicability-results.csv"))

m_dat_exp <- m_dat %>%
  group_by(Tumor, endpoint) %>%
  arrange(cutpoint,.by_group = TRUE)

m_dat_exp %>% flyCSV::flyCSV()
