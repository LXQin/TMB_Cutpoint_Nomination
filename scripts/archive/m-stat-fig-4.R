library(tidyverse)
library(patchwork)
library(ggh4x)

#source(here::here("scripts", "generate-results-dfs.R"))

# Remove Studies ----------------------------------------------------------

# THIS HAS TOTALS TO CHECK OMITTED
check_endpoint_totals <- study.dat.all %>%
  filter(Tumor != "All cancer types") %>%
  group_by(study, Tumor) %>%
  summarise(
    n = n(),
    n_pfs = sum(!is.na(pfs)),
    n_pfs_event = sum(pfs, na.rm = TRUE),
    n_os = sum(!is.na(os)),
    n_os_event = sum(os, na.rm = TRUE),
    n_rr = sum(!is.na(rr)),
    n_rr_event = sum(rr, na.rm = TRUE),

  ) %>% arrange(Tumor)


# Remove Studies < 20 data points -----------------------------------------


pfs_remove <- check_endpoint_totals %>%
  filter(n_pfs < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor))

os_remove <- check_endpoint_totals %>%
  filter(n_os < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor))

rr_remove <- check_endpoint_totals %>%
  filter(n_rr < 20) %>%
  mutate(for_removal = paste0(study, "_", Tumor))


# Prep Individual Studies Data -------------------------------------------------

# * OS ---
os_dat_rep <- CHRs.os %>%
  left_join(replica_analysis.os) %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor)) %>%
  mutate(analysis = "Overall Survival (HR)")

# Jung already removed
check <- os_dat_rep %>%
  dplyr::filter(for_removal %in% os_remove$for_removal) %>%
  dplyr::select(for_removal) %>% distinct()

check

os_dat_rep <- os_dat_rep %>%
  dplyr::filter(!(for_removal %in% os_remove$for_removal))

table(os_dat_rep$study_author)
table(os_dat_rep$study_author, os_dat_rep$Tumor)

# * PFS ---
pfs_dat_rep <- CHRs.pfs %>%
  left_join(replica_analysis.pfs) %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor)) %>%
  mutate(analysis = "Progression-free Survival (HR)")

check <- pfs_dat_rep %>%
  dplyr::filter(for_removal %in% pfs_remove$for_removal) %>%
  dplyr::select(for_removal) %>% distinct()

check

pfs_dat_rep <- pfs_dat_rep %>%
  dplyr::filter(!(for_removal %in% pfs_remove$for_removal))

table(pfs_dat_rep$study_author)
table(pfs_dat_rep$study_author, pfs_dat_rep$Tumor)

# * RR ---
rr_dat_rep <- CHRs.rr %>%
  left_join(replica_analysis.rr) %>%
  filter(Tumor != 'All cancer types') %>%
  mutate(study_author = studlab) %>%
  mutate(for_removal = paste0(study_author, "_", Tumor))%>%
  mutate(analysis = "Clinical Benefit Rate (OR)")

check <- rr_dat_rep %>%
  dplyr::filter(for_removal %in% rr_remove$for_removal) %>%
  dplyr::select(for_removal) %>% distinct()

check


rr_dat_rep <- rr_dat_rep %>%
  dplyr::filter(!(for_removal %in% rr_remove$for_removal))

table(rr_dat_rep$study_author)
table(rr_dat_rep$study_author, rr_dat_rep$Tumor)


# Bind All ----------------------------------------------------------------


all <- os_dat_rep %>%
  bind_rows(pfs_dat_rep) %>%
  bind_rows(rr_dat_rep)


# Summarize Metrics -------------------------------------------------------


all <- all %>%

  group_by(Tumor, cutpoint, u_max_L , r_value_L , number.studies, analysis) %>%
  summarise(number.studies.total=n()) %>%
#  mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>%
  mutate(nsk = number.studies) %>%

  mutate(m = ( u_max_L/number.studies + log(nsk/number.studies.total)  ) ) %>%
  # HERE
  mutate(m = replace(m, u_max_L < 2 , 0)) %>%
 # mutate(m = replace(m, u_max_L == 0 , 0)) %>%

  pivot_longer(cols = c('m','u_max_L','number.studies' ),
               names_to = 'Metric', values_to = 'value')



# Relevel -----------------------------------------------------------------


all$Tumor <- fct_relevel(all$Tumor, "Melanoma",
                         "Lung",
                         "Bladder",
                         "Ureteral",
                         "Kidney")



all$analysis <- fct_relevel(all$analysis,
                            "Overall Survival (HR)", "Progression-free Survival (HR)",
                            "Clinical Benefit Rate (OR)"

                            )

# Plot --------------------------------------------------------------------


#Create a data frame with the faceting variables
# and some dummy data (that will be overwritten)
tp <- unique(all[,c('Tumor','analysis')])
tp$cutpoint <- tp$value <- 1

m_dat <- all %>%
  filter(Metric=='m')

# Get Data Frame of Maximums -----
max_val <- m_dat %>%
  group_by(Tumor, analysis) %>%
  slice_max(value, with_ties = TRUE)  %>%
  slice_max(cutpoint) %>%
  dplyr::select(Tumor, max_cut = cutpoint, analysis, value, r_value_L) %>%
  mutate(max_label = glue::glue("c = {max_cut} \n u_adj = {round(value, 2)} \n r = {round(r_value_L, 3)}")) %>%
  mutate(max_label = case_when(is.na(value) ~ NA_character_,
                               TRUE ~ max_label))

m_stat_figure <- m_dat %>%
  left_join(max_val) %>%
  mutate(max_label = case_when(
    cutpoint == max_cut ~ max_label,
    TRUE ~ NA_character_
  )) %>%
  mutate(max_label =
           case_when(
             analysis == "Progression-free Survival (HR)" ~ NA_character_,
             analysis == "Clinical Benefit Rate (OR)"  &
               Tumor %in% c("Bladder", "Ureteral", "Kidney") ~ NA_character_,
             analysis == "Overall Survival (HR)"  &
               Tumor %in% c("Lung", "Ureteral", "Kidney") ~ NA_character_,

             TRUE ~ max_label))


library(ggrepel)
m <- m_stat_figure %>%
#  mutate(Tumor = factor(Tumor, levels = c('Melanoma', 'Lung', 'Bladder'))) %>%
  ggplot(.,
         aes(x = cutpoint, y = value)) +
  geom_line(color = "navy") +
  geom_point(size=1.5, color = "navy", fill = "navy") +
  # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+

  ggrepel::geom_text_repel(data = filter(m_stat_figure, !is.na(max_label)),
                           aes(label = max_label), parse = FALSE,
                           arrow = arrow(length = unit(0.02, "npc")),
                           min.segment.length = 0,
                           force_pull =-10, nudge_y = .3,
                           point.padding = 0.5,
                           nudge_x = 5, size = 3,
                           label.padding = 0
                         ) +
  facet_grid(Tumor ~ analysis, drop = FALSE) +
  # scale_x_continuous(breaks = 0:35)+
  # ylab(expression(frac(u,J) + log(frac(J,J[0])) )) +
  ylab("Replicability Metric Score") +
  xlab("TMB cutoff") +
#  ylab(expression(u[adj]-statistic)) +
  theme_bw(base_size = 14) +
  theme(axis.text.x =  element_text(angle=90)) +
  ylim(c(-.1, 1)) +

  # cannot be established --
  geom_rect(data = filter(tp,analysis == 'Progression-free Survival (HR)',
                        Tumor %in% c( "Melanoma", "Lung")),
         fill = "grey4", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.2) +


  geom_rect(data = filter(tp,analysis == 'Overall Survival (HR)',
                          Tumor %in% c( "Ureteral", "Lung", "Kidney")),
            fill = "grey4", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.2) +



  # insufficient data --
  # geom_rect(data = filter(tp,analysis == 'Overall Survival (HR)',
  #                         Tumor %in% c("Kidney")),
  #           fill = "grey4", xmin = -Inf,xmax = Inf,
  #           ymin = -Inf,ymax = Inf,alpha = 0.3) +


  geom_rect(data = filter(tp,analysis == 'Progression-free Survival (HR)',
                                   Tumor %in% c("Kidney", "Bladder", "Ureteral")),
                                   fill = "grey4", xmin = -Inf,xmax = Inf,
                                   ymin = -Inf,ymax = Inf,alpha = 0.3) +

  geom_rect(data = filter(tp,analysis == 'Clinical Benefit Rate (OR)',
                          Tumor %in% c("Kidney", "Bladder", "Ureteral")),
            fill = "grey4", xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 0.3)

m

# ggsave(here::here("outputs", "outputs_2024-07-08", "m-stat-fig-4.png"),
#        height = 7, width = 8)

