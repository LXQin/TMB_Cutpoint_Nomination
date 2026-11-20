# JNCI Figure Export Settings ----------------------------------------------
jnci_folder <- here::here("outputs", "final-paper-figures")
dir.create(jnci_folder, recursive = TRUE, showWarnings = FALSE)
jnci_dpi <- 900

library(ggpubr)
library(scales)
library(tidyverse)
library(gtsummary)

data_date <- "2026-05-31"

load(here::here("data", "studies_ordered_by_n.RData"))
load(here::here("data", paste0("study.dat.all", "_", data_date, ".RData")))
# study_color_map is the single canonical study->color mapping, shared with
# fig-2_3-panels.R, so the same study gets the same color in both figures.
load(here::here("data", "study_color_map.RData"))

folder <- "without-goodman_2026-05-31"

# Prep Data ---------------------------------------------------------------

# TMB ranges per tumor/study:
study.dat.all %>%
  mutate(tmb_cont = as.numeric(tmb_cont)) %>%
  filter(!is.na(time.os)) %>%
  group_by(Tumor, study) %>%
  summarize(Min = min(tmb_cont), Max = max(tmb_cont)) %>%
  knitr::kable(.)
# TMB ranges per tumor:

study.dat.all %>%
  mutate(tmb_cont = as.numeric(tmb_cont)) %>%
  filter(!is.na(time.os)) %>%
  filter(tmb_cont > 0) %>%
  group_by(Tumor) %>%
  summarize(Min = min(tmb_cont), Max = max(tmb_cont)) %>%
  knitr::kable(.)

# Sample sizes per tumor/study
study.dat.all.samplesize <- study.dat.all %>%
  group_by(study, Tumor) %>%
  summarise(n = n()) # %>% mutate(n=n/355)


pl_data <- study.dat.all %>%
  left_join(study.dat.all.samplesize) %>%
  filter(Tumor != 'All cancer types')


# Relevel  ---------------------------------------------------------

pl_data$study %>% table()

pl_data_2 <- pl_data %>%
  mutate(
    study = fct_recode(
      study,
      `Miao, D #1` = "Miao.1",
      `Miao, D #2` = "Miao.2",
      `Rizvi, NA` = "Rizvi.15",
      `Rizvi, H` = "Rizvi.18",
      `Van Allen` = "Van_Allen"
    )
  )

# Match levels by name (not position) so study identities can't get scrambled
# if the alphabetical order of recoded names doesn't match studies_ordered_by_n's
# sample-size-descending order.
study_levels_present <- as.character(studies_ordered_by_n)[
  as.character(studies_ordered_by_n) %in% levels(pl_data_2$study)
]
pl_data_2$study <- factor(pl_data_2$study, levels = study_levels_present)


# relevel tumor type
pl_data_2$Tumor <- fct_relevel(
  pl_data_2$Tumor,
  "Melanoma",
  "Lung",
  "Bladder",
  "Ureteral",
  "Kidney"
)


# Plot --------------------------------------------------------------------

# Boxplot Version --------------------------

# Custom function for y-axis labels
log_labels <- function(x) {
  sapply(x, function(y) {
    log_value <- round(log10(y), 1) # log value
    real_value <- round(y - 1, 1) # actual TMB (y is on the TMB + 1 scale)
    paste(real_value, " [", log_value, "]", sep = "")
  })
}

# Round TMB values to display on the log-scale y-axis; +1 gives their
# position on the TMB+1 scale used by scale_y_log10() below.
nice_tmb_breaks <- c(0, 3, 10, 32, 100)

log_labels(pl_data_2$tmb_cont)

pl_data_2 %>%
  rename("Study" = study) %>%
  ggplot() +
  # geom_hline(yintercept = log10(10), color = 'black', alpha=0.5)+
  geom_boxplot(
    aes(x = n, y = tmb_cont + 1, fill = Study),
    width = 16,
    alpha = .6,
    linewidth = 0.5
  ) +
  #ylim(c(0, 10^3)) +

  # scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x),
  #               labels = trans_format("log10", function(x) round(x, 2))
  #               #,
  #               # labels = trans_format("log10", math_format(10^.x)
  #
  # ) +
  # ylim(c(0,200)) +

  scale_y_log10(
    breaks = nice_tmb_breaks + 1,
    labels = log_labels,
    #  limits = c(0, 100)
  ) +
  scale_fill_manual(values = study_color_map, breaks = study_levels_present) +
  scale_x_continuous(
    expand = c(.01, .01),
    breaks = seq(from = 0, to = 401, by = 50)
  ) +
  facet_grid(Tumor ~ .) +
  # scale_y_log10() +
  # scale_x_log10() +
  ylab(bquote("Tumor Mutational Burden [" ~ Log[10] ~ "(TMB + 1)]")) +

  xlab('Sample Size') +

  theme_bw(base_size = 16) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90)
  )


ggsave(
  here::here("outputs", folder, "UPDATEfig-1-tmb-boxplot-log.png"),
  height = 7,
  width = 9
)

# JNCI export
ggsave(
  plot = last_plot(),
  filename = file.path(jnci_folder, "fig-1.tiff"),
  device = "tiff",
  compression = "lzw",
  dpi = jnci_dpi,
  width = 9,
  height = 7,
  units = "in"
)


# Boxplot Version 2 (Untransformed Scale) -------------------------------------------------------

p <- pl_data_2 %>%
  rename("Study" = study) %>%
  ggplot() +
  # geom_hline(yintercept = log10(10), color = 'black', alpha=0.5)+
  geom_boxplot(
    aes(x = n, y = tmb_cont, fill = Study),
    width = 16,
    alpha = .6,
    linewidth = 0.3
  ) +

  scale_fill_manual(values = study_color_map, breaks = study_levels_present) +
  scale_x_continuous(
    expand = c(.01, .01),
    breaks = seq(from = 0, to = 401, by = 50)
  ) +
  facet_grid(Tumor ~ .) +
  # scale_y_log10() +
  # scale_x_log10() +
  ylab(bquote("Tumor Mutational Burden")) +

  xlab('Sample Size') +

  theme_bw(base_size = 20) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90)
  )
p

ggsave(
  here::here("outputs", folder, "UPDATEfig-1-tmb-boxplot.png"),
  height = 7,
  width = 9
)

ggsave(
  plot = p,
  filename = here::here("outputs", folder, "UPDATEfig-1-tmb-boxplot.png"),
  height = 10,
  width = 9
)

# JNCI export
ggsave(
  plot = p,
  filename = file.path(jnci_folder, "fig-S1.tiff"),
  device = "tiff",
  compression = "lzw",
  dpi = jnci_dpi,
  width = 9,
  height = 10,
  units = "in"
)

p2 <- p +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90))

ggsave(
  plot = p2,
  filename = here::here(
    "outputs",
    folder,
    "UPDATEfig-1-tmb-boxplot_no-grid.png"
  ),
  height = 10,
  width = 9
)

# JNCI export
ggsave(
  plot = p2,
  filename = file.path(jnci_folder, "fig-1_tmb-boxplot_no-grid.tiff"),
  device = "tiff",
  compression = "lzw",
  dpi = jnci_dpi,
  width = 9,
  height = 10,
  units = "in"
)


# Histogram V1 ---------------------------------------------------------------
# Function to plot each tumor type

tumor_type_bar <- function(tumor_type, height = 5, width = 10) {
  pl_data_2 %>%
    filter(Tumor == tumor_type) %>%
    rename("Study" = study) %>%
    ggplot() +
    # geom_hline(yintercept = log10(10), color = 'black', alpha=0.5)+
    geom_histogram(aes(x = tmb_cont, fill = Study), width = 16, alpha = .6) +

    scale_fill_manual(values = study_color_map, breaks = study_levels_present) +
    # scale_x_continuous(expand = c(.01, .01),
    #                    breaks =  seq(from = 0, to = 401, by = 50)) +
    facet_grid(Tumor ~ Study) +
    ylim(c(0, 120)) +
    # scale_y_log10() +
    # scale_x_log10() +
    ylab(bquote("Count")) +

    xlab("") +

    theme_bw(base_size = 16) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 90)
    ) +
    guides(fill = "none")

  #
  #   ggsave(here::here("outputs", folder,
  #                     paste0("fig-1-tmb-hist-", tumor_type, ".png")),
  #          height = height, width = width)
}


mel <- tumor_type_bar("Melanoma")
lung <- tumor_type_bar("Lung")
blad <- tumor_type_bar("Bladder")
uret <- tumor_type_bar("Ureteral")
kid <- tumor_type_bar("Kidney")

library(patchwork)
p <- (mel / lung / blad / uret / kid) +

  xlab("Tumor Mutational Burden")

p
ggsave(
  plot = p,
  filename = here::here(
    "outputs",
    folder,
    paste0("UPDATEfig-1-tmb-hists_v2.png")
  ),
  height = 11,
  width = 11
)

# JNCI export
ggsave(
  plot = p,
  filename = file.path(jnci_folder, "fig-1_tmb-hists_v2.tiff"),
  device = "tiff",
  compression = "lzw",
  dpi = jnci_dpi,
  width = 11,
  height = 11,
  units = "in"
)


# Histogram V2 ------------------------------------------------------------

pl_data_2 %>%
  rename("Study" = study) %>%
  ggplot() +
  # geom_hline(yintercept = log10(10), color = 'black', alpha=0.5)+
  geom_histogram(aes(x = tmb_cont, fill = Study), width = 16, alpha = .6) +

  scale_fill_manual(values = study_color_map, breaks = study_levels_present) +
  # scale_x_continuous(expand = c(.01, .01),
  #                    breaks =  seq(from = 0, to = 401, by = 50)) +
  facet_grid(Study ~ Tumor) +
  # scale_y_log10() +
  # scale_x_log10() +
  ylab(bquote("Count")) +

  xlab("") +

  theme_bw(base_size = 16) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90)
  )
#+
# guides(fill = "none")

ggsave(
  filename = here::here(
    "outputs",
    folder,
    paste0("UPDATEfig-1-tmb-hists-grid.png")
  ),
  height = 15,
  width = 15
)

# JNCI export
ggsave(
  plot = last_plot(),
  filename = file.path(jnci_folder, "fig-1_tmb-hists-grid.tiff"),
  device = "tiff",
  compression = "lzw",
  dpi = jnci_dpi,
  width = 15,
  height = 15,
  units = "in"
)


# Table With Stats --------------------------------------------------------

pl_data_2 %>%
  dplyr::select(tmb_cont, Tumor, study) %>%
  tbl_continuous(variable = tmb_cont, label = study ~ "Study", by = Tumor) %>%
  add_overall() %>%
  bold_labels() %>%
  gtsummary::modify_table_body(
    ~ .x %>%
      mutate(
        across(
          all_stat_cols(),
          ~ str_replace_all(.x, fixed("NA (NA, NA)"), "--")
        )
      )
  )


tbl_strata_ex1 <- pl_data_2 %>%
  dplyr::select(tmb_cont, Tumor, study) %>%
  tbl_strata(
    strata = study,
    .tbl_fun = ~ .x %>%
      tbl_summary(by = Tumor, missing_text = "--") %>%
      add_n(),
    #  .header = "**{strata}**, N = {n}",
    .combine_with = "tbl_stack"
  )
tbl_strata_ex1

pl_data_2 %>%
  dplyr::select(tmb_cont, Tumor, study) %>%
  tbl_continuous(variable = tmb_cont)
