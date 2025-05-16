

# Kidney
pl_data %>%
  filter(!(study %in% c("Goodman", "Jung", "Rizvi.15", "Rizvi.18"))) %>%
  filter(Tumor == "Kidney") %>%
  dplyr::select(Tumor, study, tmb, tmb_cont) %>%
  tbl_summary(by = tmb, percent = "row",
              statistic = all_continuous() ~ "{median} [{min}-{max}]") %>%
  add_overall() %>%
  bold_labels()

# Lung
pl_data %>%
  filter(!(study %in% c("Goodman", "Jung", "Rizvi.15", "Rizvi.18"))) %>%
  filter(Tumor == "Lung") %>%
  select(Tumor, study, tmb, tmb_cont) %>%
  tbl_summary(by = tmb, percent = "row",
              statistic = all_continuous() ~ "{median} [{min}-{max}]") %>%
  add_overall()

# Melanoma
pl_data %>%
  filter(!(study %in% c("Goodman", "Jung", "Rizvi.15", "Rizvi.18"))) %>%
  filter(Tumor == "Melanoma") %>%
  select(Tumor, study, tmb, tmb_cont) %>%
  tbl_summary(by = tmb, percent = "row",
              statistic = all_continuous() ~ "{median} [{min}-{max}]") %>%
  add_overall()


# Bladder
pl_data %>%
  filter(!(study %in% c("Goodman", "Jung", "Rizvi.15", "Rizvi.18"))) %>%
  filter(Tumor == "Bladder") %>%
  select(Tumor, study, tmb, tmb_cont) %>%
  tbl_summary(by = tmb, percent = "row",
              statistic = all_continuous() ~ "{median} [{min}-{max}]") %>%
  add_overall()


pl_data  %>%
  dplyr::select(study, tmb_cont, Tumor) %>%
  tbl_continuous(variable = tmb_cont, by = Tumor) %>% add_overall()
