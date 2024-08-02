# Kidney
pl_data %>%
  filter(!(study %in% c("Goodman", "Jung", "Rizvi.15", "Rizvi.18"))) %>%
  filter(Tumor == "Kidney") %>%
  select(Tumor, study, tmb, tmb_cont) %>%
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

