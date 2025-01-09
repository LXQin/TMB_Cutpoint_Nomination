# Melanoma -----------------------------------------------------------------

# This uses data generated in individual studies script

# OS ----------------------------------------------------------------------

dat <- all_all %>%
  filter(analysis == "Overall Survival (HR)") %>%
  filter(studlab != "Overall")

m <- dat %>% filter(Tumor == "Melanoma")
m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# PFS ---------------------------------------------------------------------


dat <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(studlab != "Overall")

m <- dat %>% filter(Tumor == "Melanoma")
m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# CBR ---------------------------------------------------------------------


dat <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)") %>%
  filter(studlab != "Overall")

m <- dat %>% filter(Tumor == "Melanoma")
m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")


# This uses data generated in individual studies script

# Lung -----------------------------------------------------------------


# OS ----------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Overall Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Lung")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# PFS ---------------------------------------------------------------------


dat <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(studlab != "Overall")

m <- dat %>% filter(Tumor == "Lung")
m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count()

# CBR ---------------------------------------------------------------------


dat <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)") %>%
  filter(studlab != "Overall")

m <- dat %>% filter(Tumor == "Lung")
m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count()

# Bladder -----------------------------------------------------------------


# OS ----------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Overall Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Bladder")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# PFS ---------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Bladder")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")



# CBR ---------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Bladder")


m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# Ureteral ---------------------------------------------------------------------


# OS ----------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Overall Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Ureteral")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# PFS ---------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Ureteral")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")


# CBR ---------------------------------------------------------------------


m <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Ureteral")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")


# Kidney  ---------------------------------------------------------------------


# OS ----------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Overall Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Kidney")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")

# PFS ---------------------------------------------------------------------

m <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Kidney")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")


# CBR ---------------------------------------------------------------------


m <- all_all %>%
  filter(analysis == "Clinical Benefit Rate (OR)") %>%
  filter(studlab != "Overall") %>%
  filter(Tumor == "Kidney")

m <- m %>% filter(point.sig == "significant")
m <- m %>% dplyr::select(studlab, cutpoint)

m %>% group_by(studlab) %>% count(name = "n_sig_cutpoints")



