

# M Stat ------------------------------------------------------------------

cutoff.data.os <- CHRs.os %>%

  #combine univariable with rep analysis
  left_join(replica_analysis.os) %>% # left_join(int.pvs) %>% left_join(RMA.pvals, by = c("Tumor", "cutpoint")) %>%
  # dplyr::select('Tumor':'number.studies') %>%
  filter(Tumor != 'All cancer types') %>%
  group_by(Tumor, cutpoint ,u_max_L ,r_value_L , number.studies) %>%
  summarise(number.studies.total=n()) %>%
  mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>%
  mutate(m = ( u_max_L/number.studies + log(nsk/number.studies.total)  ) ) %>%
  # HERE
  mutate(m = replace(m, u_max_L == 0 , NA)) %>%
  pivot_longer(cols = c('m','u_max_L','number.studies' ), names_to = 'Metric', values_to = 'value')

m_os <- cutoff.data.os %>%
  filter(Metric %in% c("m"))

m_os2 <- m_os %>%
  group_by(Tumor) %>%
  mutate(sum = sum(value, na.rm = TRUE)) %>%
  filter(value > 0)

m_os2 <- m_os2 %>%
  filter(Tumor %in% c("Melanoma"))

m_stats <- m_os2 %>%
  ggplot(aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() +
  # geom_point(
  #   aes(color = effect_pos_neg
  #   )) +
  labs(color= "Metric", shape = "") +
  facet_wrap(~Tumor, drop = TRUE) +
  theme_classic() + ylab("M Statistic")

m_stats

m_os_table <- m_os %>%
  ungroup() %>%
  dplyr::select(Tumor, cutpoint, value, `Number of Studies` = number.studies.total) %>%
  pivot_wider(id_cols = c(Tumor, `Number of Studies`), names_from = cutpoint, values_from = value)

m_os_table

write_csv(m_os_table, here::here("outputs", "os_m_stat_2024-01-19.csv"))
#
# ggplot(cutoff.data.os, aes(x = cutpoint, y = value, color = Metric)) +
#   geom_line() + geom_point(size=0.5) +
#   facet_grid(Metric~Tumor, scales = 'free')+
#   scale_x_continuous(breaks = 0:35)+
#   theme(axis.text.x =  element_text(angle=45))
#
# ggplot(cutoff.data.os %>% subset(Metric=='m'), aes(x = cutpoint, y = value, color = Metric)) +
#   geom_line() + geom_point(size=0.5) +
#   # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+
#   facet_wrap(vars(Tumor))+
#   # scale_x_continuous(breaks = 0:35)+
#   ylab('u/J0 + log(J0/J)') +
#   theme(axis.text.x =  element_text(angle=90))


ggsave(m_stats, file = here::here("outputs", "os_m_stat.png"))



# PFS ---------------

cutoff.data.os <- CHRs.pfs %>%

  #combine univariable with rep analysis
  left_join(replica_analysis.pfs) %>% # left_join(int.pvs) %>% left_join(RMA.pvals, by = c("Tumor", "cutpoint")) %>%
  # dplyr::select('Tumor':'number.studies') %>%
  filter(Tumor != 'All cancer types') %>%
  group_by(Tumor, cutpoint ,u_max_L ,r_value_L , number.studies) %>%
  summarise(number.studies.total=n()) %>%
  mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>%
  mutate(m = ( u_max_L/number.studies + log(nsk/number.studies.total)  ) ) %>%
  # HERE
  mutate(m = replace(m, u_max_L == 0 , NA)) %>%
  pivot_longer(cols = c('m','u_max_L','number.studies' ), names_to = 'Metric', values_to = 'value')

m_os <- cutoff.data.os %>%
  filter(Metric %in% c("m"))

m_os2 <- m_os %>%
  group_by(Tumor) %>%
  mutate(sum = sum(value, na.rm = TRUE)) %>%
  filter(value > 0)

# m_os2 <- m_os2 %>%
#   filter(Tumor %in% c("Melanoma"))

m_stats <- m_os2 %>%
  ggplot(aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() +
  # geom_point(
  #   aes(color = effect_pos_neg
  #   )) +
  labs(color= "Metric", shape = "") +
  facet_wrap(~Tumor, drop = TRUE) +
  theme_classic() + ylab("M Statistic") +
  ylim(c(0,0.8))

m_stats

m_os_table <- m_os %>%
  ungroup() %>%
  dplyr::select(Tumor, cutpoint, value, `Number of Studies` = number.studies.total) %>%
  pivot_wider(id_cols = c(Tumor, `Number of Studies`), names_from = cutpoint, values_from = value)

m_os_table

write_csv(m_os_table, here::here("outputs", "pfs_m_stat_2024-01-19.csv"))

# RR ----------------------------------------------------------------------

cutoff.data.os <- CHRs.rr %>%

  #combine univariable with rep analysis
  left_join(replica_analysis.rr) %>% # left_join(int.pvs) %>% left_join(RMA.pvals, by = c("Tumor", "cutpoint")) %>%
  # dplyr::select('Tumor':'number.studies') %>%
  filter(Tumor != 'All cancer types') %>%
  group_by(Tumor, cutpoint ,u_max_L ,r_value_L , number.studies) %>%
  summarise(number.studies.total=n()) %>%
  mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>%
  mutate(m = ( u_max_L/number.studies + log(nsk/number.studies.total)  ) ) %>%
  # HERE
  mutate(m = replace(m, u_max_L == 0 , NA)) %>%
  pivot_longer(cols = c('m','u_max_L','number.studies' ), names_to = 'Metric', values_to = 'value')

m_os <- cutoff.data.os %>%
  filter(Metric %in% c("m"))

m_os2 <- m_os %>%
  group_by(Tumor) %>%
  mutate(sum = sum(value, na.rm = TRUE)) %>%
  filter(value > 0)

# m_os2 <- m_os2 %>%
#   filter(Tumor %in% c("Melanoma"))

m_stats <- m_os2 %>%
  ggplot(aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() +
  # geom_point(
  #   aes(color = effect_pos_neg
  #   )) +
  labs(color= "Metric", shape = "") +
  facet_wrap(~Tumor, drop = TRUE) +
  theme_classic() + ylab("M Statistic")

m_stats

m_os_table <- m_os %>%
  ungroup() %>%
  dplyr::select(Tumor, cutpoint, value, `Number of Studies` = number.studies.total) %>%
  pivot_wider(id_cols = c(Tumor, `Number of Studies`), names_from = cutpoint, values_from = value)

m_os_table

write_csv(m_os_table, here::here("outputs", "rr_m_stat_2024-01-19.csv"))
