
# Replicability analysis metrics ($m$ and $u_{max}^L$ ) vs cutpoint

# PFS ---------------------------------------------------------------------

cutoff.data.pfs <- CHRs.pfs %>%
  left_join(replica_analysis.pfs) %>%
  # left_join(int.pvs) %>% left_join(RMA.pvals, by = c("Tumor", "cutpoint")) %>%
  # dplyr::select('Tumor':'number.studies') %>%
  filter(Tumor != 'All cancer types') %>%
  group_by(Tumor, cutpoint ,u_max_L ,r_value_L , number.studies) %>%
  summarise(number.studies.total=n()) %>%
  mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>%
  mutate(m = ( u_max_L/number.studies + log(nsk/number.studies.total)  ) ) %>%
  mutate(m = replace(m, u_max_L == 0 , NA)) %>%
  pivot_longer(cols = c('m','u_max_L','number.studies' ), names_to = 'Metric', values_to = 'value')

ggplot(cutoff.data.pfs %>% filter(!is.na(value)),
       aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() + geom_point(size=0.5) +
  facet_grid(Metric~Tumor, scales = 'free')+
  scale_x_continuous(breaks = 0:35)+
  theme(axis.text.x =  element_text(angle=90))

ggplot(cutoff.data.pfs %>%
         filter(!is.na(value)) %>%
         subset(Metric=='m'), aes(x = cutpoint, y = value, color = Metric)) +

  geom_line() + geom_point(size=0.5) +
  # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+
  facet_wrap(vars(Tumor))+
  # scale_x_continuous(breaks = 0:35)+
  ylab('u/J0 + log(J0/J)') +
  theme(axis.text.x =  element_text(angle=90))



# Response Rate -----------------------------------------------------------

## Response: Replicability analysis metrics ($m$ and $u_{max}^L$ ) vs cutpoint
cutoff.data.rr <- CHRs.rr %>%
  left_join(replica_analysis.rr) %>%
  filter(Tumor != 'All cancer types') %>%
  group_by(Tumor, cutpoint ,u_max_L ,r_value_L , number.studies) %>%
  summarise(number.studies.total=n()) %>%
  mutate(nsk = replace(number.studies, u_max_L == 0 , 2)) %>%
  mutate(m = ( u_max_L/number.studies + log(nsk/number.studies.total)  ) ) %>%
  mutate(m = replace(m, u_max_L == 0 , NA)) %>%
  pivot_longer(cols = c('m','u_max_L','number.studies' ), names_to = 'Metric', values_to = 'value')

ggplot(cutoff.data.rr %>% filter(!is.na(value)), aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() + geom_point(size=0.5) +
  facet_grid(Metric~Tumor, scales = 'free')+
  scale_x_continuous(breaks = 0:35)+
  theme(axis.text.x =  element_text(angle=90))

ggplot(cutoff.data.rr %>% filter(!is.na(value)) %>%
         subset(Metric=='m'), aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() + geom_point(size=0.5) +
  # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+
  facet_wrap(vars(Tumor))+
  # scale_x_continuous(breaks = 0:35)+
  ylab('u/J0 + log(J0/J)') +
  theme(axis.text.x =  element_text(angle=90))


cutoff.data.all <- cutoff.data.os %>% mutate(outcome = 'OS') %>%
  rbind(., cutoff.data.pfs %>% mutate(outcome = 'PFS') ) %>%
  rbind(., cutoff.data.rr %>% mutate(outcome = 'ORR') )

cutoff.data.all %>% filter(Metric=='m') %>%
  select(-c('nsk', 'Metric')) %>%
  group_by(outcome, Tumor) %>% slice(which.max(value)) %>%
  arrange(Tumor, outcome)  %>%
  select(Tumor, outcome, outcome, cutpoint, value, r_value_L) %>%
  knitr::kable(.)


# OS ----------------------------------------------------------------------



### Next we plot the values of metrics $m$ and $u_{max}^{L}$ vs. the cut-off.
## OS: Replicability analysis metrics ($m$ and $u_{max}^L$ ) vs cutpoint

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


ggplot(cutoff.data.os, aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() + geom_point(size=0.5) +
  facet_grid(Metric~Tumor, scales = 'free')+
  scale_x_continuous(breaks = 0:35)+
  theme(axis.text.x =  element_text(angle=45))

ggplot(cutoff.data.os %>% subset(Metric=='m'), aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() + geom_point(size=0.5) +
  # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+
  facet_wrap(vars(Tumor))+
  # scale_x_continuous(breaks = 0:35)+
  ylab('u/J0 + log(J0/J)') +
  theme(axis.text.x =  element_text(angle=90))


# Combine All  ------------------------------------------------------------

cpfs <- cutoff.data.pfs %>%
  mutate(endpoint = "PFS")

cos <- cutoff.data.os %>%
  mutate(endpoint = "OS")

crr <- cutoff.data.rr %>%
  mutate(endpoint = "Response Rate")

call <- cpfs %>%
  bind_rows(cos) %>%
  bind_rows(crr) %>%
  filter(Tumor != "Kidney") %>%
  filter(Metric=='m')


ggplot(call %>% subset(Metric=='m'), aes(x = cutpoint, y = value, color = endpoint)) +
  geom_line(aes(color = endpoint)) + geom_point(size=0.5) +
  # facet_wrap(vars(Tumor), scales = 'free', ncol=2)+
  facet_grid(rows = vars(Tumor), cols = vars(endpoint), scales = 'free') +
  # scale_x_continuous(breaks = 0:35)+
  ylab('u/J0 + log(J0/J)') +
  theme(axis.text.x =  element_text(angle=90)) + theme_bw()

