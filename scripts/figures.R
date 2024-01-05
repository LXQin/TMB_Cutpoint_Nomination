# OS ----------------------------------------------------------------------


# overall survival
levels(CHRs.os$studlab) <- levels(CHRs.rr$studlab)
levels(CHRs.pfs$studlab) <- levels(CHRs.rr$studlab)

# Meta-analysis
x_os <- RMA.pvals.os %>%
  filter(Tumor != 'All cancer types' ) %>%
  filter( model=='Two-stage')

x_os <- x_os %>%
  dplyr::select(
    TE = effect,

    pv = pv,
    Tumor = Tumor,
    cutpoint = cutpoint
  ) %>%
  mutate( studlab = "Overall",
          seTE = NA) %>%
  mutate(point.shape = case_when(
    pv < 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant"))
  # mutate(point.size =
  #          case_when(
  #            pv<0.05 ~ scale(1/pv),
  #            pv > 0.05 ~ 1))

#x_os <- bind_rows(CHRs.os, x_os)
CHRs.os <- CHRs.os %>%
  mutate(point.shape= case_when(
    pv< 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant"))
  # mutate(point.size =
  #          case_when(
  #            pv<0.05 ~ scale(1/pv),
  #            pv > 0.05 ~ 1))

# min_size <- .5
# max_size <- 1
# CHRs.os$point.size <- min_size + (max_size - min_size) * (CHRs.os$point.size - min(CHRs.os$point.size)) / (max(CHRs.os$point.size) - min(CHRs.os$point.size))
#
# x_os$point.size <- min_size + (max_size - min_size) * (x_os$point.size - min(x_os$point.size)) / (max(x_os$point.size) - min(x_os$point.size))

repmet.OS.plot <-  CHRs.os %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' ) %>%
  mutate(Measure='OS: Center-specific log(HR)') %>%
  ggplot(.) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.7) +
  geom_line(aes(x = cutpoint, y = TE, group=studlab,
                color=studlab)) +
  geom_point(aes(x = cutpoint,
                 y = TE,
                # group=studlab,
                 fill=studlab,
                 shape=point.shape
                # size = point.size
                 ), color = "black", size = 2.7) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(4, 21))+
  facet_grid(Tumor~Measure, scales = 'fixed')+
  scale_x_continuous(breaks = 0:35)+
  theme(axis.text.x =  element_text(angle=90))+
  xlab('Cut-off') + ylab("Effect Estimate") +

  geom_line(data = x_os, aes(x = cutpoint, y = TE), color = "black",
            linetype = "dashed") +
  geom_point(data = x_os,
             aes(x = cutpoint,
                 y = TE,
                 # group=studlab,
                 # color=studlab,
                 shape=point.shape
                # size = point.size
                 ), color = "black") +

 # scale_shape_manual(values=c(4, 21)) +
  theme_classic()+
  labs(color="Study", shape = "")
#+ theme(legend.position = "none")

repmet.OS.plot



#5.49 x 6.25 in image

ggsave(repmet.OS.plot, width = 7, height = 6.25, filename = here::here("outputs", "os_meta_uni_hr.png"))



# Meta P and M stat -------------------------------------------------------


x_os <- x_os %>%
  mutate(effect_pos_neg = case_when(
    TE <= 0 ~ "HR ≤ 1",
    TE > 0 ~ "HR > 1"
  ))

os_meta_p <- x_os %>%
  ggplot(aes(x = cutpoint, y = pv)) +
  geom_line() +
  geom_point(
             aes(color = effect_pos_neg
             )) +
  labs(color=" ", shape = "") +
  facet_wrap(~Tumor, nrow = 5) +
  theme_classic() + ylab("p-value \n(Meta-analysis Random Effect)")

os_meta_p

ggsave(os_meta_p, file = here::here("outputs", "os_meta_p.png"))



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
  filter(Metric %in% c("m", "u_max_L"))

m_stats <- m_os %>%
  ggplot(aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() +
  # geom_point(
  #   aes(color = effect_pos_neg
  #   )) +
  labs(color= "Metric", shape = "") +
  facet_wrap(~Tumor, nrow = 5) +
  theme_classic() + ylab("M Statistic")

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
x_pfs <- RMA.pvals.pfs %>%
  filter(Tumor != 'All cancer types' ) %>%
  filter( model=='Two-stage')

x_pfs <- x_pfs %>%
  select(
    TE = effect,

    pv = pv,
    Tumor = Tumor,
    cutpoint = cutpoint
  ) %>%
  mutate( studlab = "Overall",
          seTE = NA)%>%
  mutate(point.shape= (pv<0.05) )


repmet.PFS.plot <- CHRs.pfs %>%
  mutate(point.shape= (pv<0.05) ) %>%
  # mutate(point.color = (pv<0.05) ) %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' ) %>%
  mutate(Measure='PFS: Center-specific log(HR)') %>%
  ggplot(.) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.4, linetype = "dashed") +
  geom_line(aes(x = cutpoint, y = TE, group=studlab, color=studlab)) +
  geom_point(size=1.5,aes(x = cutpoint,
                          y = TE,
                          group=studlab,
                          color=studlab,
                          shape=point.shape)) +
  #  scale_color_manual(values = c("red", "black")) +
  scale_shape_manual(values=c(4, 16) , guide = "none")+
  facet_grid(Tumor~Measure, scales = 'fixed')+
  scale_x_continuous(breaks = 0:35)+
  theme(axis.text.x =  element_text(angle=90))+
  xlab('Cut-off') + ylab(NULL) +
  ylim(c(0, 3)) +

  # geom_line(data = x_pfs, aes(x = cutpoint, y = TE), color = "black",
  #           linetype = "dashed") +
  # geom_point(data = x_pfs, size=1.5,aes(x = cutpoint,
  #                                       y = TE,
  #                                       # group=studlab,
  #                                       # color=studlab,
  #                                       shape=point.shape), color = "black") +
  theme_classic()+
  labs(color="Study") + theme(legend.position = "none")

repmet.PFS.plot

# RR ----------------------------------------------------------------------


x_rr <- RMA.pvals.rr %>%
  filter(Tumor != 'All cancer types' ) %>%
  filter( model== 'Two-stage')

x_rr <- x_rr %>%
  select(
    TE = effect,

    pv = pv,
    Tumor = Tumor,
    cutpoint = cutpoint
  ) %>%
  mutate( studlab = "Overall",
          seTE = NA)%>%
  mutate(point.shape= (pv<0.05) )

# RR ----
repmet.RR.plot <-  CHRs.rr %>%

  mutate(point.shape= (pv<0.05) ) %>%
  # mutate(point.color = (pv<0.05) ) %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' ) %>%
  mutate(Measure='Response: Center-specific log(OR)') %>%
  ggplot(.) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.4, linetype = "dashed") +
  geom_line(aes(x = cutpoint, y = TE, group=studlab, color=studlab)) +
  geom_point(size=1.5, aes(x = cutpoint,
                           y = TE,
                           group=studlab,
                           color=studlab,
                           shape=point.shape)) +
  #  scale_color_manual(values = c("red", "black")) +
  scale_shape_manual(values=c(4, 16) , guide = "none")+
  facet_grid(Tumor~Measure, scales = 'fixed')+
  scale_x_continuous(breaks = 0:35) +
 # ylim(c(-3, 3)) +
  theme(axis.text.x =  element_text(angle=90))+
  xlab('Cut-off') + ylab(NULL) +


  # geom_line(data = x_rr, aes(x = cutpoint, y = TE), color = "black",
  #           linetype = "dashed") +
  # geom_point(data = x_rr, size=1.5,aes(x = cutpoint,
  #                                      y = TE,
  #                                      # group=studlab,
  #                                      # color=studlab,
  #                                      shape=point.shape), color = "black") +
  theme_classic()+
  labs(color="Study")


repmet.RR.plot

library(patchwork)

(repmet.RR.plot +
    repmet.OS.plot +
    repmet.PFS.plot) +

  plot_layout(guides = "collect")

