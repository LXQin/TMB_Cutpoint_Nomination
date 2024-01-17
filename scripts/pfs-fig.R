#PFS ----------------------------------------------------------------------


# * Prep Data  ---------------------------------------------------


# overall survival
levels(CHRs.pfs$studlab) <- levels(CHRs.rr$studlab)
levels(CHRs.pfs$studlab) <- levels(CHRs.rr$studlab)

# Meta-analysis
x_os <- RMA.pvals.pfs %>%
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
  mutate(point.sig = case_when(
    pv < 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant")) %>%
  mutate(point.size =
           case_when(
             pv < 0.05 ~ scale(1/pv),
             pv >= 0.05 ~ .3))

#x_os <- bind_rows(CHRs.pfs, x_os)
CHRs.pfs <- CHRs.pfs %>%
  mutate(point.sig = case_when(
    pv< 0.05 ~ "significant",
    pv >= 0.05 ~ "not significant")) %>%
  mutate(point.size =
           case_when(
             pv < 0.05 ~ scale(1/pv),
             pv >= 0.05 ~ .3,
             TRUE ~ NA_real_))

min_size <- .6
max_size <- 1

CHRs.pfs$point.size <- min_size + (max_size - min_size) * (CHRs.pfs$point.size - min(CHRs.pfs$point.size, na.rm = TRUE)) / (max(CHRs.pfs$point.size, na.rm = TRUE) - min(CHRs.pfs$point.size, na.rm = TRUE))
x_os$point.size <- min_size + (max_size - min_size) * (x_os$point.size - min(x_os$point.size)) / (max(x_os$point.size) - min(x_os$point.size))

# Create Hazard Ratio Data
CHRs.pfs_HR <- mutate(CHRs.pfs, TE = exp(TE) )%>%
  #  large HR truncated
  mutate(TE = case_when(TE > 3 ~ 3,
                        TRUE ~ TE))
x_os_HR <- mutate(x_os, TE = exp(TE)) %>%
  #  large HR truncated
  mutate(TE = case_when(TE > 3 ~ 3,
                        TRUE ~ TE))


# *2 Panel HRs + P Value ---------------------------------------------------

# **2 HRs ---------------------------------------------------

CHRs.pfs_HR <-  CHRs.pfs_HR %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' )

repmet.PFS.plot <- CHRs.pfs_HR %>%
  mutate(Measure='OS: Center-specific log(HR)') %>%
  ggplot(.) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.7) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +
  geom_point(aes(x = cutpoint,
                 y = TE,
                 fill = studlab,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.sig
  ), color = "black") +

  facet_grid(rows = "Tumor") +
  scale_x_continuous(breaks = 0:35) +
  theme(axis.text.x = element_text(angle=90))+
  xlab('Cut-off') +
  ylab("Effect Estimate") +


  geom_line(data = x_os_HR, aes(x = cutpoint,
                                y = TE,
                                linetype = "MA Random Effect"),
            color = "black", size = .9) +
  scale_linetype_manual(values = "dashed") +
  geom_point(data = x_os_HR,
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.sig,

             ), color = "black",
             fill = "grey16") +
  scale_size_manual(values = c(1.8, 3)) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(22, 21))+
  theme_classic()+
  labs(color="Study", shape = "", linetype = "", size = "", alpha = "") +

  theme(strip.text.y = element_blank()) +
  ylim(0, 3)

repmet.PFS.plot



#5.49 x 6.25 in image

#ggsave(repmet.PFS.plot, width = 7, height = 6.25, filename = here::here("outputs", "os_meta_uni_hr.png"))



# ** Meta P-value  -------------------------------------------------------


x_os <- x_os %>%
  mutate(effect_pos_neg = case_when(
    TE <= 0 ~ "HR ≤ 1",
    TE > 0 ~ "HR > 1"
  ))

l <- levels(as.factor(CHRs.pfs_HR$Tumor))
x_os$Tumor<- as.factor(x_os$Tumor)
levels(x_os$Tumor) <- l

os_meta_p <- x_os %>%
  ggplot(aes(x = cutpoint, y = log(pv))) +
  geom_line() +
  geom_point(
    aes(color = effect_pos_neg
    )) +
  labs(color=" ", shape = "") +
  facet_grid(rows = "Tumor", drop=FALSE) +
  theme_classic() + ylab("log p-value") + geom_hline(yintercept = log(.05)) +
  scale_x_continuous(breaks = 0:35) +
  xlab("Cut-off")

os_meta_p

#ggsave(os_meta_p, file = here::here("outputs", "os_meta_p.png"))



# ** Join OS Plots -----------------------------------------------------------


library(patchwork)

p_all <- (repmet.PFS.plot +
            os_meta_p) +

  plot_layout(guides = "collect") +
  plot_annotation(
    caption =
      '* HR (9) was truncated at 3'
  )



ggsave(p_all, width = 11, height = 8, filename = here::here("outputs", "pfs_2_panel_p.png"))



# *2 Panel HRs Uni + HR Meta ---------------------------------------------------

# ** HRs ---------------------------------------------------
repmet.PFS.plot <-  CHRs.pfs_HR %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' ) %>%
  mutate(Measure='OS: Center-specific log(HR)') %>%
  ggplot(.) +
  geom_hline(yintercept = 1,
             color = 'black', alpha = 0.7) +
  geom_line(aes(x = cutpoint,
                y = TE, group=studlab,
                color=studlab)) +
  geom_point(aes(x = cutpoint,
                 y = TE,
                 fill = studlab,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size
  ), color = "black") +

  facet_grid(rows = "Tumor") +
  scale_x_continuous(breaks = 0:35) +
  theme(axis.text.x = element_text(angle=90))+
  xlab('Cut-off') +
  ylab("Effect Estimate") +

  # scale_size_manual(values = c(2, 4)) +
  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(22, 21))+
  theme_classic()+
  labs(color="Study", shape = "", linetype = "", size = "", alpha = "") +

  theme(strip.text.y = element_blank()) +
  ylim(0, 3)

repmet.PFS.plot

#5.49 x 6.25 in image

#ggsave(repmet.PFS.plot, width = 7, height = 6.25, filename = here::here("outputs", "os_meta_uni_hr.png"))



# ** Meta HR  -------------------------------------------------------


x_os <- x_os %>%
  mutate(effect_pos_neg = case_when(
    TE <= 1 ~ "HR ≤ 1",
    TE > 1 ~ "HR > 1"
  ))

os_meta_all <- x_os_HR %>%
  # line ---
  ggplot(aes(x = cutpoint, y = TE)) +

  geom_line(data = x_os_HR,
            aes(x = cutpoint,
                y = TE,
                linetype = "MA Random Effect"),
            color = "black", size = 1) +
  scale_linetype_manual(values = "dashed") +

  # point ---
  geom_point(
    aes(x = cutpoint,
        y = TE,
        shape = point.sig,
        alpha = point.sig,
        size = point.size), color = "black",
    fill = "grey16") +

  facet_grid(rows = "Tumor") +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(22, 21))+

  labs(color="Study", shape = "", linetype = "", size = "", alpha = "") +
  theme(strip.text.y = element_blank()) +
  ylim(0, 3) +

  theme_classic() +
  ylab("MA HR") +
  geom_hline(yintercept = 1) +

  scale_x_continuous(breaks = 0:35) +
  xlab("Cut-off")

os_meta_all

#ggsave(os_meta_p, file = here::here("outputs", "os_meta_p.png"))



# ** Join OS Plots -----------------------------------------------------------


library(patchwork)

p_all2 <- (repmet.PFS.plot +
             os_meta_all) +

  plot_layout(guides = "collect") +
  plot_annotation(
    caption = 'Points are sized by relative p-value magnitude.\n
    * HR (9) was truncated at 3'
  )


ggsave(p_all2, width = 11, height = 8, filename = here::here("outputs", "os_2_panel_HRonly.png"))




# M Stat ------------------------------------------------------------------

cutoff.data.os <- CHRs.pfs %>%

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

m_stats <- m_os %>%
  ggplot(aes(x = cutpoint, y = value, color = Metric)) +
  geom_line() +
  # geom_point(
  #   aes(color = effect_pos_neg
  #   )) +
  labs(color= "Metric", shape = "") +
  facet_wrap(~Tumor, nrow = 5) +
  theme_classic() + ylab("M Statistic")
m_stats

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
    repmet.PFS.plot +
    repmet.PFS.plot) +

  plot_layout(guides = "collect")

