
# overall survival
levels(CHRs.os$studlab) <- levels(CHRs.rr$studlab)
levels(CHRs.pfs$studlab) <- levels(CHRs.rr$studlab)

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
          seTE = NA)%>%
  mutate(point.shape= (pv<0.05)) %>%
  mutate(point.size =
           case_when(
             pv<0.05 ~ scale(1/pv),
             pv > 0.05 ~ 1))

#x_os <- bind_rows(CHRs.os, x_os)
CHRs.os <- CHRs.os %>%
  mutate(point.shape= (pv<0.05)) %>%
  mutate(point.size =
           case_when(
             pv<0.05 ~ scale(1/pv),
             pv > 0.05 ~ 1))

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
  geom_line(aes(x = cutpoint, y = TE, group=studlab, color=studlab)) +
  geom_point(aes(x = cutpoint,
                 y = TE,
                 group=studlab,
                 color=studlab,
                 shape=point.shape,
                 size = point.size)) +
  #  scale_color_manual(values = c("red", "black")) +
  scale_shape_manual(values=c(4, 16) )+
  facet_grid(Tumor~Measure, scales = 'fixed')+
  scale_x_continuous(breaks = 0:35)+
  theme(axis.text.x =  element_text(angle=90))+
  xlab('Cut-off') + ylab(NULL) +
#+ ylim(c(-3, 3)) +

  geom_line(data = x_os, aes(x = cutpoint, y = TE), color = "black",
            linetype = "dashed") +
  geom_point(data = x_os,
             aes(x = cutpoint,
                 y = TE,
                 # group=studlab,
                 # color=studlab,
                 shape=point.shape,
                 size = point.size), color = "black") +
  theme_classic()+
  labs(color="Study")
#+ theme(legend.position = "none")

repmet.OS.plot

#ggsave(here::here('outputs', 'center-specific-hr.png'))

# OS ----------------------------------------------------------------------


x_os <- RMA.pvals.os %>%
  filter(Tumor != 'All cancer types' ) %>%
  filter( model=='Two-stage')

x_os <- x_os %>%
  select(
    TE = effect,

    pv = pv,
    Tumor = Tumor,
    cutpoint = cutpoint
  ) %>%
  mutate( studlab = "Overall",
          seTE = NA)%>%
  mutate(point.shape= (pv<0.05) )


repmet.OS.plot <- CHRs.os %>%
  mutate(point.shape= (pv<0.05) ) %>%
  # mutate(point.color = (pv<0.05) ) %>%
  filter(!is.na(pv)) %>%
  filter(Tumor != 'All cancer types' ) %>%
  mutate(Measure='OS: Center-specific log(HR)') %>%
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

  # geom_line(data = x_os, aes(x = cutpoint, y = TE), color = "black",
  #           linetype = "dashed") +
  # geom_point(data = x_os, size=1.5,aes(x = cutpoint,
  #                                       y = TE,
  #                                       # group=studlab,
  #                                       # color=studlab,
  #                                       shape=point.shape), color = "black") +
  theme_classic()+
  labs(color="Study") + theme(legend.position = "none")

repmet.OS.plot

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

