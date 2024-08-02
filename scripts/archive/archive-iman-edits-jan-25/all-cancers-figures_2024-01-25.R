
meta_data_allcancers <- meta_data_allcancers_os %>%
  rbind(meta_data_allcancers_pfs) %>%
  rbind(meta_data_allcancers_orr)

meta_data_allcancers <- meta_data_allcancers %>%
  mutate(point.size.IJ =
           case_when(
    pv < 0.05 ~ pv,
    pv >= 0.05 ~ 1) ) %>%
  # point size by rank(pv) ----
  # mutate(point.size.IJ = base::rank(point.size.IJ,ties.method = "min") )
  # point size by e-# ----
  mutate(point.size.IJ =  abs(round( log(point.size.IJ,base=10),digits = 0 ) ) ) %>%
  mutate(point.size.IJ =
         case_when(
           (pv < 0.05)&(pv >0.01) ~ -log(pv,base=10),
           pv >= 0.05 ~ point.size.IJ,
           pv <= 0.01 ~ point.size.IJ ) )


## use the following for point size by rank(pv) ----
# meta_data_allcancers$point.size.IJ <- 1 - (meta_data_allcancers$point.size.IJ )/max(meta_data_allcancers$point.size.IJ)
# point.size.IJ.breaks <- sort(meta_data_allcancers$point.size.IJ)
# (point.size.IJ.labels <- c('<1e-8' = point.size.IJ.breaks[39], '8e-7' =  point.size.IJ.breaks[31], '1e-5' =  point.size.IJ.breaks[21],
#                           '7e-4' =  point.size.IJ.breaks[11], '>0.05' =  point.size.IJ.breaks[1]))


## use the following for point size by e-# ----
point.size.IJ.breaks <- c(-log(0.5,base=10),2:8)
point.size.IJ.labels <- c('0.05', paste0('1e-',2:8) )
B <- 1.4

meta_data_allcancers_plot <- meta_data_allcancers %>%

  # line ---
  ggplot(aes(x = cutpoint, y = TE)) +

  geom_line(data = meta_data_allcancers,
            aes(x = cutpoint,
                y = TE,
                #linetype = "MA Random Effect"
                ),
            color = "black", size = 0.5, alpha = 0.8) +

  # scale_linetype_manual(values = "dashed") +

  # point ---
  geom_point(data = filter(meta_data_allcancers, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.nonsig), color = "black",
             fill = "grey16", size = 3) +

  # point ---
  geom_point(data = meta_data_allcancers,
             aes(x = cutpoint,
                 y = TE,
                 shape = point.sig,
                 alpha = point.sig,
                 size = B^point.size.IJ), color = "black",
             fill = "grey16") +



  # # point ---
  # geom_point(data = filter(meta_data_allcancers, point.sig == "not significant"),
  #            aes(x = cutpoint,
  #                y = TE,
  #                shape = point.sig,
  #                alpha = point.sig,
  #                size = point.size.nonsig), color = "black",
  #            fill = "grey16", size = 3) +
  #
  # # point ---
  # geom_point(data = filter(meta_data_allcancers, point.sig == "significant"),
  #            aes(x = cutpoint,
  #                y = TE,
  #                shape = point.sig,
  #                alpha = point.sig,
  #                size = point.size.sig), color = "black",
  #            fill = "grey16"
  #            ) +

  facet_grid(Tumor~outcome) +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_fill_discrete(guide = "none") +
  scale_shape_manual(values=c(8, 21)) +
  scale_size_continuous(breaks = rev(B^point.size.IJ.breaks), labels = rev(point.size.IJ.labels)) +

  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  theme(strip.text.y = element_blank()) +
  ylim(0, 3) +

  theme_classic() +
  #  theme(legend.position = "left") +

  ylab("Meta-Analysis Overall Effect") +
  geom_hline(yintercept = 1, alpha = 0.3) +


  scale_x_continuous(breaks = 0:35) +
  xlab("Cutoff")

meta_data_allcancers_plot

ggsave(meta_data_allcancers_plot, width = 13, height = 4,
       filename = here::here("outputs", "all_cancers_outcomes.pdf"))

