#source(here::here("scripts", "run-all-results.R"))
#source(here::here("scripts",  "clean-data-for-figs_2025.R"))
load(here::here("data", paste0("all_all_raw_", Sys.Date(), ".RData")))

all_all <- all_all_raw %>%
  filter(studlab == "Overall")

dat <- all_all %>%
  filter(analysis == "Progression-free Survival (HR)") %>%
  filter(Tumor == "Melanoma")



pfs <- ggplot(dat) +
  geom_hline(yintercept = 0,
             color = 'black', alpha = 0.3) +

  geom_line(aes(x = cutpoint,
                y = log2(TE))) +




  # point ---
  geom_point(data = dat,
             aes(x = cutpoint,

                 y = log2(TE),
                 shape = point.sig,
                 alpha = point.sig,
                 size = point.size.IJ
                 # size = B^point.size.IJ
             ),
             fill = "black",
             color = "black") +
  guides(alpha = "none") +
  # point ---
  geom_point(data = filter(dat, point.sig == "not significant"),
             aes(x = cutpoint,
                 y = log2(TE),

                 shape = point.sig),
             fill = "white",
             show.legend = FALSE,
             size = 1) +

  scale_x_continuous(breaks = 0:35) +
  scale_color_discrete(drop = FALSE) +

  xlab('TMB cutoff') +
  ylab(NULL) +

  scale_fill_discrete(guide = "none", na.translate=FALSE, drop = FALSE) +
  scale_size_discrete(na.translate=FALSE, drop = FALSE, range = c(1, 3)) +

  scale_alpha_manual(values = c(.4, .8)) +
  scale_shape_manual(values=c(21, 21), guide = "none") +

  theme(axis.text.x = element_text(angle=90))+

  theme_bw(base_size = 12)+
  labs(color="Study", shape = "", linetype = "", size = "p-values", alpha = "") +
  ylim(c(-1, 0))  +
  theme(strip.text.y = element_blank())  +
  ggtitle("Progression-free Survival (HR)") +
  ylab(expression("Log"[2]*" Estimate"))


pfs

ggsave(here::here("outputs",
                  folder,
                  "sens-melanoma-rema-all-cohorts.png"),
       height = 4, width = 6)



