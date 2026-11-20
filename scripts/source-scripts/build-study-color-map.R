library(scales)
load(here::here("data", "studies_ordered_by_n.RData"))

study_color_map <- setNames(
  hue_pal()(length(studies_ordered_by_n)),
  as.character(studies_ordered_by_n)
)

save(study_color_map, file = here::here("data", "study_color_map.RData"))
