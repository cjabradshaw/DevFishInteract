## Predicting Devonian fish interactions from modern networks
## John Llewelyn
## Corey Bradshaw

# Holm-adjusted p

library(readxl)
library(dplyr)

# read tables
folder <- "data/diet/"

xlsx_files <- list.files(
  path = folder,
  pattern = "\\.xlsx$",
  full.names = TRUE
)

tables <- lapply(xlsx_files, read_excel)
names(tables) <- tools::file_path_sans_ext(basename(xlsx_files))

tables <- lapply(tables, data.frame)

# name the separate tables
bObs <- tables[[1]]
bInf <- tables[[2]]
rObs <- tables[[3]]
rInf <- tables[[4]]

# function for Holm adjustment
ha <- function(p_values){p.adjust(p_values, method = "holm")}

# make adjustments
rObs <- rObs %>%
  group_by(resource.group) %>%
  mutate(p_holm = ha(p.value)) %>%
  ungroup()

rInf <- rInf %>%
  group_by(resource.group) %>%
  mutate(p_holm = ha(p.value)) %>%
  ungroup()

bObs$p_holm <- ha(bObs$p.value)
bObs$p_holm

bInf$p_holm <- ha(bInf$p.value)
bInf$p_holm

bInf

