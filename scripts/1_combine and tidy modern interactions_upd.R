## Predicting Devonian fish interactions from modern networks
## John Llewelyn
## Corey Bradshaw

## 1. Combine and tidy modern interaction networks

# libraries
library(data.table)
library(dplyr)

# set wd
root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
setwd(file.path(project_root, "data"))

# read in files
bm <- fread("modern_networks/Braco_Morto_Acima_interactions_added.csv",header =TRUE, select = 1:4)
sc <- fread("modern_networks/Santa_Cruz_interactions_added.csv", header = TRUE, select = 1:4)
cb <- fread("modern_networks/Caribbean_interactions_added.csv",header = TRUE, select = 1:4)
ci <- fread("modern_networks/Chile_interactions.csv",header = TRUE, select = 1:4)
lr <- fread("modern_networks/LRL_FishFoodinteractions.csv",header = TRUE, select = 1:4)
np <- fread("modern_networks/Nepean_species_interactions.csv",header = TRUE, select = 1:4)
yt <- fread("modern_networks/Ythan_interactions.csv",header = TRUE, select = 1:4)

#list of communities
mylist <- list(bm=bm, sc=sc, cb=cb, ci=ci, lr=lr, np=np, yt=yt)

# fixnames
fnames <- function(x) {
  names(x) <- c("consumer", "resource", "consumer_to_species", "resource_to_species")
  return (x)
}

mylist <- lapply(mylist, fnames)

# get separate data frames
# add list name as a column
mylist <- lapply(names(mylist), function(name) {
  x <- mylist[[name]]  # extract list element
  x$community <- name  # add the list name as a column
  return(x)
})

# stick together in 1 data.frame
ints <- do.call("rbind", mylist)
ints <- ints %>% filter(!is.na(.[[1]]) & .[[1]] != "")

# check none of broad categories expressed in > 1 way
# fix some category names
ints$consumer[ints$consumer=="coral/sponges/bryozoans/firecoral/tunicates"] <- "coral/sponges/bryozoans/firecoral/tunicatesns/firecoral/tunicates"
ints$resource[ints$resource=="coral/sponges/bryozoans/firecoral/tunicates"] <- "coral/sponges/bryozoans/firecoral/tunicatesns/firecoral/tunicates"
