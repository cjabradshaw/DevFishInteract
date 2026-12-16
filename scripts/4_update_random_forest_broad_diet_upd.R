## Predicting Devonian fish interactions from modern networks
## John Llewelyn
## Corey Bradshaw

# random forest to predict broad diet
# diet breadth comparison figures
# trophic resources used figures
# Freedman–Lane permutation to test effects of time, habitat, and climate on diet breadth

## required libraries
library(ranger)
library(data.table)
library(dplyr)
library(ordinal)
library(emmeans)
library(readxl)

# set working directory
root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
setwd(project_root)
source(file.path(project_root, "scripts", "pipeline_config.R"))
dir.create(pipeline$figure_dir, recursive = TRUE, showWarnings = FALSE)

# function to source script into temporary environment
source_into_env <- function(file) {
  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE)
  e <- new.env()
  sys.source(file, envir = e)
  return(as.list(e))
}

# run all 3 *immediately after*, so rm() does not delete function
out1 <- source_into_env(file.path(project_root, "scripts", "1_combine and tidy modern interactions_upd.R"))
out3 <- source_into_env(file.path(project_root, "scripts", "3_tidy and combine modern and Devonian trait data_upd.R"))

# Pull traits out of each environment and tidy
ints <- out1$ints
traits <- out3$traits  

# remove rest
rm(list = c ("bm","cb","ci","fnames", "lr","mylist", "np","out1", "out3","sc","source_into_env", "yt"))

# tidy names - only characters and single spaces between names
ints$consumer <- ints$consumer |>
  as.character() |>
  gsub("[^A-Za-z ]", " ", x = _) |>  # replace anything not a letter/space
  gsub("\\s+", " ", x = _) |>        # collapse multiple spaces to one
  trimws()                           # trim leading/trailing spaces

traits$Species <- traits$Species |>
  as.character() |>
  gsub("[^A-Za-z ]", " ", x = _) |>  # replace anything not a letter/space
  gsub("\\s+", " ", x = _) |>        # collapse multiple spaces to one
  trimws()                           # trim leading/trailing spaces

missing <- setdiff( unique(ints$consumer), unique(traits$Species))
missing # check if any have synonyms that explain absence - some missing because ALA did not
# return records in that stretch of Nepean River
ints$consumer[ints$consumer=="Macquaria novemaculeata"] <- "Percalates novemaculeatus"
ints$consumer[ints$consumer=="Myxus petardi"] <- "Trachystoma petardi"
ints$consumer[ints$consumer=="Myxocephalus scorpius"] <- "Myoxocephalus scorpius"

# which species missing interaction data?
missing_int <- traits$Species[!traits$Species%in%ints$consumer]
assoc <- readRDS("out/species_site.rds")
dv <- traits[traits$time=="Devonian",]
table(missing_int%in%c(assoc$Species,dv$Species)) # all modern species mapped to a community
missingMod_int<-missing_int[!missing_int%in%dv$Species]
missingMod_int <- assoc[assoc$Species%in%missingMod_int,]

# split into broad diet and fish-fish diet
# fish on fish
ints_fish <- ints[ints$consumer%in%traits$Species & ints$resource%in%traits$Species,]

# fish and broad food categories
brd <- ints[ints$consumer%in%traits$Species,]
brd$resource_group <- ifelse(brd$resource_to_species=="NO"|brd$resource_to_species=="YES", "fish", brd$resource)

# further group resources
brd$resource_group <- ifelse(brd$resource_group=="fish"|brd$resource_group=="vertebrates", "vertebrates",
                             ifelse(brd$resource_group=="coral/sponges/bryozoans/firecoral/tunicatesns/firecoral/tunicates"|brd$resource_group=="gelatinous animals", "invertebrates",
                                    brd$resource_group))

## BROAD DIET ##
# prep data
dt <- brd[, c("consumer", "consumer_to_species","resource_group", "community")]

# merge with consumers traits
# check all consumers in traits
table(dt$consumer%in%traits$Species) # all there

# merge
dt <- merge(dt, traits[, setdiff(names(traits), "time")], by.x = "consumer", by.y = "Species", all.x = TRUE)

# 2 accidentally classified as NF
dt$consumer_to_species[dt$consumer_to_species=="NF"] <- "YES"

# generate pseudo-noninteraction
ints <- as.data.table(dt)

# create all possible combinations per community
all_combos <- ints[, CJ(consumer = unique(consumer), 
                      resource_group = unique(resource_group)), 
                 by = community]

# remove observed combos
non <- fsetdiff(all_combos, ints[, .(community, consumer, resource_group)])
non <- merge(non, traits[, setdiff(names(traits), "time")], by.x = "consumer", by.y = "Species", all.x = TRUE)

# add consumer (non-consumer) to species column
cs <- unique(ints[,c("consumer","consumer_to_species","community")])
non <- merge(non, cs, by = c("consumer","community"))

# order column
non <- non[,names(ints), with = F]

# add whether an interaction or non-interactions and combine
ints$interact <- 1
non$interact <- 0
all <- rbind(ints,non)

# convert to data.frame if needed
all <- as.data.frame(all)

# ensure response is factor
all$interact <- factor(all$interact)

# remove "consumer_to_species" column (can try with or without species whose ID is uncertain)
all$consumer_to_species <- NULL

# change 1 species caudal fin for consistency with Devonian fish
all$caudal.fin.shape[all$caudal.fin.shape=="protocercal"] <- "diphycercal"

# drop identifier columns (but keep traits and resource_group)
predictors <- all[, setdiff(names(all), c("consumer", "interact","community"))]
response <- all$interact

source("scripts/functions.R")

set.seed(11)
rf_model <- ranger(
  formula = interact ~ ., 
  data = data.frame(interact = response, predictors),
  probability = TRUE,         # if class probabilities
  importance = "impurity",    # or "permutation" for more accurate variable importance
  num.trees = 500,
  num.threads = pipeline$threads
)

preds <- predict(rf_model, data = data.frame(interact = response, predictors)) # predictions on data on which model trained (not cross validation)

# extract predicted class or probability
predicted_probs <- preds[[1]]
predicted_class <- ifelse(predicted_probs[,2] > 0.5, 1, 0) # threshold = 0.5

# confusion matrix
perf_tab <- table(Predicted = predicted_class, Actual = all$interact)

# calculate TSS
TSS(perf_tab) #~0.910

# use grid search to optimise parameters
n_features <- rf_model$num.independent.variables

# compare to performance if only use unique consumer-resource combinations in testing data
set.seed(987)
sing <- spSP_single(all, pipeline$rf_repeats, 0.7)
singT <- rf_SPlist(sing, "impurity", 600, 3, 10, FALSE, 0.8, 0.6) 
mean(singT)

# compare to performance if only use unique consumer-resource combinations in training and testing data
set.seed(528)
sing2 <- spSP_2single(all, pipeline$rf_repeats, 0.7)
sing2T <- rf_SPlist(sing2, "impurity", 600, 3, 10, FALSE, 0.8, 0.6) 
mean(sing2T)

# performance by diet category
set.seed(5)
rf <- ranger(
  formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD + PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape,
  data            = sing2[[1]][[1]],
  probability     = TRUE,
  importance      = "impurity",
  num.trees       = 600,
  mtry            = 3,
  min.node.size   = 10,
  replace         = FALSE,
  sample.fraction = 0.8,
  verbose         = FALSE,
  seed            = 123,
  respect.unordered.factors = 'order'
)

preds <- predict(rf, data = sing2[[1]][[2]])
predicted_probs <- preds$predictions
predicted_class <- ifelse(predicted_probs[, 2] > 0.6, 1, 0)
perf_tab <- table(Predicted = predicted_class, Actual = sing2[[1]][[2]]$interact) #TSS 0.43
ch <- data.frame(pred=predicted_class, obs = sing2[[1]][[2]]$interact, grp = sing2[[1]][[2]]$resource_group)
data.frame(table(ch$pred,ch$obs,ch$grp)) # Got more right than wrong in all categories, but for some categories it didn't perform well - see if optimization improves this.

## optimise with no species-resource duplicates and no case weights ##
hyper_grid4 <- expand.grid(
  mtry = floor(n_features * c(.4, .7)),
  min.node.size = c(1, 10), 
  replace = c(TRUE, FALSE),                               
  sample.fraction = c(.63, .8),
  num.trees = c(400, 800),
  ALPHA = c(0.5, 0.7)
)

hyper_grid4$mean_TSS <- unlist(parallel::mclapply(seq_len(nrow(hyper_grid4)), function(i) {
  rf_SPlist(
    rwSP           = sing2,
    importance     = "impurity",
    num.trees      = hyper_grid4$num.trees[i],
    mtry           = hyper_grid4$mtry[i],
    min.node.size  = hyper_grid4$min.node.size[i],
    replace        = hyper_grid4$replace[i],
    sample.fraction= hyper_grid4$sample.fraction[i],
    ALPHA          = hyper_grid4$ALPHA[i]
  )
}, mc.cores = pipeline$grid_workers))

hyper_grid4[which.max(hyper_grid4$mean_TSS), ]

set.seed(6)
sing3T <- rf_SPlist(sing2, "impurity", 400, 6, 1, TRUE, 1, 0.5)
mean(unlist(sing3T)) #TSS ~0.46

## as above but with case weights so each resource group equally consumed in training data ##
# create list of lists; list within list has 3 objects: train, test, weights
singW <- spSP_2singleW(all, pipeline$rf_repeats, 0.7)

# new hypergrid to search
hyper_grid5 <- expand.grid(
  mtry = floor(n_features * c(.3, .5)),
  min.node.size = c(1, 5), 
  replace = c(TRUE, FALSE),                               
  sample.fraction = c(.63, .8),
  num.trees = c(400, 800),
  ALPHA = c(0.5, 0.7)
)

hyper_grid5$mean_TSS <- unlist(parallel::mclapply(seq_len(nrow(hyper_grid5)), function(i) {
  rf_w(
    rwSP           = singW,
    importance     = "impurity",
    num.trees      = hyper_grid5$num.trees[i],
    mtry           = hyper_grid5$mtry[i],
    min.node.size  = hyper_grid5$min.node.size[i],
    replace        = hyper_grid5$replace[i],
    sample.fraction= hyper_grid5$sample.fraction[i],
    ALPHA          = hyper_grid5$ALPHA[i]
  )
}, mc.cores = pipeline$grid_workers))

hyper_grid5[which.max(hyper_grid5$mean_TSS), ]

# 
set.seed(8)
singW <- spSP_2singleW(all, pipeline$rf_repeats, 0.7)
singWrep <- rf_wTab(singW, "impurity", 600, 3, 1, FALSE, 1, 0.5) # rwSP, importance, num.trees, mtry, min.node.size, replace, sample.fraction, ALPHA
mean(singWrep[[1]])

# combined tables
tabs_added <- Reduce(`+`, singWrep[[2]][seq_len(pipeline$rf_repeats)])
tabs_mean <- tabs_added/pipeline$rf_repeats

# calculate TSS for each subtable
print(paste("detritus" ,TSS(tabs_mean[, , "detritus"]), sep = " : "))
print(paste("invertebrates" ,TSS(tabs_mean[, , "invertebrates"]), sep = " : "))
print(paste("plankton" ,TSS(tabs_mean[, , "plankton"]), sep = " : "))
print(paste("plants/algae" ,TSS(tabs_mean[, , "plants/algae"]), sep = " : "))
print(paste("vertebrates" ,TSS(tabs_mean[, , "vertebrates"]), sep = " : "))

## include duplicates with weighting in training data, but only unique combinations in testing data
set.seed(8)
dubsing <- dubsingWE(all, pipeline$rf_repeats, 0.7) # use dubsingW or dubsingWE, depending on how to weight
dubsingRF <- rf_wTab(dubsing, "impurity", 600, 3, 1, FALSE, 1, 0.5)
mean(dubsingRF[[1]]) #TSS ~0.48

# hyper grid search
# new hypergrid to search
hyper_grid6 <- expand.grid(
  mtry = floor(n_features * c(.3, .5)),
  min.node.size = c(1, 6), 
  replace = c(TRUE, FALSE),                               
  sample.fraction = c(.63, .8),
  num.trees = c(400, 800),
  ALPHA = c(0.5, 0.7)
)

hyper_grid6$mean_TSS <- unlist(parallel::mclapply(seq_len(nrow(hyper_grid6)), function(i) {
  rf_w(
    rwSP           = dubsing,
    importance     = "impurity",
    num.trees      = hyper_grid6$num.trees[i],
    mtry           = hyper_grid6$mtry[i],
    min.node.size  = hyper_grid6$min.node.size[i],
    replace        = hyper_grid6$replace[i],
    sample.fraction= hyper_grid6$sample.fraction[i],
    ALPHA          = hyper_grid6$ALPHA[i]
  )
}, mc.cores = pipeline$grid_workers))

set.seed(9)
dubsingW1 <- dubsingW(all, pipeline$rf_repeats, 0.7)
dubsingRFw <- rf_wTab(dubsingW1, "impurity", 800, 3, 3, FALSE, 0.8, 0.5)
mean(dubsingRFw[[1]]) #TSS ~0.47

set.seed(11)
dubsing <- dubsingWE(all, pipeline$rf_repeats, 0.7)
dubsingRF <- rf_wTab(dubsing, "impurity", 800, 3, 3, FALSE, 0.8, 0.5)
mean(dubsingRF[[1]]) #TSS ~0.48

# check performance by resource type
# combine tables
tabs_added <- Reduce(`+`, dubsingRF[[2]][seq_len(pipeline$rf_repeats)])
tabs_mean <- tabs_added/pipeline$rf_repeats

# calculate TSS for each subtable
print(paste("detritus" ,TSS(tabs_mean[, , "detritus"]), sep = " : "))
print(paste("invertebrates" ,TSS(tabs_mean[, , "invertebrates"]), sep = " : "))
print(paste("plankton" ,TSS(tabs_mean[, , "plankton"]), sep = " : "))
print(paste("plants/algae" ,TSS(tabs_mean[, , "plants/algae"]), sep = " : "))
print(paste("vertebrates" ,TSS(tabs_mean[, , "vertebrates"]), sep = " : "))

# train on full data, apply to each Devonian community
allMod <- dubsingWE(all, 1, 1) # all modern data and creates weight vector
allMod[[1]][[1]]$interact <- as.numeric(as.character(allMod[[1]][[1]]$interact))

set.seed(27)
modRF <- ranger(
      formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD + PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape,
      data            = allMod[[1]][[1]],
      probability     = TRUE,
      importance      = "impurity",
      num.trees         = 800,
      mtry            = 3,
      min.node.size   = 3,
      replace         = FALSE,
      sample.fraction = 0.8,
      verbose         = FALSE,
      seed            = 123,
      respect.unordered.factors = 'order',
      case.weights    = allMod[[1]][[3]],
      num.threads     = pipeline$threads
      )
    
# Devonian data and fix names
 dev <- traits[traits$time=="Devonian",]
 dev$time <- NULL

# restrict to columns and expand to include resource options
resource_group <- c("detritus", "invertebrates",  "plankton",  "plants/algae",   "vertebrates")
sp <- dev$Species
dev_grid <- expand.grid(sp, resource_group)
names(dev_grid) <- c("Species","resource_group")
dev_grid <- merge(dev_grid, dev, by="Species",all.x=T) 

# need to have all predictors in same structure, and no new factor levels (1 level of eye pos
# [front-facing] and 1 of caudal fin [leptocercal/diphycercal] missing)
# only Bothriolepis canadensis has front-facing eyes, and could also be described as
# "raised/top of head" so switch - done in code 3_tidy and combine
# coelocanths have leptocercal (modified diphyccercal) - protocercal also diphycercal,
# so change both to diphycercal
# check using table(names(table(dev_grid$caudal.fin.shape))%in%names(table(allMod[[1]][[1]]$caudal.fin.shape)))
dev_grid$resource_group <- as.character(dev_grid$resource_group)
dev_grid$eye.position[dev_grid$eye.position=="front-facing"] <- "raised/top of head"
dev_grid$caudal.fin.shape[dev_grid$caudal.fin.shape=="leptocercal"] <- "diphycercal" #change to more commonly used name

# make predictions
preds <- predict(modRF, data = dev_grid)
predicted_probs <- preds$predictions
predicted_class <- ifelse(predicted_probs[, 2] > 0.5, 1, 0)
dev_preds <- cbind(dev_grid,predicted_class)

# reorder columns for saving
nms <- c("Species", "resource_group","predicted_class", "BodyShapeI", "BodyShapeII", "TL", "HL", "ED", "POL", "BD", "PosofMouth", 
         "mandible", "eye.position", "spiracle", "caudal.fin.shape")
dev_preds <- dev_preds[,nms]
names(dev_preds)[names(dev_preds)=="predicted_class"] <- "consumes"

# stomach-content data to compare
dd <- read.csv("data/diet/diet_data.csv")
dd <- dd[dd$location%in%c("Gogo","Gogo Formation","Miguasha"),] #all of the observed interactions with fish and invertebrates were predicted (see diet_data in Devonian diets). However, Mimipiscis toombsi only predicted to eat invertebrates (observed to eat conodonts, a vertebrates)

# save for sharing
write.csv(dev_preds, "out/dev_preds28Aug26.csv",  row.names = FALSE) 

# feed from all resource groups?
table(dev_preds$resource_group,dev_preds$consumes) # yes

# on how many resources each species feeds? (Dev versus modern)
fdiv <- aggregate(dev_preds$consumes,by=list(dev_preds$Species), FUN=sum)
names(fdiv) <- c("species","food_groups")
saveRDS(fdiv, "out/Devonian_predicted_resource_groups16Dec.rds")

fdiv_mod <- allMod[[1]][[1]]
fdiv_mod <- fdiv_mod[,c("consumer","resource_group","interact")]
fdiv_mod <- fdiv_mod[fdiv_mod$interact==1,]
fdiv_mod <- unique(fdiv_mod)
fdiv_mod <- aggregate(fdiv_mod$interact, by = list(fdiv_mod$consumer), FUN = sum)
names(fdiv_mod) <- c("species", "food_groups")
saveRDS(fdiv_mod, "out/mod_observed_resource_groups1Sept26.rds")

# proportion of species
tbDev <- table(fdiv$food_groups)/length(unique(fdiv$species))
tbMod <- table(fdiv_mod$food_groups)/length(unique(fdiv_mod$species))

# plot
# combine 2 tables into matrix
yvals <- rbind(tbMod, tbDev)
saveRDS(yvals, "out/mod_observed_dev_tab1Sept26.rds")

pdf("figs/modern (observed) vs Devonian.pdf")

# create side-by-side barplot
bp <- barplot(
  yvals,
  beside = TRUE,
  col = c("skyblue", "orange"),
  xlab = "# food groups consumed",
  ylab = "Prop. of fish sp.",
  main = "",
  ylim = c(0, max(yvals)*1.1)   
)

abline(h = 0, lwd = 2)           

# add legend
legend("topright", legend = c("modern (observed)", "Devonian (predicted)"), 
       fill = c("skyblue", "orange"))
dev.off()

mean(fdiv$food_groups) # Devonian
mean(fdiv_mod$food_groups) # modern
dgroups <- fdiv
dgroups$time <- "Dev"
mgroups <- fdiv_mod
mgroups$time <- "mod"

# add community data
# info linking Devonian fish to communities
devcom <- data.frame(read_excel("data/traits/Devonian_traits_and_taxonomy-with Canowindra_v1.xlsx"))
devcom <- devcom[, c("taxon", "site")]

# function to tidy so can merge
clean_text_base <- function(x){
  x <- iconv(x, to = "ASCII//TRANSLIT")                  # accents → ASCII
  x <- trimws(gsub("\\s+", " ", x))                      # trim + squish
  gsub("[^A-Za-z0-9 \\-\\.'/,]", "", x)                  # remove specials
}
# tidy 
devcom[] <- lapply(devcom, function(col){
  if (is.character(col)) {
    clean_text_base(col)
  } else if (is.factor(col)) {
    factor(clean_text_base(as.character(col)))
  } else col
})
dgroups[] <- lapply(dgroups, function(col){
  if (is.character(col)) {
    clean_text_base(col)
  } else if (is.factor(col)) {
    factor(clean_text_base(as.character(col)))
  } else col
})
# remove ALL periods
devcom$taxon <- gsub("\\.", "", devcom$taxon)        

# merge
dgroups <- merge(dgroups,devcom, by.x = 'species', by.y = "taxon", all.x = TRUE)
dgroups$site[dgroups$species=="Torosteus sp"] <- "Gogo"

# add habitat and climate zone data
dgroups$habitat <- ifelse(dgroups$site=="Gogo", "reef",
                          ifelse(dgroups$site=="Canowindra", "fresh water", "estuary"))
dgroups$climate <- ifelse(dgroups$site=="Gogo"|dgroups$site=="Miguasha", "tropical", "temperate/sub-tropical")
                         
# do same for modern 
folder_path <- "data/traits/"
rds_files <- list.files(path = folder_path, pattern = "\\.[rR][dD][sS]$", full.names = TRUE)
data_list <- vector("list", length(rds_files))
names(data_list) <- tools::file_path_sans_ext(basename(rds_files))

for (i in seq_along(rds_files)) {
  file <- rds_files[i]
  file_name <- tools::file_path_sans_ext(basename(file))
  obj <- readRDS(file)

  if (inherits(obj, "data.frame")) {
    obj$file_name <- file_name
  }
  
  data_list[[file_name]] <- obj
}

# cut to species and site and combine
spsi <- function(x) { x <- x[,c("Species","file_name")]
                      names(x) <- c("species", "site")
                      return(x)}
mdets <- lapply(data_list, spsi)
mdets <- do.call(rbind,mdets)
mdets$time <- "mod"
mdets$habitat <- ifelse(mdets$site%in%c("traits_Caribbean","traits_Chile_reef"), "reef",
                        ifelse(mdets$site%in%c("Santa_Cruz_Channel","traits_Ythan"),"estuary", "fresh water"))
mdets$climate <- ifelse(mdets$site%in%c("Santa_Cruz_Channel","traits_BracoMorto", "traits_Caribbean"), "tropical", "temperate/sub-tropical")
mgroups <- merge(mdets, fdiv_mod, by = "species", all.x = T)
mgroups <- mgroups[,names(dgroups)]
fgroups <-rbind(dgroups,mgroups)

########################################################################################
# drop 1 modern community and predict, then do for other communities
# try removing number of species and make predictions, repeat until all have predictions

# 7 communities 
comms <- c("bm","cb","ci","lr","np","sc","yt")

# apply: list of 7 elements (for 7 communities); each has $train, $test, $weights
set.seed(321)
splits <- setNames(lapply(comms, function(comm) community_drop(all, comm)), comms)

# split by species, 70% training, 30% testing and keep predictions
splits_by_species <- dubsingWE_cover(all, group = "consumer", test_prop = 0.3, seed = 123)

set.seed(123)

res_sp <- rf_wTab_preds(
  rwSP = splits_by_species,               
  importance = "impurity",     
  num.trees = 800,
  mtry = 3,
  min.node.size = 1,
  replace = FALSE,
  sample.fraction = 0.63,
  ALPHA = 0.5
)

res_sp$TSS

# combine, recalculate TSS (from observed versus predicted across 4 sets);
# compare predictions to (a) observed and (b) Devonian (like earlier plots)
res_test <- do.call(rbind, res_sp$predictions)

# identify species that currently have all 0 predictions
# Keep the held-out predictions unchanged. A post-hoc all-zero adjustment
# would invalidate the held-out performance estimate and bias diet breadth.
res_test <- res_test[, c("consumer", "resource_group", "interact", "pred")] # includes duplicate records for species in > 1 community
perf_tab <- table(Predicted = res_test$pred, Actual = res_test$interact)
TSS(perf_tab) # TSS = 0.5
sum(res_test$pred == res_test$interact, na.rm = TRUE)/dim(res_test)[1]*100 # 75% correct

# species with no predictions?
sp_inc <- unique(res_test$consumer[res_test$pred==1])
missP <- all[!all$consumer%in%sp_inc,]

# resources species feed on; Dev versus modern
fdiv_mod2 <- res_test[,c("consumer","resource_group","pred")]
fdiv_mod2 <- fdiv_mod2[fdiv_mod2$pred==1,]
fdiv_mod2 <- unique(fdiv_mod2)
fdiv_mod2 <- aggregate(fdiv_mod2$pred, by = list(fdiv_mod2$consumer), FUN = sum)
names(fdiv_mod2) <- c("species", "food_groups")

saveRDS(fdiv_mod2, "out/mod_predicted_resource_groups1Sept26.rds")

# proportion of species
tbMod2 <- table(fdiv_mod2$food_groups)/length(unique(fdiv_mod2$species))

# plot
# combine 2 tables into matrix
yvals2 <- rbind(tbMod2, tbDev)

# save
saveRDS(yvals2, "out/mod_predicted_dev_tab1Sept26.rds")

pdf("figs/modern (predicted) vs Devonian.pdf")

# side-by-side barplot
barplot(yvals2, 
        beside = TRUE, 
        col = c("skyblue", "orange"), 
        xlab = "# food groups consumed", 
        ylab = "prop. fish spp.", 
        main = "",
        ylim = c(0, max(yvals2)*1.1)   
)

abline(h = 0, lwd = 2) 

# add legend
legend("topright", legend = c("modern (predicted)", "Devonian (predicted)"), 
       fill = c("skyblue", "orange"))
dev.off()

mean(fdiv_mod2$food_groups)
mean(fdiv$food_groups) # when imputed, modern communities have slightly narrower diet
# breadths than Devonian fish

########################################################################################
# info linking Devonian fish to communities
devcom <- data.frame(read_excel("data/traits/Devonian_traits_and_taxonomy-with Canowindra_v1.xlsx"))
devcom <- devcom[, c("taxon", "site")]
devcom$taxon <- gsub("[^A-Za-z ]", "", devcom$taxon)
devcom$taxon <- trimws(devcom$taxon)
fdiv3 <- merge(fdiv,devcom, by.x = 'species', by.y = "taxon", all.x = TRUE)

# add habitat
fdiv3$habitat <- ifelse(fdiv3$site=="Gogo", "reef", ifelse(fdiv3$site=="Canowindra", "freshwater", "estuary"))

# do same for both modern datasets; community to species information
folder_path <- "data/traits/"
rds_files <- list.files(path = folder_path, pattern = "\\.[rR][dD][sS]$", full.names = TRUE)

data_list <- vector("list", length(rds_files))
names(data_list) <- tools::file_path_sans_ext(basename(rds_files))

for (i in seq_along(rds_files)) {
  file <- rds_files[i]
  file_name <- tools::file_path_sans_ext(basename(file))
  obj <- readRDS(file)
  
  if (inherits(obj, "data.frame")) {
    obj$file_name <- file_name
  }
  
  data_list[[file_name]] <- obj
}

# keep (and order) columns needed
trimmed <- lapply(data_list,function(x) {x <- x[,c("Species", "file_name")]})
trimmed <- data.frame(do.call(rbind, trimmed))
colnames(trimmed) <- c("species", "community")
trimmed$community <- ifelse(trimmed$community=="Santa_Cruz_Channel", "Santa Cruz Channel", 
                            ifelse(trimmed$community=="traits_BracoMorto", "Braço Morto\nAcima and Abaixo",
                                   ifelse(trimmed$community=="traits_Caribbean", "Caribbean Reefs",
                                          ifelse(trimmed$community=="traits_Chile_reef", "Chile Reefs",
                                                 ifelse(trimmed$community=="traits_Little_Rock_Lake", "Little Rock Lake",
                                                        ifelse(trimmed$community=="traits_Nepean", "Nepean River", "Ythan Estuary"))))))

# observed data
modOb <- merge(trimmed, fdiv_mod, by = "species", all.x = TRUE)
modOb <-modOb[complete.cases(modOb), ]

# any interactions dropped?
fdiv_mod$species[!fdiv_mod$species%in%modOb$species]

# predicted data
modPr <- merge(trimmed, fdiv_mod2, by = "species", all.x = TRUE)
modPr <-modPr[complete.cases(modPr), ]

# any interactions dropped?    
fdiv_mod2$species[!fdiv_mod2$species%in%modPr$species]

# add habitat type 
modOb$habitat <- ifelse(modOb$community%in%c("Braço Morto\nAcima and Abaixo","Little Rock Lake", "Nepean River"), "freshwater",
                        ifelse(modOb$community%in%c("Caribbean Reefs","Chile Reefs"), "reef", "estuary"))
modPr$habitat <- ifelse(modPr$community%in%c("Braço Morto\nAcima and Abaixo","Little Rock Lake", "Nepean River"), "freshwater",
                        ifelse(modPr$community%in%c("Caribbean Reefs","Chile Reefs"), "reef", "estuary"))
# add climate
modOb$climate <- ifelse(modOb$community%in%c("Braço Morto\nAcima and Abaixo","Caribbean Reefs","Santa Cruz Channel"), "tropical", "temperate")
modPr$climate <- ifelse(modPr$community%in%c("Braço Morto\nAcima and Abaixo","Caribbean Reefs","Santa Cruz Channel"), "tropical", "temperate")

# split by site
ModOb <- table(modOb$community, modOb$food_groups)/rowSums(table(modOb$community, modOb$food_groups))
ModPr <- table(modPr$community, modPr$food_groups)/rowSums(table(modPr$community, modPr$food_groups))

# Devonian needs communities added
names(fdiv3)[names(fdiv3)=="site"] <- "community"
DevPr <- table(fdiv3$community, fdiv3$food_groups)/rowSums(table(fdiv3$community, fdiv3$food_groups))

# add climate
fdiv3$climate <- ifelse(fdiv3$community=="Canowindra", "temperate", "tropical")

# plots by habitat, community, climate zone
bcomb1 <- fdiv3
bcomb1$time <- "Devonian"
bcomb2Ob <- modOb
bcomb2Ob$time <- "modern"
bcomb2Pr <- modPr
bcomb2Pr$time <- "modern"

bcombOb <- rbind(bcomb1,bcomb2Ob[,names(bcomb1)])
bcombPr <- rbind(bcomb1,bcomb2Pr[,names(bcomb1)])


mod_obs1 <- clmm(as.factor(food_groups) ~ time + habitat + climate + (1|community), 
          data = bcombOb)
summary(mod_obs1)
mod_no_habitat <- update(mod_obs1, . ~ . - habitat)
anova(mod_obs1, mod_no_habitat) # NS
mod_no_time <- update(mod_obs1, . ~ . - time)
anova(mod_obs1, mod_no_time) # p = 0.02396
mod_no_climate <- update(mod_obs1, . ~ . - climate)
anova(mod_obs1, mod_no_climate) # NS

# check effects
emt <- emmeans(mod_obs1, ~ time)
pairs(emt) # modern > Devonian
emh <- emmeans(mod_obs1, ~ habitat)
pairs(emh)  # estuary > freshwater > reef
emc <- emmeans(mod_obs1, ~ climate)
pairs(emc) # tropical > temperate

mod_pred <- clmm(as.factor(food_groups) ~ time + habitat + climate + (1|community), 
                data = bcombPr)

# predicted data can have no estimable between-community variance; in
# that boundary case, clmm Hessian is singular and emmeans cannot obtain
# standard errors, so use equivalent fixed-effects ordinal model
pred_community_var <- as.numeric(VarCorr(mod_pred)$community[1, 1])
if (is.finite(pred_community_var) && pred_community_var <= 1e-8) {
  warning("community variance is effectively zero; refitting mod_pred without the random effect")
  mod_pred <- clm(as.factor(food_groups) ~ time + habitat + climate,
                  data = bcombPr)
}

mod_no_habitat <- update(mod_pred, . ~ . - habitat)
anova(mod_pred, mod_no_habitat) 
mod_no_time <- update(mod_pred, . ~ . - time)
anova(mod_pred, mod_no_time) 
mod_no_climate <- update(mod_pred, . ~ . - climate)
anova(mod_pred, mod_no_climate)
emp <- emmeans(mod_pred, ~ time)
pairs(emp) # nodern < Devonian
emh <- emmeans(mod_pred, ~ habitat)
pairs(emh)  # freshwater > estuary > reef
emc <- emmeans(mod_pred, ~ climate)
pairs(emc) # tropical > temperate

# analyses at community rather than species level
obsagg <- aggregate(as.numeric(bcombOb$food_groups), by = list(bcombOb$community,bcombOb$habitat,bcombOb$climate,bcombOb$time), FUN = mean)
names(obsagg) <- c("community", "habitat", "climate", "time", "mean_breadth")
obs_DB_LM <- lm(obsagg$mean_breadth ~ obsagg$time + obsagg$habitat + obsagg$climate)
obs_LM_comp <- drop1(obs_DB_LM, test = "F") # nothing comes important

pragg <- aggregate(as.numeric(bcombPr$food_groups), by = list(bcombPr$community,bcombPr$habitat,bcombPr$climate,bcombPr$time), FUN = mean)
names(pragg) <- c("community", "habitat", "climate", "time", "mean_breadth")
pr_DB_LM <- lm(pragg$mean_breadth ~ pragg$time + pragg$habitat + pragg$climate)
pr_LM_comp <- drop1(pr_DB_LM, test = "F") # climate comes out as important

# difficult to know if LM assumptions met due to ↓ n; use Freedman–Lane permutation test
# assesses importance (partial effect) of each predictor by comparing full model (LM) versus
# reduced model (reduced model with focal predictor removed), using ANOVA(reduced_mod, full_mod);
# residuals from reduced model shuffled and added;back to fitted values to remove effect
# (if any) of focal predictor variable; both full and reduced models refitted to shuffled data,
# and refitted models compared; permutation/randomisation step repeated (10,000 times)
# and p calculated based on proportion of times random/reshuffled F statstic ≥ observed F

# function for running test
source("scripts/Freedman-Lane function.R")

set.seed(7)
perm_climate <- perm_lm_fl(
  full_formula    = mean_breadth ~ time + habitat + climate,
  reduced_formula = mean_breadth ~ time + habitat,
  data = obsagg,
  n_perm = pipeline$permutation_repeats
)
paste("F = ", perm_climate$F_obs,"; p = ", perm_climate$p_perm, sep = "") 

# time (controlling for habitat + climate)
set.seed(2)
perm_time <- perm_lm_fl(
  full_formula    = mean_breadth ~ time + habitat + climate,
  reduced_formula = mean_breadth ~ habitat + climate,
  data = obsagg,
  n_perm = pipeline$permutation_repeats
)
paste("F = ", perm_time$F_obs,"; p = ", perm_time$p_perm, sep = "") 

# habitat (controlling for time + climate)
set.seed(6)
perm_habitat <- perm_lm_fl(
  full_formula    = mean_breadth ~ time + habitat + climate,
  reduced_formula = mean_breadth ~ time + climate,
  data = obsagg,
  n_perm = pipeline$permutation_repeats
)
paste("F = ", perm_habitat$F_obs,"; p = ", perm_habitat$p_perm, sep = "") 

# Freedman-Lane test applied to modern predicted
# climate (controlling for time + habitat)
set.seed(9)
perm_climate <- perm_lm_fl(
  full_formula    = mean_breadth ~ time + habitat + climate,
  reduced_formula = mean_breadth ~ time + habitat,
  data = pragg,
  n_perm = pipeline$permutation_repeats
)
paste("F = ", perm_climate$F_obs,"; p = ", perm_climate$p_perm, sep = "") 

mod_climate_pr <- lm(mean_breadth ~ time + habitat + climate, data = pragg)
summary(mod_climate_pr)

# time (controlling for habitat + climate)
set.seed(5)
perm_time <- perm_lm_fl(
  full_formula    = mean_breadth ~ time + habitat + climate,
  reduced_formula = mean_breadth ~ habitat + climate,
  data = pragg,
  n_perm = pipeline$permutation_repeats
)
paste("F = ", perm_time$F_obs,"; p = ", perm_time$p_perm, sep = "") 

# habitat (controlling for time + climate)
set.seed(3)
perm_habitat <- perm_lm_fl(
  full_formula    = mean_breadth ~ time + habitat + climate,
  reduced_formula = mean_breadth ~ time + climate,
  data = pragg,
  n_perm = pipeline$permutation_repeats
)
paste("F = ", perm_habitat$F_obs,"; p = ", perm_habitat$p_perm, sep = "") 


############################################################
# interactions only (remove non-interactions)
mod_pred_eat <- unique(res_test[res_test$pred==1,names(res_test)%in%c("consumer","resource_group")])
Dev_pred_eat <- dev_preds[dev_preds$consumes==1, names(dev_preds)%in%c("Species","resource_group")]
names(Dev_pred_eat) <- names(mod_pred_eat)
mod_pred_eat_obs <- unique(res_test[res_test$interact==1,names(res_test)%in%c("consumer","resource_group")])

# proportion of fish species feeding from each group
tbModG <- table(mod_pred_eat$resource_group)/length(unique(mod_pred_eat$consumer))
tbDevG <- table(Dev_pred_eat$resource_group)/length(unique(Dev_pred_eat$consumer))
tbModGobs <- table(mod_pred_eat_obs$resource_group)/length(unique(mod_pred_eat_obs$consumer))

# plots Dev vs modern (modern obs and pred)
yvals3 <- rbind(tbModGobs,tbDevG)
yvals4 <- rbind(tbModG,tbDevG)

pdf("figs/modern (observed) vs Devonian food groups.pdf")

# side-by-side barplot
barplot(yvals3, 
        beside = TRUE, 
        col = c("skyblue", "orange"), 
        xlab = "food groups consumed", 
        ylab = "Prop. of fish sp.", 
        main = "",
        ylim = c(0, max(yvals3)*1.1)   
)

abline(h = 0, lwd = 2) 

# add legend
legend("topright", legend = c("modern (observed)", "Devonian (predicted)"), 
       fill = c("skyblue", "orange"))
dev.off()

pdf("figs/modern (predicted) vs Devonian food groups.pdf")

# side-by-side barplot
barplot(yvals4, 
        beside = TRUE, 
        col = c("skyblue", "orange"), 
        xlab = "food groups consumed", 
        ylab = "Prop. of fish sp.", 
        main = "",
        ylim = c(0, max(yvals4)*1.1)   
)

abline(h = 0, lwd = 2) 

# Add a legend
legend("topright", legend = c("modern (predicted)", "Devonian (predicted)"), 
       fill = c("skyblue", "orange"))
dev.off()

# statistically test for differences
# logistic regressions on each resource group separately
mod01 <- res_test
mod01$cmb <- paste(mod01$consumer,mod01$resource_group)
mod01 <- mod01[!duplicated(mod01$cmb),]
mod01$cmb <- NULL
dev01 <- dev_preds[,names(dev_preds)%in%c("Species","resource_group","consumes")]

# split based on resource groups
split_mod <- split(mod01, mod01$resource_group)
split_dev <- split(dev01, dev01$resource_group)

# add time column 
add_col <- function(x, name, value){
  x[[name]] <- value
  return(x)
}

split_mod <- lapply(split_mod, add_col, name = "time", value = "modern")
split_dev <- lapply(split_dev, add_col, name = "time", value = "Devonian")

# convert split_mod to data.frames rather than tibbles
split_mod <- lapply(split_mod, as.data.frame)

# split mod observed and predicted
split_mod_ob <- lapply(split_mod, function(x) x[,names(x)%in%c("consumer","resource_group", "interact","time")])
split_mod_pred <- lapply(split_mod, function(x) x[,names(x)%in%c("consumer","resource_group", "pred","time")])

#fix some names so dataframes can be combined
split_mod_pred <- lapply(split_mod_pred, function(x) {
  names(x)[names(x)=="pred"] <- "interact"
  return(x)})
split_dev <- lapply(split_dev, function(x){
  names(x) <- c("consumer", "resource_group", "interact", "time" )
  return(x)
})

# combine mod and dev for each resource group separately
combined_list_mob <- mapply(rbind,
                        split_mod_ob,
                        split_dev,
                        SIMPLIFY = FALSE)

combined_list_mpr <- mapply(rbind,
                            split_mod_pred,
                            split_dev,
                            SIMPLIFY = FALSE)

# add habitat, climate, and community back into each
# get relationship df from earlier lmer
dets <- bcombOb[, names(bcombOb)%in%c("species", "community", "habitat", "climate")]
names(dets)[names(dets)=="species"] <- "consumer"

# merging function
mrg <- function (x,y,By){
  z <- merge(x,y,by=By, all.x = T, all.y=T)
  return(z)
}
combined_list_mobD <- lapply(combined_list_mob, mrg, y = dets, By = "consumer")
combined_list_mprD <- lapply(combined_list_mpr, mrg, y = dets, By = "consumer")

saveRDS(combined_list_mobD, "out/comb_obs.rds")
saveRDS(combined_list_mprD, "out/comb_predict.rds")
