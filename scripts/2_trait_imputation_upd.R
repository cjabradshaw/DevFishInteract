## Predicting Devonian fish interactions from modern networks
## John Llewelyn
## Corey Bradshaw

# adds taxonomic information and runs missForest to impute missing trait data using both traits and taxonomic information

# required libraries
library(readxl)
library(dplyr)
library(tidyr)
library(missForest)

# set working directory
root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
setwd(file.path(project_root, "data"))

# read in trait & taxonomy data 
traits <- read_excel("traits/Devonian_traits_and_taxonomy-with Canowindra_v1.xlsx")
tax <- read_excel("taxonomy/taxonomy.xlsx")

# remove traits not needed for analyses 
# adjusted for traits to include
traits <- traits[, setdiff(names(traits),c("similar-shaped extant species","site","specimen number","lit/Reference","different max. total length", "pre-caudal length if different from standard length",
                   "body shape","lungs", "caudal_fin_shape_known_inferred", "caudal height", "unpaired fins", "mouth gape length", "stomach contents", "NOTES", "genus", "family", "order", "superorder/subclass"))]

# add higher taxonomic groupings
# adjusted for species because might be more groups
tax$supertree1 <- ifelse(tax$class=="Sarcopterygii"|tax$class=="Actinopterygii", "Sarcopt-Actinopt",
                         ifelse(tax$class=="Acanthodii"|tax$class=="Chondrichthyes", "Acanth-Chondri",tax$class))

tax$supertree2 <- ifelse(tax$class=="Placodermi"|tax$supertree1=="Sarcopt-Actinopt"|tax$supertree1=="Acanth-Chondri", 
                         "pelvic_fin_grp", tax$class)

tax$supertree3 <- ifelse(tax$class=="Osteostraci"|tax$supertree2=="pelvic_fin_grp", 
                         "osteo_and_higher", "basal_fish")

# combine taxonomic and trait data
traits <- merge(traits, tax, by = "taxon", all.x = TRUE)

# NAs by species
missing <- data.frame(taxon = traits$taxon, NAs = as.numeric(rowSums(is.na(traits))))

# Kapitany sarcopt does not have any of  needed traits
# remove from analysis because not enough information to guide RF
traits <- traits[traits$taxon!="Kapitany sarcopt",]

# fix BodyShapeI - fusiform had been split into 2 groups
traits$`body shape I (saggital plane)` <- gsub("[^a-zA-Z0-9 / -]", "", traits$`body shape I (saggital plane)`)
traits$`body shape I (saggital plane)`[traits$`body shape I (saggital plane)`=="fusiform / normal"] <-  "fusiform/normal"
traits$`body shape I (saggital plane)`[traits$`body shape I (saggital plane)`=="short and / or deep"] <-  "short and/or deep"

# fix mandible data
traits$mandible[traits$taxon=="Kapitany sarcopt"] <- "present"

# ensure numeric columns numeric; replace "-" with NA, and remove c. from numeric columns
nums <- c("total length", "standard length", "head length", "pre-orbital length (snout length)", 
          "body depth (body height)", "eye size (diameter)")
traits[] <- lapply(traits, function(x) ifelse(x == "-", NA, x))
traits[] <- lapply(traits, function(x) gsub("c\\.", "", x))
traits[nums] <- lapply(traits[nums], as.numeric)
traits[!names(traits)%in%nums] <- lapply(traits[!names(traits)%in%nums], as.factor)

# missing per column
na_perc <- function(x) {
  mis <- table(is.na(x))[2]/length(x)*100
  mis <- ifelse(is.na(mis), 0, mis)
  return(mis)}
mis <- data.frame(trait=names(traits),missingPerc=unlist(lapply(traits,na_perc)))

# missing per family
missing_family <- function(df, grp) {
  df %>% 
    gather(key = "trait", value = "value", -!!grp) %>% 
    group_by(!!grp) %>% 
    summarise(proportion_NA = mean(is.na(value)))
}

# missing per species
missSp <-  data.frame(species=as.character(traits$taxon),prop_miss=rowMeans(is.na(traits[,])))

# list of species with few traits/taxonomic info
remSp <- missSp$species[missSp$prop_miss>0.52]

# missing overall and per community
MBS <- traits[,which(names(traits)=="total length"):which(names(traits)=="caudal fin shape (koaw.org)")]
MBS <- MBS[,!names(MBS)%in%c("standard length","mandible","teeth")]
table(is.na(MBS))[2]/(table(is.na(MBS))[1]+table(is.na(MBS))[2]) # proportion missing overall: 0.16

# function: proportion missing across data.frame or matrix
propMiss <- function(x) {
  m <- is.na(x)
  sum(m) / length(m)
}

# split MBS by site and apply propMiss to each site-specific subset
sapply(split(MBS, traits$site), propMiss) #miss props: Canowindra = 0.17; Gogo = 0.22; Miguasha = 0

## impute traits using missforest
# get dataset with traits used in imputation
#need to drop genus because too many categories for missForest to handle
traitsT <- traits[,setdiff(names(traits),c("taxon","site","genus","family", "teeth"))]

set.seed(11)
imputed_data <- missForest(traitsT, variablewise = TRUE)
cbind(names(traitsT),imputed_data$OOBerror)

# scale numeric columns to return NRMSEs
# identify numeric columns
numeric_cols <- names(traitsT)[ sapply(traitsT, is.numeric) ]

# save mean and SD for each numeric column
scaling_means <- sapply(traitsT[ , numeric_cols], mean, na.rm = TRUE)
scaling_sds   <- sapply(traitsT[ , numeric_cols], sd, na.rm = TRUE)

# scale numeric columns
traitsT_scaled <- traitsT
traitsT_scaled[ , numeric_cols ] <- scale(traitsT[ , numeric_cols ])

# run missForest on scaled data
set.seed(11)
imputed_scaled <- missForest(traitsT_scaled, variablewise = TRUE)
cbind(names(traitsT),imputed_scaled$OOBerror) # most good; POL, ED, teeth only moderate - drop teeth; need to improve others

# extract imputed (scaled) data:
imputed_scaled_data <- imputed_scaled$ximp

# back-transform numeric columns
imputed_unscaled_data <- imputed_scaled_data
imputed_unscaled_data[ , numeric_cols ] <- sweep(imputed_unscaled_data[ , numeric_cols ], 2, scaling_sds, `*`)
imputed_unscaled_data[ , numeric_cols ] <- sweep(imputed_unscaled_data[ , numeric_cols ], 2, scaling_means, `+`)

# put back taxon
imputed_unscaled_data <- cbind(traits$taxon, imputed_unscaled_data)
names(imputed_unscaled_data)[1] <- "taxon"

# optimise with number of taxonomic levels included; order columns so broadest taxonomy first
ord <- c("total length", "standard length", "head length", "pre-orbital length (snout length)", "body depth (body height)", "eye size (diameter)",  "body shape I (saggital plane)",
         "body shape II (transverse plane)", "mandible", "mouth position", "eye position", "spiracular", "caudal fin shape (koaw.org)","group" , "supertree3", "supertree2", 
         "supertree1", "class",  "superorder/subclass", "order")

traitsT <- traitsT[,ord]

# hyper grid to test combinations
hyper_grid <- expand.grid(
  colMax = c(14:19),
  mtry_frac = seq(0.4, 0.9, 0.05),
  ntrees = c(300)
)
hyper_grid$mtry = round((hyper_grid$colMax-3)*hyper_grid$mtry_frac)

# # what if group moved to end? -> performs no better
# nms <- c("total length", "standard length", "head length", "pre-orbital length (snout length)", "body depth (body height)",  
#          "eye size (diameter)", "body shape I (saggital plane)", "body shape II (transverse plane)", "mandible", "mouth position",  
#          "eye position", "spiracular", "caudal fin shape (koaw.org)", "supertree3","supertree2", "supertree1",                        
#          "class", "superorder/subclass", "order", "group" )
# traitsT <- traitsT[,nms]

# # commented out because this step takes a while
# set.seed(15)
# for(i in seq_len(nrow(hyper_grid))) {
#   # fit model for ith hyperparameter combination
#   imputed_data <- missForest(xmis = traitsT[,1:hyper_grid$colMax[i]],
#                              mtry = hyper_grid$mtry[i],
#                              ntree = hyper_grid$ntree[i])
#   print(i)
#   print(c(hyper_grid$colMax[i],hyper_grid$mtry[i],  hyper_grid$ntree[i], imputed_data$OOBerror))
#   # export OOB error
#   hyper_grid$NRMSE[i] <- imputed_data$OOBerror[1]
#   hyper_grid$PFC[i] <- imputed_data$OOBerror[2]
# }
# # scale and combine performance measures
# hyper_grid$NRMSE_scale <- scale(hyper_grid$NRMSE)
# hyper_grid$PFC_scale <- scale(hyper_grid$PFC)
# hyper_grid$comb_perf <- (hyper_grid$NRMSE_scale+hyper_grid$PFC_scale)/2
# hyper_grid$comb_perfWeighted <- (hyper_grid$NRMSE_scale*5+hyper_grid$PFC_scale*6)
# hyper_grid[which(hyper_grid$comb_perf==(min(hyper_grid$comb_perf))),c(1,3,4)]
# hyper_grid[which(hyper_grid$comb_perfWeighted==(min(hyper_grid$comb_perfWeighted))),c(1,3,4)]

# optimised at
# colMax   ntrees   mtry
#   18      300      14
# NRMSE      PFC
# 0.14   0.09 # Good performance

# best performance overall
set.seed(4)
bestM <- missForest(traitsT[,1:18],mtry = 14, ntree = 300)
bestM$OOBerror

# re-estimate for impossible numeric values (e.g.,standard length > total length; POL > HL)
traitsT2 <- bestM$ximp
traitsT2$`standard length` <- ifelse(traitsT2$`standard length`<=traitsT2$`total length`, traitsT2$`standard length`, NA)
traitsT2$'pre-orbital length (snout length)' <- ifelse(traitsT2$`pre-orbital length (snout length)`< traitsT2$`head length`, traitsT2$`pre-orbital length (snout length)`, NA)
set.seed(5)
bestM2 <- missForest(traitsT2[,1:18],mtry = 14, ntree = 300)
bestM2$OOBerror # does not matter that some standard length > total length; not using standard length

names_used <- names(traitsT2[,1:18])

# assign data from best model
data <- bestM2$ximp
data$taxon <- traits$taxon

# add site information back
site <- traits[,names(traits)%in%c("taxon","site")]
data <- merge(data,site,by="taxon",all.x=TRUE)

saveRDS(data, file.path(project_root, "out", "Mig&GoImp.RDS"))
