## Predicting Devonian fish interactions from modern networks
## John Llewelyn
## Corey Bradshaw

# adds taxonomic information and runs missForest to impute missing trait data using both traits and taxonomic information
# merge modern interaction data with trait data, 
# make 2 sets: 1 keeping detail and 1 where fish species as a resource grouped in a fish-pooled node
# restrict to only fish as consumers

# set wd
root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
setwd(project_root)

# get interaction data for modern fish from 7 communities
source(file.path(project_root, "scripts", "1_combine and tidy modern interactions_upd.R"))

# get trait data for modern fish
# Set folder path
setwd(file.path(project_root, "data", "traits"))

# list all RDS files in folder
rds_files <- list.files(pattern = "\\.[rR][dD][sS]$", full.names = TRUE)

# read all RDS files into a list
# initialize empty list to store data
data_list <- list()

for (file in rds_files) {
  # Read the .rds file
  data <- readRDS(file)
  
   # extract  file name (without extension)
  file_name <- tools::file_path_sans_ext(file)

  # add data to list
  data_list[[file_name]] <- data
}

# use function to keep (and order) columns needed
trimmed <- lapply(data_list,function(x) {x <- x[,c("Species","BodyShapeI","BodyShapeII","TL","SL","HL","ED",
                                                   "POL","BD","PosofMouth","mandible","eye.position","spiracle",
                                                   "caudal.fin.shape")]})

# get species names and sites to identify those with missing interaction data
traits2_list <- lapply(names(trimmed), function(nm) {
  df <- trimmed[[nm]]
  df$source_file <- basename(nm)   # drops the full path, keeps last bit
  df
})
traits2 <- do.call(rbind, traits2_list)
traits2 <- as.data.frame(traits2)
traits2 <- traits2[,c("Species","source_file")]
names(traits2) <- c("Species", "community")

saveRDS(traits2, file.path(project_root, "out", "species_site.rds"))
                           

##########################
# combine into 1 df
traits <- as.data.frame(do.call("rbind",trimmed))
dim(traits) 
length(unique(traits$Species)) # some fish found in > 1 assemblage

# remove rownames
rownames(traits) <- NULL

# get Devonian traits including imputed data
dev <- readRDS(file.path(project_root, "out", "Mig&GoImp.RDS"))

# add time columns to both
traits$time <- "modern"
dev$time <- "Devonian"

# fix column names in dev
names(dev)[names(dev)=="taxon"] <- "Species"
names(dev)[names(dev)=="total length"] <- "TL"
names(dev)[names(dev)=="head length"] <- "HL"
names(dev)[names(dev)=="pre-orbital length (snout length)"] <- "POL"
names(dev)[names(dev)=="body depth (body height)"] <- "BD"
names(dev)[names(dev)=="eye size (diameter)"] <- "ED"
names(dev)[names(dev)=="body shape I (saggital plane)"] <- "BodyShapeI"
names(dev)[names(dev)=="body shape II (transverse plane)"] <- "BodyShapeII"
names(dev)[names(dev)=="mouth position"] <- "PosofMouth"
names(dev)[names(dev)=="eye position"] <- "eye.position"
names(dev)[names(dev)=="spiracular"] <- "spiracle"
names(dev)[names(dev)=="caudal fin shape (koaw.org)"] <- "caudal.fin.shape"

# remove SL because difficult to apply consistently over different taxa
traits$SL <- NULL

# change dev morphometrics to cms
dev[] <- lapply(dev, function(x) {
  if (is.numeric(x)) x / 10 else x
})

# combine with traits
dev <- dev[,names(traits)]
traits <- rbind(traits,dev)

# trim white space
traits[] <- lapply(traits, function(x) {
  if (is.character(x)) trimws(x) else x
})

# some species at >1 site; most have identical records; filter to see which do not
# need to round the morphometrics first
traits$HL <- round(traits$HL,6)
traits$ED <- round(traits$ED,6)
traits$POL <- round(traits$POL,6)
traits$BD <- round(traits$BD,6)
traits$TL <- round(traits$TL,6)

# check they have same values (unlikely to have exactly same morphometrics if measured manually)
dups <- traits$Species[duplicated(traits$Species)]
dups <- traits[traits$Species%in%dups,] 
dups <- dups[!duplicated(dups) & !duplicated(dups, fromLast = TRUE), ]

# loop through duplicated species to identify where they vary
dpW <- list()
for (i in 1:length(unique(dups$Species))){
  sub <- dups[dups$Species==unique(dups$Species)[i], ]
  dd <- as.data.frame(sub[1,]==sub[2,])
  dd$Species <- sub[1,1]
  dpW[[i]] <- dd
}
  
# fix where each not duplicated
dups$BodyShapeII[dups$Species=="Hyporhamphus unifasciatus"] <- "oval"
dups$POL[dups$Species=="Lutjanus jocu"] <- mean(dups$POL[dups$Species=="Lutjanus jocu"])
dups$PosofMouth[dups$Species=="Oligoplites saurus"] <- "terminal"
dups$PosofMouth[dups$Species=="Eucinostomus argenteus"] <- "terminal"
dups$caudal.fin.shape[dups$Species=="Hemiramphus brasiliensis"] <- "hypocercal"

length(unique(traits$Species))

# sub out duplicates and keep unique cases
traits <- traits[!traits$Species%in%dups$Species,]
traits <- rbind(traits, dups)
traits <- unique(traits)

# visually inspect data
plot(traits$TL,traits$TL)

# 2 TLs way out
TL <- head(traits[order(traits$TL, decreasing = TRUE), ], n = 2) # tiger shark = 750 on FishBase, but Aetobatus narinari seems too long

# Aetobatus narinari large stingray - some sources say can reach 8.8 m, but this might be over-estimation
# using information from Florida Museum, assume maximum total length = 5 m and adjust other measures
#traits$SL = ifelse(traits$Species == "Aetobatus narinari"& traits$TL==880, traits$SL / 880 * 500, traits$SL)
traits$HL = ifelse(traits$Species == "Aetobatus narinari"& traits$TL==880, traits$HL / 880 * 500, traits$HL)
traits$ED = ifelse(traits$Species == "Aetobatus narinari"& traits$TL==880, traits$ED / 880 * 500, traits$ED)
traits$POL = ifelse(traits$Species == "Aetobatus narinari"& traits$TL==880, traits$POL / 880 * 500, traits$POL)
traits$BD = ifelse(traits$Species == "Aetobatus narinari"& traits$TL==880, traits$BD / 880 * 500, traits$BD)
traits$TL = ifelse(traits$Species == "Aetobatus narinari"& traits$TL==880, traits$TL / 880 * 500, traits$TL)

# change morphometrics to proportion of TL 
# identify numeric columns (excluding "TL")
numeric_columns <- sapply(traits, is.numeric)
numeric_columns <- numeric_columns & !colnames(traits) == "TL"

# divide numeric columns by "TL"
traits[, numeric_columns] <- traits[, numeric_columns] / traits$TL

# visually check for outliers
# create scatter plots for each combination of numeric columns
par(mfrow = c(4, 3)) # adjust layout to fit multiple plots
for (i in which(numeric_columns)) {
  for (j in which(numeric_columns)) {
    if (i != j) {
      plot(traits[, i], traits[, j], pch = 19, col = as.factor(traits$time),
           xlab = colnames(traits)[i], 
           ylab = colnames(traits)[j],
           main = paste("scatter plot of", 
                        colnames(traits)[i], "vs.", 
                        colnames(traits)[j]))
    }
  }
}
par(mfrow = c(1, 1))

# 1 ED > 0.13
ED <- head(traits[order(traits$ED, decreasing = TRUE), ], n = 1) # seems bit large, but measurement comes from FishBase;
## check 2 more images (0.13 and 0.1), so take average

traits$ED[traits$Species=="Myripristis jacobus"] <- 0.12

# 2 BDs > 0.6
BD <- head(traits[order(traits$BD, decreasing = TRUE), ], n = 2) # Chaetodon ocellatus from FishBase,
## looks about right, same for Pomacanthus paru

# 2 head lengths < 0.1
HL <- tail(traits[order(traits$HL, decreasing = TRUE), ], n = 2) # checks out; Myrichthys have small heads and long bodies

# 5 POL
POL <- traits[traits$POL>0.21,] # all check out

# fix some tail traits
traits$caudal.fin.shape[traits$Species=="Eigenmannia trilineata"] <- "reduced or absent"
traits$caudal.fin.shape[traits$Species=="Rhamphichthys hahni"] <- "reduced or absent"
traits$caudal.fin.shape[traits$Species=="Aetobatus narinari"] <- "whip-like"
traits$caudal.fin.shape[traits$Species=="Hypanus americanus"] <- "whip-like"

# check for missing data
# check for NAs in each column
has_nas <- sapply(traits, function(x) any(is.na(x))) #no NAs

# check for empty cells in each column
has_empty_cells <- sapply(traits, function(x) any(x == "")) #position of mouth
table(traits$PosofMouth) #one appears to be empty -> Melichthys niger
traits$Species[traits$PosofMouth==""]
traits$PosofMouth[traits$Species=="Melichthys niger"] <- "terminal"

# tables to check categorical variables, and tidy where required
table(traits$BodyShapeI) # some need fixing; 5 classed as "other" or "other (see remarks)",
## make new category for flatfish in bodyshapeII

traits$BodyShapeI[traits$BodyShapeI=="Elongated"] <- "elongated"
traits$BodyShapeI[traits$BodyShapeI=="other (see remarks)"] <- "other"
flatfish <- c("Etropus longimanus","Paralichthys brasiliensis","Citharichthys spilopterus","Platichthys flesus",
              "Paralichthys microps","Pleuronectes platessa","Etropus crossotus","Paralichthys adspersus",
              "Bothus lunatus","Achirus declivis","Bothus ocellatus","Achirus lineatus")
traits$BodyShapeI[traits$BodyShapeI=="fusiform / normal"] <- "fusiform/normal"
traits$BodyShapeI[traits$BodyShapeI=="short and / or deep"] <- "short and/or deep"
traits$BodyShapeII[traits$Species%in%flatfish] <- "compressed and lies on side"
traits$BodyShapeI[traits$Species=="Etropus longimanus"] <- "fusiform/normal"
traits$BodyShapeI[traits$Species=="Etropus crossotus"] <- "short and/or deep"

#fix bat fish, strange body shape
traits$BodyShapeI[traits$Species=="Ogcocephalus nasutus"] <- "other"
traits$BodyShapeII[traits$Species=="Ogcocephalus nasutus"] <- "angular"

table(traits$BodyShapeII) # good
table(traits$PosofMouth) # good
table(traits$mandible) # good
table(traits$eye.position) # Bothriolepis canadensis has eyes scored as front-facing; make raised/top of head
traits$eye.position[traits$Species=="Bothriolepis canadensis"] <- "raised/top of head"
table(traits$spiracle) # good
table(traits$caudal.fin.shape) # need to fix some caudal fin shapes

saveRDS(traits, file.path(project_root, "out", "traits.rds"))



