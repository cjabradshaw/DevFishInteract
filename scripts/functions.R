#Ranger functions
TSS <- function(x) {
  # Extract using names safely
  predicted_levels <- dimnames(x)[["Predicted"]]
  actual_levels <- dimnames(x)[["Actual"]]
  TP <- x[predicted_levels == "1", actual_levels == "1"]
  TN <- x[predicted_levels == "0", actual_levels == "0"]
  FP <- x[predicted_levels == "1", actual_levels == "0"]
  FN <- x[predicted_levels == "0", actual_levels == "1"]
  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  precision <- TP / (TP + FP)
  accuracy <- (TP + TN) / (TP + TN + FP + FN)
  tss <- sensitivity + specificity - 1
  return(tss)
  
}

# Split into ## training and testing data sets, randomly splitting all combinations
rowSP <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion in training data
  lapply(seq_len(y), function(i) {
    samp <- sample(nrow(x), floor(nrow(x) * z))
    train <- x[samp, ]
    test  <- x[-samp, ]
    list(train = train, test = test)
  })
}

# Function to apply RF to a list and specify parameters
OLDrf_SPlist <- function(list, probability, importance, num.trees, mtry, min.node.size, replace, sample.fraction){
  perf_rmse <- list()
for(i in 1:length(rwSP)){
  rf <- ranger(
    formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD + PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape, 
    data            = rwSP[[i]][[1]], 
    probability     = probability,
    importance      = importance, #"impurity",
    num.trees       = num.trees,
    mtry            = mtry,
    min.node.size   = min.node.size,
    replace         = replace,
    sample.fraction = sample.fraction,
    verbose         = FALSE,
    seed            = 123,
    respect.unordered.factors = 'order',
  )
  preds <- predict(rf, data = rwSP[[i]][[2]]) 
  predicted_probs <- preds[[1]]
  predicted_class <- ifelse(predicted_probs[,2] > 0.5, 1, 0) 
  perf_tab <- table(Predicted = predicted_class, Actual = rwSP[[i]][[2]]$interact)
  perf_rmse[[i]] <- TSS(perf_tab)
}
  return(perf_rmse)
}
 
# Above function adapted for grid search of CV folds
rf_SPlist <- function(rwSP, importance, num.trees, mtry, min.node.size, replace, sample.fraction, ALPHA) {
  perf_TSS <- vector("numeric", length(rwSP))
  
  for (i in seq_along(rwSP)) {
    rf <- ranger(
      formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD + PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape,
      data            = rwSP[[i]][[1]],
      probability     = TRUE,
      importance      = importance,
      num.trees       = num.trees,
      mtry            = mtry,
      min.node.size   = min.node.size,
      replace         = replace,
      sample.fraction = sample.fraction,
      verbose         = FALSE,
      seed            = 123,
      respect.unordered.factors = 'order'
    )
    
    preds <- predict(rf, data = rwSP[[i]][[2]])
    predicted_probs <- preds$predictions
    predicted_class <- ifelse(predicted_probs[, 2] > ALPHA, 1, 0)
    #perf_tab <- table(Predicted = predicted_class, Actual = rwSP[[i]][[2]]$interact)
    perf_tab <- table(
      Predicted = factor(predicted_class, levels = c(0, 1)),
      Actual    = factor(rwSP[[i]][[2]]$interact, levels = c(0, 1))
    )
    perf_TSS[i] <- TSS(perf_tab)
    print(TSS(perf_tab))
  }
  return(mean(perf_TSS, na.rm = TRUE))
}

# Split into ## training and testing data sets, based on species
spSP <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion of species training data
  lapply(seq_len(y), function(i) {
    sp <- unique(x$consumer)
    sp_samp <- sample(sp, length(sp)*z)
    train <- x[x$consumer%in%sp_samp, ]
    test  <- x[!x$consumer%in%sp_samp, ]
    list(train = train, test = test)
  })
}

# Split into ## training and testing data sets, based on species, but have no duplicate species-resource links in the testing data
spSP_single <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion of species training data
  lapply(seq_len(y), function(i) {
    sp <- unique(x$consumer)
    sp_samp <- sample(sp, length(sp)*z)
    train <- x[x$consumer%in%sp_samp, ]
    test  <- x[!x$consumer%in%sp_samp, ]
    test <- unique(test)
    list(train = train, test = test)
  })
}

# Split into ## training and testing data sets, based on species, but have no duplicate species-resource links in the training or testing data
spSP_2single <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion of species training data
  lapply(seq_len(y), function(i) {
    sp <- unique(x$consumer)
    sp_samp <- sample(sp, length(sp)*z)
    train <- x[x$consumer%in%sp_samp, ]
    test  <- x[!x$consumer%in%sp_samp, ]
    train <- unique(train)
    test <- unique(test)
    list(train = train, test = test)
  })
}

# Function for applying spSP_2single() [above] and creating a weights vector
spSP_2singleW <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion of species training data
  lapply(seq_len(y), function(i) {
    sp <- unique(x$consumer)
    sp_samp <- sample(sp, length(sp)*z)
    train <- x[x$consumer%in%sp_samp, ]
    test  <- x[!x$consumer%in%sp_samp, ]
    train <- unique(train)
    test <- unique(test)
    ln <- length(train$interact)
    tab <- table(train$resource_group)
    tab1W <- tab/table(train$resource_group[train$interact==1])
    tab0W <- tab/table(train$resource_group[train$interact==0])
    tabW <- data.frame(resource_group=c(names(tab1W),names(tab0W)), weight = c(tab1W,tab0W), interact = c(1,1,1,1,1,0,0,0,0,0))
    train <- merge(train, tabW, by = c("resource_group","interact"), all.x = T) # add a weights column to train, then separate in from train
    weights <- train$weight
    train <- train[,names(test)]
    list(train = train, test = test, weights = weights)
  })
}


# RF with weights for application in cross validation
rf_w <- function(rwSP, importance, num.trees, mtry, min.node.size, replace, sample.fraction, ALPHA) {
  perf_TSS <- vector("numeric", length(rwSP))
  
  for (i in seq_along(rwSP)) {
    rf <- ranger(
      formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD + PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape,
      data            = rwSP[[i]]$train,
      probability     = TRUE,
      importance      = importance,
      num.trees       = num.trees,
      mtry            = mtry,
      min.node.size   = min.node.size,
      replace         = replace,
      sample.fraction = sample.fraction,
      verbose         = FALSE,
      seed            = 123,
      respect.unordered.factors = 'order',
      case.weights    = rwSP[[i]]$weights
      
    )
    
    preds <- predict(rf, data = rwSP[[i]]$test)
    predicted_probs <- preds$predictions
    predicted_class <- ifelse(predicted_probs[, 2] > ALPHA, 1, 0)
    #perf_tab <- table(Predicted = predicted_class, Actual = rwSP[[i]]$test$interact)
    #perf_TSS[i] <- TSS(perf_tab)
    perf_tab <- table(Predicted = predicted_class, Actual = rwSP[[i]]$test$interact)
    if (all(c(0,1) %in% rownames(perf_tab)) && all(c(0,1) %in% colnames(perf_tab))) {
      perf_TSS[i] <- TSS(perf_tab)
    } else {
      perf_TSS[i] <- NA  # Handle missing data scenario
    }
    print(TSS(perf_tab))
  }
  return(mean(perf_TSS, na.rm = TRUE))
}

# RF with weights for application in cross validation, returning TSS and confussion matrix by diet type
rf_wTab <- function(rwSP, importance, num.trees, mtry, min.node.size, replace, sample.fraction, ALPHA) {
  perf_TSS <- vector("numeric", length(rwSP))
  detail_tab <- list()
  
  for (i in seq_along(rwSP)) {
    rf <- ranger(
      formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD + PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape,
      data            = rwSP[[i]]$train,
      probability     = TRUE,
      importance      = importance,
      num.trees       = num.trees,
      mtry            = mtry,
      min.node.size   = min.node.size,
      replace         = replace,
      sample.fraction = sample.fraction,
      verbose         = FALSE,
      seed            = 123,
      respect.unordered.factors = 'order',
      case.weights    = rwSP[[i]]$weights
      
    )
    
    preds <- predict(rf, data = rwSP[[i]]$test)
    predicted_probs <- preds$predictions
    predicted_class <- ifelse(predicted_probs[, 2] > ALPHA, 1, 0)
    #perf_tab <- table(Predicted = predicted_class, Actual = rwSP[[i]]$test$interact)
    #perf_TSS[i] <- TSS(perf_tab)
    perf_tab <- table(Predicted = predicted_class, Actual = rwSP[[i]]$test$interact)
    detail_tab[[i]] <- table(Predicted = predicted_class, Actual = rwSP[[i]]$test$interact, rwSP[[i]]$test$resource_group)
    if (all(c(0,1) %in% rownames(perf_tab)) && all(c(0,1) %in% colnames(perf_tab))) {
      perf_TSS[i] <- TSS(perf_tab)
    } else {
      perf_TSS[i] <- NA  # Handle missing data scenario
    }
    print(TSS(perf_tab))
  }
  return(list(TSS = perf_TSS, tab = detail_tab))
}

# Function for keeping duplicates in training data, getting rid of duplicates in testing data, and creating a weights vector
dubsingW <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion of species training data
  lapply(seq_len(y), function(i) {
    sp <- unique(x$consumer)
    sp_samp <- sample(sp, length(sp)*z)
    train <- x[x$consumer%in%sp_samp, ]
    test  <- x[!x$consumer%in%sp_samp, ]
    #train <- unique(train)
    test <- unique(test)
    #ln <- length(train$interact)
    tab <- table(train$resource_group)
    tabW <- 1/table(train$resource_group) 
    tabW <- data.frame(resource_group=names(tabW), weight = c(tabW))
    train <- merge(train, tabW, by = "resource_group", all.x = T) # add a weights column to train, then separate in from train
    weights <- train$weight
    train <- train[,names(test)]
    list(train = train, test = test, weights = weights)
  })
}

# # Function for keeping duplicates in training data, getting rid of duplicates in testing data, and creating a weights vector
# #Same as previous, but making the weights within and between resource groups the same
# dubsingWE <- function(x, y, z) {               # x = data frame, y = replicates, z = proportion of species training data
#   lapply(seq_len(y), function(i) {
#     sp <- unique(x$consumer)
#     sp_samp <- sample(sp, length(sp)*z)
#     train <- x[x$consumer%in%sp_samp, ]
#     test  <- x[!x$consumer%in%sp_samp, ]
#     #train <- unique(train)
#     test <- unique(test)
#     #ln <- length(train$interact)
#     tab <- table(train$resource_group)
#     tab1W <- tab/table(train$resource_group[train$interact==1])*(max(tab)/tab)
#     tab0W <- tab/table(train$resource_group[train$interact==0])*(max(tab)/tab)
#     tabW <- data.frame(resource_group=c(names(tab1W),names(tab0W)), weight = c(tab1W,tab0W), interact = c(1,1,1,1,1,0,0,0,0,0))
#     train <- merge(train, tabW, by = c("resource_group","interact"), all.x = T) # add a weights column to train, then separate in from train
#     weights <- train$weight
#     train <- train[,names(test)]
#     list(train = train, test = test, weights = weights)
#   })
# }

dubsingWE <- function(x, y, z) {
  lapply(seq_len(y), function(i) {
    sp <- unique(x$consumer)
    sp_samp <- sample(sp, length(sp) * z)
    train <- x[x$consumer %in% sp_samp, ]
    test  <- unique(x[!x$consumer %in% sp_samp, ])
    # Totals per resource group
    tab <- table(train$resource_group)
    # Ensure both subtables have the same group levels
    lvls <- names(tab)
    pos_tab <- table(factor(train$resource_group[train$interact == 1], levels = lvls))
    neg_tab <- table(factor(train$resource_group[train$interact == 0], levels = lvls))
    # Weights (scale to max group size; avoid divide-by-zero)
    max_tab <- max(tab)
    w_pos <- ifelse(pos_tab > 0, max_tab / as.numeric(pos_tab), 0)
    w_neg <- ifelse(neg_tab > 0, max_tab / as.numeric(neg_tab), 0)
    tabW <- rbind(
      data.frame(resource_group = lvls, interact = 1, weight = w_pos, row.names = NULL),
      data.frame(resource_group = lvls, interact = 0, weight = w_neg, row.names = NULL)
    )
    train <- merge(train, tabW, by = c("resource_group", "interact"), all.x = TRUE)
    weights <- train$weight
    train <- train[, names(test)]
    list(train = train, test = test, weights = weights)
  })
}



# Like dubsingW, but splitting training/testing based on community rather than species - then can apply rf_wTab
community_drop<- function(x, comm) {
train <- x[x$community!=comm,]
test <- x[x$community==comm,]
test <- unique(test)             # no duplicates
tabW <- 1/table(train$resource_group) 
tabW <- data.frame(resource_group=names(tabW), weight = c(tabW))
train <- merge(train, tabW, by = "resource_group", all.x = T) # add a weights column to train, then separate it from train
weights <- train$weight
train <- train[,names(test)]
list(train = train, test = test, weights = weights)
}

## RF with weights for application in cross validation, returning TSS and confussion matrix  by diet type (like rf_wTab) and storing predictions
rf_wTab_preds <- function(rwSP, importance, num.trees, mtry, min.node.size,
                          replace, sample.fraction, ALPHA) {
  n <- length(rwSP)
  perf_TSS   <- rep(NA_real_, n)
  detail_tab <- vector("list", n)
  pred_list  <- vector("list", n)   # <- collect per-community predictions
  
  for (i in seq_along(rwSP)) {
    # Ensure both classes exist (prevents ranger from dropping a level)
    rwSP[[i]]$train$interact <- factor(rwSP[[i]]$train$interact, levels = c(0, 1))
    rwSP[[i]]$test$interact  <- factor(rwSP[[i]]$test$interact,  levels = c(0, 1))
    
    rf <- ranger(
      formula         = interact ~ resource_group + BodyShapeI + BodyShapeII + TL + HL + ED + POL + BD +
        PosofMouth + mandible + eye.position + spiracle + caudal.fin.shape,
      data            = rwSP[[i]]$train,
      probability     = TRUE,
      importance      = importance,
      num.trees       = num.trees,
      mtry            = mtry,
      min.node.size   = min.node.size,
      replace         = replace,
      sample.fraction = sample.fraction,
      verbose         = FALSE,
      seed            = 123,
      respect.unordered.factors = "order",
      case.weights    = rwSP[[i]]$weights
    )
    
    pr <- predict(rf, data = rwSP[[i]]$test)$predictions
    # choose the positive class by name (here assuming "1" is positive)
    pos_col <- which(colnames(pr) %in% c("1", "yes", "present", "True", "interaction"))
    if (length(pos_col) != 1L) stop("Can't identify positive-class column in predictions.")
    p_pos <- pr[, pos_col, drop = TRUE]
    yhat  <- ifelse(p_pos > ALPHA, 1, 0)
    
    # store confusion info
    perf_tab <- table(Predicted = yhat, Actual = rwSP[[i]]$test$interact)
    detail_tab[[i]] <- table(Predicted = yhat, Actual = rwSP[[i]]$test$interact,
                             rg = rwSP[[i]]$test$resource_group)
    perf_TSS[i] <- if (all(c("0","1") %in% rownames(perf_tab)) &&
                       all(c("0","1") %in% colnames(perf_tab))) TSS(perf_tab) else NA_real_
    
    # build a per-community predictions data frame
    pred_list[[i]] <- data.frame(
      rwSP[[i]]$test,
      prob_pos = p_pos,
      pred     = yhat
    )
  }
  
  # name outputs by community if your input list is named
  if (!is.null(names(rwSP))) {
    names(pred_list)  <- names(rwSP)
    names(detail_tab) <- names(rwSP)
  }
  
  list(TSS = perf_TSS, tab = detail_tab, predictions = pred_list)
}

# Make disjoint species folds (~30% per fold) so every species is tested once
make_species_folds <- function(x, group = "consumer", test_prop = 0.3, seed = 1) {
  set.seed(seed)
  sp <- sample(unique(x[[group]]))                 # shuffle species
  fold_size <- max(1, floor(length(sp) * test_prop))
  folds <- split(sp, ceiling(seq_along(sp) / fold_size))  # disjoint chunks
  folds
}

# Build train/test/weights for each fold (like the community_drop function)
dubsingW_cover <- function(x, group = "consumer", test_prop = 0.3, seed = 1) {
  folds <- make_species_folds(x, group = group, test_prop = test_prop, seed = seed)
  
  out <- lapply(folds, function(test_sp) {
    train <- x[x[[group]] %in% setdiff(unique(x[[group]]), test_sp), ]
    test  <- x[x[[group]] %in% test_sp, ]
    test  <- unique(test)  # no duplicates
    
    # weights by resource_group (inverse frequency in TRAIN)
    tabW <- 1 / table(train$resource_group)
    tabW <- data.frame(resource_group = names(tabW), weight = as.numeric(tabW))
    train <- merge(train, tabW, by = "resource_group", all.x = TRUE)
    
    weights <- train$weight
    train <- train[, names(test)]  # same columns as test
    
    list(train = train, test = test, weights = weights, test_species = test_sp)
  })
  
  # name folds by their first test species (or any label you like)
  names(out) <- vapply(out, function(e) paste(head(e$test_species, 1), "...", sep=""), "")
  out
}

# as above but with weights as in dubsingWE
dubsingWE_cover <- function(x, group = "consumer", test_prop = 0.3, seed = 1) {
  folds <- make_species_folds(x, group = group, test_prop = test_prop, seed = seed)
  out <- lapply(folds, function(test_sp) {
    train <- x[x[[group]] %in% setdiff(unique(x[[group]]), test_sp), ]
    test  <- x[x[[group]] %in% test_sp, ]
    test  <- unique(test)  # no duplicates
    # totals per resource group
    tab <- table(train$resource_group)
    # Ensure both subtables have the same group levels
    lvls <- names(tab)
    pos_tab <- table(factor(train$resource_group[train$interact == 1], levels = lvls))
    neg_tab <- table(factor(train$resource_group[train$interact == 0], levels = lvls))
    # Weights (scale to max group size; avoid divide-by-zero)
    max_tab <- max(tab)
    w_pos <- ifelse(pos_tab > 0, max_tab / as.numeric(pos_tab), 0)
    w_neg <- ifelse(neg_tab > 0, max_tab / as.numeric(neg_tab), 0)
    tabW <- rbind(
      data.frame(resource_group = lvls, interact = 1, weight = w_pos, row.names = NULL),
      data.frame(resource_group = lvls, interact = 0, weight = w_neg, row.names = NULL)
    )
    train <- merge(train, tabW, by = c("resource_group", "interact"), all.x = TRUE)
    weights <- train$weight
    train <- train[, names(test)]
    list(train = train, test = test, weights = weights)
  })
  # name folds by their first test species (or any label you like)
  names(out) <- vapply(out, function(e) paste(head(e$test_species, 1), "...", sep=""), "")
  out
}


